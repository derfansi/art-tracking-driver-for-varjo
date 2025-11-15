#include "pch.h"
#include "DTrackReceiver.h"
#include "DTrackParser.h"
#include <winsock2.h>
#include <ws2tcpip.h>
#pragma comment(lib, "Ws2_32.lib")
#include <cstring>
#include <string>
#include <sstream>

bool DTrackReceiver::start() {
	if (runFlag.load()) return true;
	runFlag.store(true);
	th = std::thread(&DTrackReceiver::threadMain, this);
	return true;
}
void DTrackReceiver::stop() {
	runFlag.store(false);
	if (th.joinable()) th.join();
}

void DTrackReceiver::threadMain()
{
	struct WSAInit {
		bool ok = false;
		WSAInit() {
			WSADATA wsa{};
			const WORD ver = MAKEWORD(2, 2);
			const int err = WSAStartup(ver, &wsa);
			if (err == 0 && LOBYTE(wsa.wVersion) == LOBYTE(ver) && HIBYTE(wsa.wVersion) == HIBYTE(ver)) {
				ok = true;
			}
		}
		~WSAInit() { if (ok) WSACleanup(); }
	} wsa;
	if (!wsa.ok) {
		log("WSAStartup failed or version mismatch");
		return;
	}

	SOCKET sock = ::socket(AF_INET, SOCK_DGRAM, 0);
	if (sock == INVALID_SOCKET) {

		log("socket() failed");
		return;
	}

	int rcv = 4 * 1024 * 1024;
	setsockopt(sock, SOL_SOCKET, SO_RCVBUF, reinterpret_cast<const char*>(&rcv), sizeof(rcv));

	sockaddr_in addr{};
	addr.sin_family = AF_INET;
	addr.sin_port = htons(static_cast<uint16_t>(cfg.port));
	addr.sin_addr.s_addr = INADDR_ANY;

	if (::bind(sock, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)) == SOCKET_ERROR) {

		log("bind() failed");
		closesocket(sock);
		return;
	}

	std::vector<char> buf(8192);
	std::string acc; 
	acc.reserve(4096);

	while (runFlag.load()) {
		int n = ::recv(sock, buf.data(), static_cast<int>(buf.size()), 0);
		if (n == SOCKET_ERROR) {
			++drops;
			const int e = WSAGetLastError();

			static int pktCtr = 0;
			if ((++pktCtr % 200) == 0) { 
				char msg[64]; 
				std::snprintf(msg, sizeof(msg), "packets=%d drops=%d", (int)pkts, (int)drops); 
				log(msg); 
			}

			continue;
		}
		if (n == 0) { 
			++drops; 
			continue; 
		}

		++pkts;
		acc.assign(buf.data(), n);

		std::string dbg;
		Pose pose{};
		DTrackParser parser;
		DTrackMeta meta{};

		if (parser.parse(std::string_view(acc), cfg.bodyId, pose, &meta, &dbg)) {
			pose.receiveTimestamp_ns = timeNow ? timeNow() : MonotonicClock::now_ns(); //arrival time with local clock
			pose.dtrackFr = meta.fr;
			pose.dtrackTimestamp_us = meta.ts2_epoch_us();
			pose.dtrackLatency_us = meta.ts2_latency_us;

			//make sure no older packets are pushed / discard them if they arrive too late
			static uint64_t lastTns = 0;
			if (pose.receiveTimestamp_ns > lastTns) {

				ring.push(pose);
				lastTns = pose.receiveTimestamp_ns;
			}
		} else {

			static int ageCtr = 0;
			if ((++ageCtr % 60000) == 0) {
				if (!dbg.empty()) { 
					std::string m = std::string("6d debug: ") + dbg; 
					log(m.c_str()); 
				}
			}
		}
	}

	closesocket(sock);
}