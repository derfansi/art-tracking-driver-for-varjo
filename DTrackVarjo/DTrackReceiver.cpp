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

		if (DTrack::parse(std::string_view(acc), cfg.bodyId, pose, &dbg)) {

			uint64_t tArrive = MonotonicClock::now_ns();

			uint64_t tPose = tArrive;
			uint64_t latNs = (uint64_t)pose.meta.ts2_latency_us * 1000ull;

			if (tPose > latNs) tPose -= latNs;

			//make sure no older packets are pushed / discard them if they arrive too late
			static uint64_t lastTns = 0;
			if (tPose <= lastTns) tPose = lastTns + 1;

			pose.receiveTimestamp_ns = tPose;
			lastTns = tPose;
			ring.push(pose);
			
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