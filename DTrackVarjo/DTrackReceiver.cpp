#include "pch.h"
#include "DTrackReceiver.h"
#include <winsock2.h>
#include <ws2tcpip.h>
#pragma comment(lib, "Ws2_32.lib")
#include <cstring>
#include <string>
#include <sstream>

static std::array<double, 4> quatFromR(double r11, double r12, double r13,
	double r21, double r22, double r23,
	double r31, double r32, double r33)
{
	double w, x, y, z;
	const double tr = r11 + r22 + r33;
	if (tr > 0) {
		double S = std::sqrt(tr + 1.0) * 2.0;
		w = 0.25 * S; x = (r32 - r23) / S; y = (r13 - r31) / S; z = (r21 - r12) / S;
	}
	else if (r11 > r22 && r11 > r33) {
		double S = std::sqrt(1.0 + r11 - r22 - r33) * 2.0;
		w = (r32 - r23) / S; x = 0.25 * S; y = (r12 + r21) / S; z = (r13 + r31) / S;
	}
	else if (r22 > r33) {
		double S = std::sqrt(1.0 + r22 - r11 - r33) * 2.0;
		w = (r13 - r31) / S; x = (r12 + r21) / S; y = 0.25 * S; z = (r23 + r32) / S;
	}
	else {
		double S = std::sqrt(1.0 + r33 - r11 - r22) * 2.0;
		w = (r21 - r12) / S; x = (r13 + r31) / S; y = (r23 + r32) / S; z = 0.25 * S;
	}
	return q_normalize({ w,x,y,z }); // your normalize helper
}

static std::array<double, 4> quatFromEulerDegXYZ(double ex_deg, double ey_deg, double ez_deg)
{
	auto rad = [](double d) { return d * 3.14159265358979323846 / 180.0; };
	const double ex = rad(ex_deg), ey = rad(ey_deg), ez = rad(ez_deg);
	const double cx = cos(ex * 0.5), sx = sin(ex * 0.5);
	const double cy = cos(ey * 0.5), sy = sin(ey * 0.5);
	const double cz = cos(ez * 0.5), sz = sin(ez * 0.5);
	// XYZ (intrinsic) order:
	double w = cx * cy * cz - sx * sy * sz;
	double x = sx * cy * cz + cx * sy * sz;
	double y = cx * sy * cz - sx * cy * sz;
	double z = cx * cy * sz + sx * sy * cz;
	return q_normalize({ w,x,y,z });
}

static bool parseDtrackPacket6d_flexible(const std::string& packet, int wantedId0, Pose& out, std::string* dbg)
{
	// --- find "6d" header line---
	std::istringstream ss(packet);
	std::string line, sixdLine;
	int count = -1;

	while (std::getline(ss, line)) {
		if (!line.empty() && line.back() == '\r') line.pop_back();
		size_t start = line.find_first_not_of(" \t");
		if (start == std::string::npos) continue;
		if (line.compare(start, 3, "6d ") == 0 || line.compare(start, 3, "6d\t") == 0) {
			sixdLine = line.substr(start);
			std::istringstream ls(sixdLine.substr(3));
			if (!(ls >> count)) count = -1;
			break;
		}
	}
	if (count <= 0) { if (dbg) *dbg = "(no 6d header)"; return false; }

	if (!sixdLine.empty() && sixdLine.find('[') != std::string::npos) {
		std::vector<std::string> blocks;
		for (size_t pos = 0; pos < sixdLine.size();) {
			size_t lb = sixdLine.find('[', pos);
			if (lb == std::string::npos) break;
			size_t rb = sixdLine.find(']', lb + 1);
			if (rb == std::string::npos) break;
			blocks.emplace_back(sixdLine.substr(lb + 1, rb - lb - 1));
			pos = rb + 1;
		}
		if (blocks.size() < 3) { if (dbg) *dbg = "(6d bracketed but <3 blocks)"; return false; }

		// Block 0: id, quality
		{
			std::istringstream b0(blocks[0]);
			int id; double q;
			if (!(b0 >> id >> q)) { if (dbg)*dbg = "(bad block0)"; return false; }
			if (wantedId0 >= 0 && id != wantedId0) {
				if (dbg) *dbg = "seen id=" + std::to_string(id) + " not wanted";
				return false;
			}
			out.confidence = q;
		}

		// Block 1: position (mm) + Euler XYZ (deg)
		double px_m = 0, py_m = 0, pz_m = 0;
		double ex_deg = 0, ey_deg = 0, ez_deg = 0;
		{
			std::istringstream b1(blocks[1]);
			double px_mm, py_mm, pz_mm;
			if (!(b1 >> px_mm >> py_mm >> pz_mm >> ex_deg >> ey_deg >> ez_deg)) {
				if (dbg)*dbg = "(bad block1)"; return false;
			}
			// mm -> m (you already had this, keep it)
			px_m = px_mm * 1e-3;
			py_m = py_mm * 1e-3;
			pz_m = pz_mm * 1e-3;
			out.p = { px_m, py_m, pz_m };
		}

		bool haveQuat = false;

		// Block 2: 3x3 rotation matrix (preferred)
		{
			std::istringstream b2(blocks[2]);
			double r11, r12, r13, r21, r22, r23, r31, r32, r33;
			if (b2 >> r11 >> r12 >> r13 >> r21 >> r22 >> r23 >> r31 >> r32 >> r33) {
				// *** Critical toggle: is incoming matrix column-major? ***
				// If true, transpose once to get row-major before building the quaternion.
				// Start with 'true'; if yaw/pitch still feel wrong (inverted/tilted), flip it.
				constexpr bool matrixIsColumnMajor = true;
				if (matrixIsColumnMajor) {
					std::swap(r12, r21);
					std::swap(r13, r31);
					std::swap(r23, r32);
				}
				out.q = quatFromR(r11, r12, r13, r21, r22, r23, r31, r32, r33);
				haveQuat = true;
			}
		}

		// Fallback: if no matrix was present/valid, use Euler XYZ (deg)
		if (!haveQuat) {
			out.q = quatFromEulerDegXYZ(ex_deg, ey_deg, ez_deg);
		}

		if (dbg) *dbg = haveQuat ? "parsed 6d (matrix path)" : "parsed 6d (euler fallback)";
		return true;
	}

	if (dbg) *dbg = "(6d non-bracketed not implemented)";
	return false;
}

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

	// Recv-Buffer großzügig erhöhen (optional)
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
	std::string acc; acc.reserve(4096);

	while (runFlag.load()) {
		int n = ::recv(sock, buf.data(), static_cast<int>(buf.size()), 0);
		if (n == SOCKET_ERROR) {
			++drops;
			const int e = WSAGetLastError();

			static int pktCtr = 0;
			if ((++pktCtr % 200) == 0) { char msg[64]; std::snprintf(msg, sizeof(msg), "packets=%d drops=%d", (int)pkts, (int)drops); log(msg); }

			continue;
		}
		if (n == 0) { ++drops; continue; }

		++pkts;
		acc.assign(buf.data(), n);

		std::string dbg;
		Pose s{};
		bool got = parseDtrackPacket6d_flexible(acc, cfg.bodyId, s, &dbg);
		if (got) {
			s.t_ns = timeNow ? timeNow() : MonotonicClock::now_ns();

			//make sure no older packets are pushed / discard them if they arrive too late
			static uint64_t lastTns = 0;
			if (s.t_ns > lastTns) {
				ring.push(s);
				lastTns = s.t_ns;
			}
		}
		else {

			static int ageCtr = 0;
			if ((++ageCtr % 60000) == 0) {
				if (!dbg.empty()) { std::string m = std::string("6d debug: ") + dbg; log(m.c_str()); }
			}
		}
	}

	closesocket(sock);
}