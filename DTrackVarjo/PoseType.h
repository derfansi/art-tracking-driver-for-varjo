#pragma once
#include <cstdint>
#include <array>
#include <cmath>

struct DTrackMeta {
	uint64_t fr = 0;
	uint64_t ts2_s = 0;
	uint32_t ts2_us = 0;
	uint32_t ts2_latency_us = 0;

	uint64_t ts2_epoch_us() const { return ts2_s * 1000000ull + ts2_us; }
	uint64_t ts2_epoch_ns() const { return ts2_epoch_us() * 1000ull; }
};

struct Pose {
	std::array<double, 3> p{ 0,0,0 };
	std::array<double, 4> q{ 1,0,0,0 };
	std::array<double, 3> v{ 0,0,0 };
	std::array<double, 3> w{ 0,0,0 };
	double confidence = 1.0;
	uint64_t receiveTimestamp_ns = 0; // varjo received timestamp in nanoseconds
	bool hasVel = false;
	bool hasAngVel = false;
	bool hasConf = false;

	DTrackMeta meta{};
};

inline std::array<double, 4> q_normalize(std::array<double, 4> q) {
	double s = 1.0 / std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
	return { q[0] * s,q[1] * s,q[2] * s,q[3] * s };
}