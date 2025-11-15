#pragma once
#include <cstdint>
#include <array>
#include <cmath>

struct Pose {
	std::array<double, 3> p{ 0,0,0 };
	std::array<double, 4> q{ 1,0,0,0 };
	std::array<double, 3> v{ 0,0,0 };
	std::array<double, 3> w{ 0,0,0 };
	double confidence = 1.0;
	uint64_t t_ns = 0; // varjo received timestamp in nanoseconds
	uint64_t frameNo = 0;
	bool hasVel = false;
	bool hasAngVel = false;

	//us: microseconds
	uint64_t dtrackFr = 0; //fr field
	uint64_t dtrackTimestamp_us = 0; // this is a combination of the ts2 field (first two values -> secs + microsecs)
	uint32_t dtrackLatency_us = 0; // third value of ts2 field
};

inline std::array<double, 4> q_normalize(std::array<double, 4> q) {
	double s = 1.0 / std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
	return { q[0] * s,q[1] * s,q[2] * s,q[3] * s };
}