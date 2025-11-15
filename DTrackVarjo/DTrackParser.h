#pragma once
#include <string_view>
#include <string>
#include <array>
#include "PoseType.h"

struct DTrackMeta {
	uint64_t fr = 0;
	uint64_t ts2_s = 0;
	uint32_t ts2_us = 0;
	uint32_t ts2_latency_us = 0;

	uint64_t ts2_epoch_us() const { return ts2_s * 1000000ull + ts2_us; }
	uint64_t ts2_epoch_ns() const { return ts2_epoch_us() * 1000ull; }
};

class DTrackParser {
public:
	// parse DTrack Datagram
	bool parse(std::string_view packet,
		int wantedId0,
		Pose& outPose,
		DTrackMeta* metaOut,
		std::string* dbg) const;
};