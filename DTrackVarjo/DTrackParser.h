#pragma once
#include <string_view>
#include <string>
#include "PoseType.h"

namespace DTrack {
	// parse DTrack Datagram
	bool parse(std::string_view packet,
		int wantedId0,
		Pose& outPose,
		std::string* dbg);
}