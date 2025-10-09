#pragma once
#include <cstdint>
struct MonotonicClock { 
	static uint64_t now_ns(); 
};
