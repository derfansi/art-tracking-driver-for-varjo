#pragma once
#include <cstdint>
#include <functional>

struct MonotonicClock {
	using Provider = std::function<uint64_t(void)>;
	static uint64_t now_ns();
	static void setProvider(Provider provider);
};
