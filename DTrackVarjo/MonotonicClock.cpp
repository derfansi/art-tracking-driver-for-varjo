#include "pch.h"
#include "MonotonicClock.h"
#include <chrono>

uint64_t MonotonicClock::now_ns() {
    using namespace std::chrono;
    return duration_cast<nanoseconds>(steady_clock::now().time_since_epoch()).count();
}