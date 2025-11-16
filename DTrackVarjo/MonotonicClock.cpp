#include "pch.h"
#include "MonotonicClock.h"
#include <chrono>

namespace {
    MonotonicClock::Provider g_provider{};
}

uint64_t MonotonicClock::now_ns() {

    if (g_provider) {
        return g_provider();
    }

    using namespace std::chrono;
    return duration_cast<nanoseconds>(steady_clock::now().time_since_epoch()).count();
}

void MonotonicClock::setProvider(Provider provider) {
    g_provider = std::move(provider);
}