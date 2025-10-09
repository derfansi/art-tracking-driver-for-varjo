#pragma once
#include <string>
#include <thread>
#include <atomic>
#include <functional>
#include "PoseRing.h"
#include "MonotonicClock.h"

class DTrackReceiver {
public:
    struct Settings { std::string ip = "192.168.0.1"; int port = 5000; int bodyId = 1; };
    explicit DTrackReceiver(PoseRing& out) :ring(out) {}
    void configure(const Settings& s) { cfg = s; }
    bool start();
    void stop();
    bool running() const { return runFlag.load(); }
    // stats (optional)
    uint64_t packets() const { return pkts; }
    uint64_t dropped() const { return drops; }
    void setLogger(std::function<void(const char*)> cb) { logger = std::move(cb); }
    void setTimeSource(std::function<uint64_t(void)> fn) { timeNow = std::move(fn); }
private:
    std::function<uint64_t(void)>timeNow = []() { return MonotonicClock::now_ns(); };
    std::function<void(const char*)> logger;
    void log(const char* msg) { if (logger) logger(msg); }
    void threadMain();
    PoseRing& ring;
    Settings cfg;
    std::thread th;
    std::atomic<bool> runFlag{ false };
    std::atomic<uint64_t> pkts{ 0 }, drops{ 0 };
};
