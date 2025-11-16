#pragma once
#include <string>
#include <vector>
#include <mutex>
#include <cstdio>
#include <cstdint>
#include <functional>

class CsvLogger {
public:
    using NowFn = std::function<uint64_t(void)>;

    CsvLogger() = default;
    ~CsvLogger() { close(); }

    bool open(const std::string& path,
        const std::string& headerLine,
        NowFn nowFn,
        size_t flushEveryN = 256,
        uint64_t flushEveryNs = 10'000'000'000ull)
    {
        std::lock_guard<std::mutex> lk(mu_);
        close_nolock();
        f_ = std::fopen(path.c_str(), "wb");
        if (!f_) return false;
        static char bigBuf[512 * 1024];
        std::setvbuf(f_, bigBuf, _IOFBF, sizeof(bigBuf));
        if (!headerLine.empty()) {
            std::fwrite(headerLine.data(), 1, headerLine.size(), f_);
            std::fwrite("\n", 1, 1, f_);
        }
        now_ = std::move(nowFn);
        lastFlushNs_ = now_ ? now_() : 0;
        flushN_ = flushEveryN;
        flushNs_ = flushEveryNs;
        return true;
    }

    void close() {
        std::lock_guard<std::mutex> lk(mu_);
        flush_nolock();
        close_nolock();
    }

    void enqueue(std::string line) {
        std::lock_guard<std::mutex> lk(mu_);
        buf_.emplace_back(std::move(line));
        maybe_flush_nolock();
    }

    void maybeFlushTick() {
        std::lock_guard<std::mutex> lk(mu_);
        maybe_flush_nolock();
    }

private:
    void maybe_flush_nolock() {
        if (!f_) return;
        const uint64_t now = now_ ? now_() : 0;
        if (buf_.size() >= flushN_ || (now && now - lastFlushNs_ >= flushNs_)) {
            flush_nolock();
            lastFlushNs_ = now;
        }
    }

    void flush_nolock() {
        if (!f_ || buf_.empty()) return;
        for (const auto& s : buf_) {
            std::fwrite(s.data(), 1, s.size(), f_);
            std::fwrite("\n", 1, 1, f_);
        }
        buf_.clear();
        std::fflush(f_);
    }

    void close_nolock() {
        if (f_) {
            std::fclose(f_);
            f_ = nullptr;
        }
        buf_.clear();
    }

    std::FILE* f_ = nullptr;
    std::vector<std::string> buf_;
    std::mutex mu_;
    NowFn now_;
    uint64_t lastFlushNs_ = 0;
    // flush every 256 frames or 10 seconds
    size_t   flushN_ = 256;
    uint64_t flushNs_ = 10'000'000'000ull;
};