#pragma once
#include <vector>
#include <shared_mutex>
#include "PoseType.h"

class PoseRing {
public:
    explicit PoseRing(size_t cap = 2048) :buf(cap) {}
    void push(const Pose& s) {
        std::unique_lock lk(mu);
        head = (head + 1) % buf.size();
        buf[head] = s;
        if (count < buf.size()) ++count;
    }

    size_t snapshot(std::vector<Pose>& out) const {
        std::shared_lock lk(mu);
        out.clear(); out.reserve(count);
        for (size_t i = 0; i < count; i++) {
            size_t idx = (head + buf.size() - i) % buf.size();
            out.push_back(buf[idx]);
        }
        return out.size();
    }

    size_t snapshot_into(std::vector<Pose>& out) const {
        std::shared_lock lk(mu);
        out.resize(count);
        for (size_t i = 0; i < count; ++i) {
            size_t idx = (head + buf.size() - i) % buf.size();
            out[i] = buf[idx];
        }
        return count;
    }

    size_t snapshot_since(std::vector<Pose>& out, uint64_t minTimestampNs, size_t maxCount = 128) const
    {
        std::shared_lock lk(mu);

        out.clear();
        const size_t nMax = (std::min)(count, maxCount);
        out.reserve(nMax);

        for (size_t i = 0; i < nMax; ++i) {
            size_t idx = (head + buf.size() - i) % buf.size();
            const Pose& s = buf[idx];

            // da wir von newest -> oldest laufen, können wir beim ersten "zu alt" abbrechen
            if (s.receiveTimestamp_ns < minTimestampNs)
                break;

            out.push_back(s);
        }
        return out.size();
    }

    bool empty() const { std::shared_lock lk(mu); return count == 0; }
private:
    mutable std::shared_mutex mu;
    std::vector<Pose> buf;
    size_t head = 0, count = 0;
};