#pragma once
#include <vector>
#include <cstdint>
#include "PoseType.h"
#include "PoseRing.h"
#include "Resampler.h"
#include "Filters.h"
#include "Telemetry.h"

class PosePipeline {
public:
    void configure(const ResampleCfg& r, const ClampCfg& clamp, const DeadbandCfg& deadb, const OneEuroCfg& euro, const StillnessCfg& still, const OutputCfg& outCfg)
    {
        resampler_.configure(r, clamp);
        filters_.configure(deadb, euro, still, outCfg);
        outCfg_ = outCfg;
    }

    void reset() {
        resampler_.reset();
        filters_.reset();
        scratch_.clear();
        hasLastOut_ = false;
        lastOut_ = Pose{};
    }

    bool sampleAndFilter(const PoseRing& ring, uint64_t reqTimeNs, Pose& out, PipelineTelemetry* telem = nullptr) {
        const uint64_t windowNs = 80'000'000ull; // 100 ms
        const uint64_t minTs = (reqTimeNs > windowNs) ? (reqTimeNs - windowNs) : 0;

        if (ring.snapshot_since(scratch_, minTs, 256) == 0)
            return false;

        if (telem && telem->trace && !scratch_.empty()) {
            const Pose& raw = scratch_[0];
            auto& tr = *telem->trace;
            tr.dtrack_pose = raw;
            tr.dtrack_fr = raw.meta.fr;
            tr.dtrack_ts_ns = raw.meta.ts2_epoch_ns();
            tr.dtrack_latency_us = raw.meta.ts2_latency_us;
            tr.receiver_ts_ns = raw.receiveTimestamp_ns;
        }

        const Pose* last = hasLastOut_ ? &lastOut_ : nullptr;

        if (!resampler_.resample(scratch_, reqTimeNs, outCfg_.stampToReq, out, last, telem))
            return false;

        filters_.apply(out, last, telem);

        if (telem && telem->trace) telem->trace->out_pose = out;

        lastOut_ = out; 
        hasLastOut_ = true;
        return true;
    }

private:
    PoseResampler  resampler_{};
    PoseFilterChain filters_{};
    OutputCfg      outCfg_{};
    std::vector<Pose> scratch_;
    Pose           lastOut_{};
    bool           hasLastOut_ = false;
};