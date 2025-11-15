#pragma once
#include <vector>
#include <cstdint>
#include "PoseType.h"
#include "PoseRing.h"
#include "Resampler.h"
#include "Filters.h"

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

    bool sampleAndFilter(const PoseRing& ring, uint64_t reqTimeNs, Pose& out) {
        if (ring.snapshot_into(scratch_) == 0) return false;
        const Pose* last = hasLastOut_ ? &lastOut_ : nullptr;

        if (!resampler_.resample(scratch_, reqTimeNs, outCfg_.stampToReq, out, last))
            return false;

        filters_.apply(out, last);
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