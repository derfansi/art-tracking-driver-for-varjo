#pragma once
#include <cstdint>
#include <functional>
#include "PoseType.h"

struct PipelineTrace {
    uint64_t dtrack_fr = 0;
    uint64_t dtrack_ts_ns = 0;
    uint32_t dtrack_latency_us = 0;
    Pose     dtrack_pose{};
    uint64_t receiver_ts_ns = 0; 

    uint64_t ts_resample_ns = 0;
    uint64_t ts_clamp_ns = 0;
    uint64_t ts_prediction_ns = 0;
    uint64_t ts_adaptive_ns = 0;
    uint64_t ts_deadband_ns = 0;
    uint64_t ts_oneeuro_ns = 0;
    uint64_t ts_still_ns = 0;

    Pose     out_pose{};
};

struct PipelineTelemetry {
    using NowFn = std::function<uint64_t(void)>;

    NowFn now;
    PipelineTrace* trace = nullptr;

    bool enabled() const { return trace && (bool)now; }

    inline void mark_resample() { if (enabled()) trace->ts_resample_ns = now(); }
    inline void mark_clamp() { if (enabled()) trace->ts_clamp_ns = now(); }
    inline void mark_prediction() { if (enabled()) trace->ts_prediction_ns = now(); }
    inline void mark_adaptive() { if (enabled()) trace->ts_adaptive_ns = now(); }
    inline void mark_deadband() { if (enabled()) trace->ts_deadband_ns = now(); }
    inline void mark_oneeuro() { if (enabled()) trace->ts_oneeuro_ns = now(); }
    inline void mark_stillness() { if (enabled()) trace->ts_still_ns = now(); }
};