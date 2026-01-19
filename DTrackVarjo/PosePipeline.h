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
    void configure(const ResampleCfg& r, const ClampCfg& clamp, const OneEuroCfg& euro, const StillnessCfg& still, const OutputCfg& outCfg)
    {
        resampler_.configure(r, clamp);
        filters_.configure(euro, still, outCfg);
        outCfg_ = outCfg;
    }

    void reset() {
        resampler_.reset();
        filters_.reset();
        scratch_.clear();
        hasLastOut_ = false;
        lastOut_ = Pose{};
    }

    bool sampleAndFilter(const PoseRing& ring, uint64_t reqTimeNs, Pose& out, PipelineTelemetry* telem = nullptr)
    {
        // How far back we consider "recent enough"
        constexpr uint64_t kRecentWindowNs = 80'000'000ull;   // 80 ms
        // How long we keep returning a frozen pose before we declare "lost"
        constexpr uint64_t kFreezeMaxNs = 300'000'000ull;  // 300 ms (tune 200-500ms)

        const uint64_t minTs = (reqTimeNs > kRecentWindowNs) ? (reqTimeNs - kRecentWindowNs) : 0;

        const size_t nRecent = ring.snapshot_since(scratch_, minTs, 256);

        if (nRecent == 0) {
            const size_t nAny = ring.snapshot_since(scratch_, 0, 256);
            if (nAny == 0) {
                // ring is empty -> nothing we can do
                return false;
            }

            const Pose& newestAny = scratch_[0]; // snapshot_since() returns newest -> oldest
            const uint64_t newestTs = newestAny.receiveTimestamp_ns;
            const uint64_t ageNs = (reqTimeNs > newestTs) ? (reqTimeNs - newestTs) : 0;

            // too old -> treat as lost (caller will likely set TrackingLost)
            if (ageNs > kFreezeMaxNs) {
                return false;
            }

            // Optional: still fill telemetry "raw" with the newest sample we have (even if stale)
            if (telem && telem->trace) {
                auto& tr = *telem->trace;
                tr.dtrack_pose = newestAny;
                tr.dtrack_fr = newestAny.meta.fr;
                tr.dtrack_ts_ns = newestAny.meta.ts2_epoch_ns();
                tr.dtrack_latency_us = newestAny.meta.ts2_latency_us;
                tr.receiver_ts_ns = newestAny.receiveTimestamp_ns;
            }

            // Freeze: prefer last output (smooth + stable), otherwise fall back to newestAny
            Pose held = hasLastOut_ ? lastOut_ : newestAny;

            // Keep Varjo-facing timestamp moving forward so we don't look "stuck"
            held.receiveTimestamp_ns = reqTimeNs;

            // During hold, don't claim velocities (avoids spikes / bad dt effects)
            held.hasVel = false;
            held.hasAngVel = false;
            held.v = { 0,0,0 };
            held.w = { 0,0,0 };

            // Let filters advance their internal state (helps avoid a huge dt jump when tracking resumes)
            const Pose* last = hasLastOut_ ? &lastOut_ : nullptr;
            filters_.apply(held, last, telem);

            if (telem && telem->trace) {
                telem->trace->out_pose = held;
            }

            // Update last output and return success
            lastOut_ = held;
            hasLastOut_ = true;
            out = held;
            return true;
        }

        // --- Original "normal path" (unchanged) ---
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

        if (!resampler_.resample(scratch_, reqTimeNs, out, last, telem))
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