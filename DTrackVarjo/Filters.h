
#pragma once

#include <array>
#include <cstdint>
#include <cmath>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <mutex>
#include <string>
#include <vector>

// Your project types
#include "PoseType.h"        // defines Pose (incl. p, q, receiveTimestamp_ns, ...)
#include "OneEuroFilter.h"   // from https://github.com/casiez/OneEuroFilter/blob/main/cpp/OneEuroFilter.h

// Forward-declare (not used here, but kept for signature compatibility)
struct PipelineTelemetry;

// Minimal configs (keep if you want Filters.h standalone).
// If your project already defines these elsewhere, remove these and include the right header instead.
struct OneEuroCfg {
    bool   enabled = true;
    double minCut = 1.0;   // fcmin / mincutoff
    double beta = 0.0;
    double dCut = 1.0;   // derivative cutoff
    double initFreqHz = 120.0; // initial freq guess (library updates from timestamps)
};

struct OutputCfg {
    bool publishVelocities = true; // not used in this minimal filter
};

namespace filters_detail {

    inline uint64_t steady_now_ns() {
        using clock = std::chrono::steady_clock;
        return (uint64_t)std::chrono::duration_cast<std::chrono::nanoseconds>(
            clock::now().time_since_epoch()).count();
    }

    inline double ns_to_s(uint64_t ns) {
        return (double)ns * 1e-9;
    }

    inline double dot4(const std::array<double, 4>& a, const std::array<double, 4>& b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    }

    inline void normalize_quat(std::array<double, 4>& q) {
        const double n2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
        if (!(n2 > 0.0) || !std::isfinite(n2)) {
            q = { 1.0, 0.0, 0.0, 0.0 };
            return;
        }
        const double invN = 1.0 / std::sqrt(n2);
        for (double& v : q) v *= invN;
    }

    // SFINAE helper: supports either f.filter(x, t) or f.filter(x)
    template <typename F>
    static auto call_filter_impl(F& f, double x, double t, int) -> decltype(f.filter(x, t)) {
        return f.filter(x, t);
    }
    template <typename F>
    static auto call_filter_impl(F& f, double x, double t, long) -> decltype(f.filter(x)) {
        (void)t;
        return f.filter(x);
    }
    template <typename F>
    static double call_filter(F& f, double x, double t) {
        return (double)call_filter_impl(f, x, t, 0);
    }

} // namespace filters_detail


class Filters {
public:
    void configure(const OneEuroCfg& e, const OutputCfg& outCfg) {
        cfg_ = e;
        outCfg_ = outCfg;

        enabled_ = cfg_.enabled;
        build_filters_();
        reset(); // also resets logger, timestamps, etc.
    }

    void reset() {
        primed_ = false;
        have_last_out_q_ = false;
        last_in_ts_ns_ = 0;

        // simplest "reset" for this library: reconstruct filters
        build_filters_();
    }

    void apply(Pose& io, const Pose* lastOutOpt, uint64_t reqTimeNs, PipelineTelemetry* telem = nullptr) {
        (void)telem;

        const Pose raw = io;

        // timestamp handling (Pose timestamp if available, otherwise steady clock)
        uint64_t ts_ns = reqTimeNs;
        if (ts_ns == 0) ts_ns = filters_detail::steady_now_ns();
        const double t_s = filters_detail::ns_to_s(ts_ns);

        // keep dt bookkeeping (for potential future use)
        if (last_in_ts_ns_ == 0) last_in_ts_ns_ = ts_ns;

        if (enabled_) {
            // quaternion hemisphere continuity (q and -q represent the same rotation)
            std::array<double, 4> q_in = io.q;
            const std::array<double, 4>* q_ref = nullptr;

            if (lastOutOpt) q_ref = &lastOutOpt->q;
            else if (have_last_out_q_) q_ref = &last_out_q_;

            if (q_ref && filters_detail::dot4(*q_ref, q_in) < 0.0) {
                for (double& v : q_in) v = -v;
            }

            // position
            for (int i = 0; i < 3; ++i) {
                io.p[i] = filters_detail::call_filter(*pos_[i], io.p[i], t_s);
            }

            // rotation (simple: component-wise + renormalize)
            for (int i = 0; i < 4; ++i) {
                io.q[i] = filters_detail::call_filter(*rot_[i], q_in[i], t_s);
            }
            filters_detail::normalize_quat(io.q);

            // ensure output hemisphere consistency too
            if (q_ref && filters_detail::dot4(*q_ref, io.q) < 0.0) {
                for (double& v : io.q) v = -v;
            }

            last_out_q_ = io.q;
            have_last_out_q_ = true;
            primed_ = true;
        }

        last_in_ts_ns_ = ts_ns;

        // Output control
        if (!outCfg_.publishVelocities) {
            io.hasVel = false;
            io.hasAngVel = false;
        }
    }

private:
    void build_filters_() {
        // allocate (or re-allocate) filters
        for (int i = 0; i < 3; ++i) {
            pos_[i] = std::make_unique<OneEuroFilter>(cfg_.initFreqHz, cfg_.minCut, cfg_.beta, cfg_.dCut);
        }
        for (int i = 0; i < 4; ++i) {
            rot_[i] = std::make_unique<OneEuroFilter>(cfg_.initFreqHz, cfg_.minCut, cfg_.beta, cfg_.dCut);
        }
    }

    OneEuroCfg cfg_{};
    OutputCfg  outCfg_{};

    bool enabled_ = false;
    bool primed_ = false;

    uint64_t last_in_ts_ns_ = 0;

    std::array<std::unique_ptr<OneEuroFilter>, 3> pos_{};
    std::array<std::unique_ptr<OneEuroFilter>, 4> rot_{};

    std::array<double, 4> last_out_q_{ 1.0, 0.0, 0.0, 0.0 };
    bool have_last_out_q_ = false;
};
