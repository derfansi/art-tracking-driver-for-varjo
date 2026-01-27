#pragma once
#include <array>
#include <cstdint>
#include <memory>
#include <algorithm>
#include <cmath>

#include "PoseType.h"
#include "PoseMath.h"
#include "Telemetry.h"
#include "OneEuroFilter.h"

struct OneEuroCfg {
    bool   enabled = true;

    // One set of parameters used for BOTH position and rotation filtering.
    double minCut = 1.8;
    double beta = 0.01;
    double dCut = 1.0;
    double initFreqHz = 120.0;
    double maxRotStepDeg = 120.0;
};

struct StillnessCfg {
    bool     enabled = false;
    double   vThresh = 0.0002;
    double   wThresh = 0.0015;
    uint64_t dwell_ns = 200'000'000;
};

struct OutputCfg {
    bool publishVelocities = true;
};

struct OneEuro1D {
    std::unique_ptr<OneEuroFilter> impl;
    double minCut = 1.8, beta = 0.01, dCut = 1.0, initFreqHz = 120.0;

    OneEuro1D() = default;
    OneEuro1D(const OneEuro1D&) = delete;
    OneEuro1D& operator=(const OneEuro1D&) = delete;
    OneEuro1D(OneEuro1D&&) = default;
    OneEuro1D& operator=(OneEuro1D&&) = default;

    void init(const OneEuroCfg& cfg) {
        minCut = cfg.minCut; beta = cfg.beta; dCut = cfg.dCut; initFreqHz = cfg.initFreqHz;
        impl = std::make_unique<OneEuroFilter>(initFreqHz, minCut, beta, dCut);
    }

    void reset() { impl = std::make_unique<OneEuroFilter>(initFreqHz, minCut, beta, dCut); }

    void prime(double x) {
        if (!impl) reset();
        (void)impl->filter(x, UndefinedTime);
    }

    double filter(double x, double dt) {
        if (!impl) reset();
        if (!std::isfinite(dt) || dt <= 1e-6) dt = 1e-6;
        impl->setFrequency(1.0 / dt);
        return impl->filter(x, UndefinedTime);
    }
};

class PoseFilterChain {
public:
    void configure(const OneEuroCfg& e, const StillnessCfg& s, const OutputCfg& outCfg) {
        euro_ = e;
        still_ = s;
        outCfg_ = outCfg;
        init_filters_();
    }

    void reset() {
        // dt history
        dtHist_.fill(0.0);
        dtHistCount_ = 0;
        dtHistIdx_ = 0;

        // sample state
        haveFiltered_ = false;
        haveLastIn_ = false;
        lastInFr_ = 0;
        lastInTrackerTs_ = 0;
        lastSampleTimeNs_ = 0;

        // stillness
        stillLocked_ = false;
        stillSince_ = 0;

        init_filters_();
    }

    void apply(Pose& io, const Pose* lastOutOpt, PipelineTelemetry* telem = nullptr) {
        if (euro_.enabled) apply_oneeuro_(io, telem);
        if (still_.enabled) apply_stillness_(io, lastOutOpt, telem);

        // Output control
        if (!outCfg_.publishVelocities) {
            io.hasVel = false;
            io.hasAngVel = false;
        }
    }

private:
    // ---- Config ----
    OneEuroCfg   euro_{};
    StillnessCfg still_{};
    OutputCfg    outCfg_{};

    // ---- Filters ----
    OneEuro1D pos1e_[3];
    OneEuro1D rot1e_[3];

    // ---- Filtered state ----
    Pose filtered_{};
    bool haveFiltered_ = false;

    // ---- Input bookkeeping (detect NEW tracker samples vs. Varjo re-requests) ----
    Pose     lastIn_{};
    bool     haveLastIn_ = false;
    uint64_t lastInFr_ = 0;
    uint64_t lastInTrackerTs_ = 0;   // tracker ts2 epoch (ns), 0 if unavailable
    uint64_t lastSampleTimeNs_ = 0;  // tracker time used for dt between samples (ns), 0 if unavailable

    // ---- Stillness ----
    bool     stillLocked_ = false;
    uint64_t stillSince_ = 0;

    // ---- dt clamp (median-based) ----
    static constexpr int kDtWin = 64;
    std::array<double, kDtWin> dtHist_{};
    int dtHistCount_ = 0;
    int dtHistIdx_ = 0;

    // ART ~500 Hz => expected dt ~2ms
    double dtFallback_ = 1.0 / 500.0;

    // Hard safety rails
    double dtAbsMin_ = 0.0005; // 0.5 ms
    double dtAbsMax_ = 0.0200; // 20 ms

private:
    // ===== Helpers =====
    void init_filters_() {
        for (int i = 0; i < 3; ++i) pos1e_[i].init(euro_);
        for (int i = 0; i < 3; ++i) rot1e_[i].init(euro_);
    }

    static inline std::array<double, 4> q_safe_normalize_(std::array<double, 4> q) {
        const double n2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
        if (!std::isfinite(n2) || n2 < 1e-24) return { 1.0, 0.0, 0.0, 0.0 };
        const double s = 1.0 / std::sqrt(n2);
        return { q[0] * s, q[1] * s, q[2] * s, q[3] * s };
    }

    static inline uint64_t tracker_time_ns_(const Pose& p) {
        if (p.meta.ts2_s != 0 || p.meta.ts2_us != 0) return p.meta.ts2_epoch_ns();
        return 0;
    }

    static inline double quat_angle_rad_(const std::array<double, 4>& a, const std::array<double, 4>& b) {
        const auto qa = q_safe_normalize_(a);
        const auto qb = q_safe_normalize_(b);
        const double dot = std::fabs(qa[0] * qb[0] + qa[1] * qb[1] + qa[2] * qb[2] + qa[3] * qb[3]);
        const double d = std::clamp(dot, 0.0, 1.0);
        return 2.0 * std::acos(d);
    }

    static inline bool pose_near_(const Pose& a, const Pose& b) {
        constexpr double kPosEps = 1e-6;
        constexpr double kRotEps = 1e-6;
        const double dx = a.p[0] - b.p[0];
        const double dy = a.p[1] - b.p[1];
        const double dz = a.p[2] - b.p[2];
        const double dp2 = dx * dx + dy * dy + dz * dz;
        if (dp2 > (kPosEps * kPosEps)) return false;
        return quat_angle_rad_(a.q, b.q) <= kRotEps;
    }

    inline void normalize_pose_(Pose& p) { p.q = q_safe_normalize_(p.q); }

    bool is_new_sample_(const Pose& in, uint64_t inTs) const {
        if (!haveLastIn_) return true;

        if (in.meta.fr != 0 && lastInFr_ != 0) return in.meta.fr != lastInFr_;
        if (inTs != 0 && lastInTrackerTs_ != 0) return inTs != lastInTrackerTs_;
        return !pose_near_(in, lastIn_);
    }

    void update_last_in_(const Pose& in, uint64_t inTs) {
        lastIn_ = in;
        lastIn_.q = q_safe_normalize_(lastIn_.q);
        lastInFr_ = in.meta.fr;
        lastInTrackerTs_ = inTs;
        haveLastIn_ = true;
    }

    void hold_filtered_for_request_(Pose& io) const {
        Pose held = filtered_;
        held.receiveTimestamp_ns = io.receiveTimestamp_ns;

        // Don't feed stale velocities if we didn't advance the filter.
        held.hasVel = false;
        held.hasAngVel = false;
        held.v = { 0, 0, 0 };
        held.w = { 0, 0, 0 };

        io = held;
    }

    void push_dt_(double dt) {
        if (!std::isfinite(dt)) return;
        if (dt < dtAbsMin_ || dt > dtAbsMax_) return;
        dtHist_[dtHistIdx_] = dt;
        dtHistIdx_ = (dtHistIdx_ + 1) % kDtWin;
        dtHistCount_ = (std::min)(dtHistCount_ + 1, kDtWin);
    }

    double median_dt_() const {
        if (dtHistCount_ <= 0) return dtFallback_;

        std::array<double, kDtWin> tmp = dtHist_;
        auto begin = tmp.begin();
        auto end = begin + dtHistCount_;
        auto mid = begin + dtHistCount_ / 2;

        std::nth_element(begin, mid, end);
        double med = *mid;

        if ((dtHistCount_ % 2) == 0) {
            auto mid2 = begin + (dtHistCount_ / 2 - 1);
            std::nth_element(begin, mid2, end);
            med = 0.5 * (med + *mid2);
        }
        return med;
    }

    double clamp_dt_adaptive_(double dtRaw) const {
        if (!std::isfinite(dtRaw)) return dtFallback_;
        const double med = median_dt_();

        double dtMin = (std::max)(dtAbsMin_, 0.5 * med);
        double dtMax = (std::min)(dtAbsMax_, 2.0 * med);
        if (dtMin > dtMax) { dtMin = dtAbsMin_; dtMax = dtAbsMax_; }
        return std::clamp(dtRaw, dtMin, dtMax);
    }

    // ===== 1€ path =====
    void apply_oneeuro_(Pose& io, PipelineTelemetry* telem) {
        const uint64_t inTs = tracker_time_ns_(io); // 0 if not available

        if (!haveFiltered_) {
            filtered_ = io;
            normalize_pose_(filtered_);
            haveFiltered_ = true;

            lastSampleTimeNs_ = inTs;
            update_last_in_(io, inTs);

            for (int i = 0; i < 3; ++i) {
                pos1e_[i].prime(filtered_.p[i]);
                rot1e_[i].prime(0.0);
            }
            return;
        }

        const bool newSample = is_new_sample_(io, inTs);
        update_last_in_(io, inTs);

        if (!newSample) {
            hold_filtered_for_request_(io);
            return;
        }

        // dt between NEW tracker samples
        const double dtRaw =
            (inTs != 0 && lastSampleTimeNs_ != 0) ? dt_seconds(inTs, lastSampleTimeNs_) : dtFallback_;

        // dt for FILTERING (robust)
        push_dt_(dtRaw);
        const double dtFilter = clamp_dt_adaptive_(dtRaw);

        // dt for VELOCITIES (wider clamp)
        const double dtVel = std::clamp(dtRaw, dtAbsMin_, dtAbsMax_);

        Pose f = io;
        normalize_pose_(f);

        // Position filtering
        for (int i = 0; i < 3; ++i) f.p[i] = pos1e_[i].filter(f.p[i], dtFilter);

        // Rotation filtering in log-space (relative to previous filtered)
        const auto qPrev = q_safe_normalize_(filtered_.q);

        auto qd = qMul(qConj(qPrev), f.q);
        if (qd[0] < 0) { qd[0] = -qd[0]; qd[1] = -qd[1]; qd[2] = -qd[2]; qd[3] = -qd[3]; }

        auto r = qLog(qd);

        // Optional dropout guard
        if (euro_.maxRotStepDeg > 0.0) {
            constexpr double kPi = 3.14159265358979323846;
            const double maxHalfAngle = (euro_.maxRotStepDeg * kPi / 180.0) * 0.5;
            const double rlen = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
            if (rlen > maxHalfAngle && rlen > 1e-12) {
                const double s = maxHalfAngle / rlen;
                r = { r[0] * s, r[1] * s, r[2] * s };
            }
        }

        for (int i = 0; i < 3; ++i) r[i] = rot1e_[i].filter(r[i], dtFilter);

        f.q = q_safe_normalize_(qMul(qPrev, qExp(r)));

        // Velocities from filtered motion (ONLY on new samples)
        if (outCfg_.publishVelocities && dtVel > 1e-6) {
            f.hasVel = true;
            f.v = { (f.p[0] - filtered_.p[0]) / dtVel,
                    (f.p[1] - filtered_.p[1]) / dtVel,
                    (f.p[2] - filtered_.p[2]) / dtVel };
            f.hasAngVel = true;
            f.w = angVelBetween(filtered_.q, f.q, dtVel);
        }
        else {
            f.hasVel = false;
            f.hasAngVel = false;
        }

        f.receiveTimestamp_ns = io.receiveTimestamp_ns;

        filtered_ = f;
        io = f;

        lastSampleTimeNs_ = inTs;

        if (telem) telem->mark_oneeuro();
    }

    // ===== Stillness path =====
    void apply_stillness_(Pose& io, const Pose* lastOutOpt, PipelineTelemetry* telem) {
        double vmag = 0.0, wmag = 0.0;

        // linear speed
        if (io.hasVel) {
            vmag = vecLen3(io.v);
        }
        else if (lastOutOpt) {
            double dt = dt_seconds(io.receiveTimestamp_ns, lastOutOpt->receiveTimestamp_ns);
            if (dt <= 1e-6) dt = 1e-6;
            vmag = std::sqrt(
                std::pow((io.p[0] - lastOutOpt->p[0]) / dt, 2) +
                std::pow((io.p[1] - lastOutOpt->p[1]) / dt, 2) +
                std::pow((io.p[2] - lastOutOpt->p[2]) / dt, 2));
        }

        // angular speed
        if (io.hasAngVel) {
            wmag = std::sqrt(io.w[0] * io.w[0] + io.w[1] * io.w[1] + io.w[2] * io.w[2]);
        }
        else if (lastOutOpt) {
            double dt = dt_seconds(io.receiveTimestamp_ns, lastOutOpt->receiveTimestamp_ns);
            if (dt <= 1e-6) dt = 1e-6;
            auto wtmp = angVelBetween(lastOutOpt->q, io.q, dt);
            wmag = std::sqrt(wtmp[0] * wtmp[0] + wtmp[1] * wtmp[1] + wtmp[2] * wtmp[2]);
        }

        const bool nearStill = (vmag < still_.vThresh) && (wmag < still_.wThresh);
        if (nearStill) {
            if (!stillLocked_) {
                if (stillSince_ == 0) stillSince_ = io.receiveTimestamp_ns;
                if (io.receiveTimestamp_ns - stillSince_ >= still_.dwell_ns) stillLocked_ = true;
            }
            else {
                if (lastOutOpt) {
                    io.p = lastOutOpt->p;
                    io.q = lastOutOpt->q;
                }
                io.hasVel = false;
                io.hasAngVel = false;
            }
        }
        else {
            stillLocked_ = false;
            stillSince_ = 0;
        }

        if (telem) telem->mark_stillness();
    }
};
