#pragma once
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include "PoseType.h"
#include "PoseMath.h"
#include "Telemetry.h"

static inline double clamp01(double x) { return x < 0 ? 0 : (x > 1 ? 1 : x); }

static inline double alpha_from_cutoff(double dt, double cutoff_hz) {
    if (cutoff_hz <= 0.0) return 1.0;               // no filtering
    const double tau = 1.0 / (2.0 * kPI * cutoff_hz);
    return 1.0 / (1.0 + tau / dt);                  // in [0,1]
}

static inline std::array<double, 3> lerp3(const std::array<double, 3>& a,
    const std::array<double, 3>& b,
    double t) {
    return { a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t };
}

// Quaternion slerp (local helper to avoid depending on external naming)
static inline std::array<double, 4> rs_qslerp(std::array<double, 4> a, std::array<double, 4> b, double t)
{
    t = std::clamp(t, 0.0, 1.0);
    double dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];

    // shortest path
    if (dot < 0.0) {
        dot = -dot;
        b = { -b[0], -b[1], -b[2], -b[3] };
    }
    dot = std::clamp(dot, -1.0, 1.0);

    // nearly identical -> lerp
    constexpr double kEps = 1e-6;
    if (dot > 1.0 - kEps) {
        std::array<double, 4> r = {
            a[0] + (b[0] - a[0]) * t,
            a[1] + (b[1] - a[1]) * t,
            a[2] + (b[2] - a[2]) * t,
            a[3] + (b[3] - a[3]) * t
        };
        return q_normalize(r);
    }

    const double theta = std::acos(dot);
    const double s = std::sin(theta);
    const double w0 = std::sin((1.0 - t) * theta) / s;
    const double w1 = std::sin(t * theta) / s;
    std::array<double, 4> r = {
        a[0] * w0 + b[0] * w1,
        a[1] * w0 + b[1] * w1,
        a[2] * w0 + b[2] * w1,
        a[3] * w0 + b[3] * w1
    };
    return q_normalize(r);
}

// Low-pass on vec3 velocities (stateful)
struct VelLP {
    bool has = false;
    std::array<double, 3> v = { 0,0,0 };
    void reset() { has = false; v = { 0,0,0 }; }
    std::array<double, 3> apply(const std::array<double, 3>& vin, double dt, double cutoff_hz) {
        if (!has || dt <= 0) { has = true; v = vin; return v; }
        double a = clamp01(alpha_from_cutoff(dt, cutoff_hz));
        v = lerp3(v, vin, a);
        return v;
    }
};

struct ResampleCfg {
    bool   enabled = true;
    double lookback_s = 0.012;
    double maxPredict_s = 0.03;
    // 0..1: scales how much of the available prediction horizon is used.
    // 0 -> no extrapolation, 1 -> full extrapolation up to maxPredict_s.
    double predictGain = 1.0;
};

struct ClampCfg {
    bool   enabled = true;
    double maxSpeed = 3.0;
    double maxOmega = 15.0;
};

class PoseResampler {
public:
    PoseResampler() = default;

    void configure(const ResampleCfg& r, const ClampCfg& c) {
        res_ = r;
        clamp_ = c;
    }
    void reset() { v_lp_.reset(); w_lp_.reset(); }

    bool resample(const std::vector<Pose>& snap, uint64_t reqTimeNs, Pose& out, const Pose* lastOutOpt, PipelineTelemetry* telem = nullptr)
    {
        if (snap.empty()) return false;

        const Pose& newest = snap[0];
        const Pose& oldest = snap.back();

        const double predGain = std::clamp(res_.predictGain, 0.0, 1.0);

        // quick way: resampling disabled
        if (!res_.enabled) {
            out = newest;

            const Pose* prev = (snap.size() > 1) ? &snap[1] : (lastOutOpt ? lastOutOpt : nullptr);
            if (prev) {
                const double dt = dt_seconds(newest.receiveTimestamp_ns, prev->receiveTimestamp_ns);
                out.v = linearVel(newest, *prev, dt);
                auto w = angVelBetween(prev->q, newest.q, dt);
                if (clamp_.enabled) {
                    out.v = clampMagnitude(out.v, clamp_.maxSpeed);
                    w = clampMagnitude(w, clamp_.maxOmega);
                }
                out.w = w;
                out.hasVel = true;
                out.hasAngVel = true;


                const double dtPred = (std::max)(0.0, res_.maxPredict_s) * predGain;
                if (dtPred > 0.0) {
                    const double t = clamp01(dtPred / (std::max)(1e-6, res_.maxPredict_s)); // ~predGain
                    out.confidence *= (1.0 - 0.8 * t);
                    out.hasConf = true;
                    out.p = { newest.p[0] + out.v[0] * dtPred,newest.p[1] + out.v[1] * dtPred,newest.p[2] + out.v[2] * dtPred };
                    const std::array<double, 3> halfStep = { 0.5 * out.w[0] * dtPred,
                                                            0.5 * out.w[1] * dtPred,
                                                            0.5 * out.w[2] * dtPred };
                    out.q = q_normalize(qMul(newest.q, qExp(halfStep)));
                    const uint64_t predNs = (uint64_t)std::llround(dtPred * 1e9);
                    out.receiveTimestamp_ns = newest.receiveTimestamp_ns + predNs;
                    if (telem) telem->mark_prediction();
                }
                else {
                    out.receiveTimestamp_ns = newest.receiveTimestamp_ns;
                }
            }
            else {
                out.hasVel = false;
                out.hasAngVel = false;
                out.receiveTimestamp_ns = newest.receiveTimestamp_ns;
            }
            if (telem) telem->mark_resample();
            return true;
        }

        const uint64_t lookbackNs = (uint64_t)(res_.lookback_s * 1e9);
        uint64_t targetNs = (reqTimeNs > lookbackNs) ? (reqTimeNs - lookbackNs) : reqTimeNs;
        out = newest;

        // Never resample "into the future". Extrapolation is handled in a dedicated step below
        // and is therefore independent of lookback.
        if (targetNs > newest.receiveTimestamp_ns) targetNs = newest.receiveTimestamp_ns;

        // targetNs in older history than we have frames -> freeze or use oldest frame
        if (targetNs <= oldest.receiveTimestamp_ns) {
            // if we ever outputted a frame to varjo, use it
            if (lastOutOpt) {
                out = *lastOutOpt;
                out.receiveTimestamp_ns = targetNs;
                out.hasVel = false;
                out.hasAngVel = false;
                // otherwise use oldest frame
            }
            else {
                out = oldest;
                out.receiveTimestamp_ns = targetNs;
                out.hasVel = false;
                out.hasAngVel = false;
                out.v = { 0,0,0 };
                out.w = { 0,0,0 };
            }
            // targetNs is in between two existing frames -> interpolate
        }
        else {
            // find two surrounding frames
            Pose s0 = newest, s1 = newest;
            bool found = false;
            for (size_t i = 0; i + 1 < snap.size(); ++i) {
                const Pose& newer = snap[i];
                const Pose& older = snap[i + 1];
                if (older.receiveTimestamp_ns <= targetNs && newer.receiveTimestamp_ns >= targetNs) {
                    s0 = older;
                    s1 = newer;
                    found = true;
                    break;
                }
            }
            // none found -> use oldest frame, should not happen cause already checked in earlier conditions
            if (!found) {
                out = oldest;
                out.receiveTimestamp_ns = targetNs;
                out.hasVel = false;
                out.hasAngVel = false;
                out.v = { 0,0,0 };
                out.w = { 0,0,0 };
            }
            // surrounding frames found, saved in s0 and s1
            else {
                const double dt = dt_seconds(s1.receiveTimestamp_ns, s0.receiveTimestamp_ns);

                // dt-Guard: wenn dt kaputt/zu klein ist, lieber "nearest" statt explodierende v/w
                if (!(dt > 1e-6)) {
                    out = s1;
                    out.receiveTimestamp_ns = targetNs;
                    out.hasVel = false;
                    out.hasAngVel = false;
                    return true;
                }

                // u lieber direkt aus ns (robuster als /span in Sekunden)
                double u = (double)(targetNs - s0.receiveTimestamp_ns) /
                    (double)(s1.receiveTimestamp_ns - s0.receiveTimestamp_ns);
                u = std::clamp(u, 0.0, 1.0);

                // Pose: interpolate at targetNs
                out = s1;
                out.receiveTimestamp_ns = targetNs;
                out.p = lerp3(s0.p, s1.p, u);
                out.q = rs_qslerp(s0.q, s1.q, u);
                const double d01 = 2.0 * (std::min)(u, 1.0 - u);   // 0 at endpoints, 1 at middle
                out.confidence *= (1.0 - 0.4 * d01);
                out.hasConf = true;

                // Velocities: derived from the segment (local-consistent) + optional lowpass
                // --- v/w aus dem Interpolationssegment (lokal konsistent) + optional lowpass auf v/w ---
                const double dtSeg = dt_seconds(s1.receiveTimestamp_ns, s0.receiveTimestamp_ns);

                // dt-Guard: wenn dt kaputt/zu klein ist, lieber keine v/w
                if (!(dtSeg > 1e-6)) {
                    out.hasVel = false;
                    out.hasAngVel = false;
                    out.v = { 0,0,0 };
                    out.w = { 0,0,0 };
                    return true;
                }

                std::array<double, 3> vRaw = {
                    (s1.p[0] - s0.p[0]) / dtSeg,
                    (s1.p[1] - s0.p[1]) / dtSeg,
                    (s1.p[2] - s0.p[2]) / dtSeg
                };
                std::array<double, 3> wRaw = angVelBetween(s0.q, s1.q, dtSeg);

                if (!finite3(vRaw) || !finite3(wRaw)) {
                    out.hasVel = false;
                    out.hasAngVel = false;
                    out.v = { 0,0,0 };
                    out.w = { 0,0,0 };
                    return true;
                }

                // (1) clamp Raw (damit einzelne Ausreißer nicht den LP-State „vergiften“)
                if (clamp_.enabled) {
                    vRaw = clampMagnitude(vRaw, clamp_.maxSpeed);
                    wRaw = clampMagnitude(wRaw, clamp_.maxOmega);
                }

                // (2) lowpass NUR auf velocities (Pose bleibt unverändert -> keine zusätzliche Pose-Latenz)
                std::array<double, 3> vFilt = v_lp_.apply(vRaw, dtSeg, velCutHz_);
                std::array<double, 3> wFilt = w_lp_.apply(wRaw, dtSeg, angVelCutHz_);

                // (3) optional nochmal clamp nach LP
                if (clamp_.enabled) {
                    vFilt = clampMagnitude(vFilt, clamp_.maxSpeed);
                    wFilt = clampMagnitude(wFilt, clamp_.maxOmega);
                }

                out.hasVel = true;     out.v = vFilt;
                out.hasAngVel = true;  out.w = wFilt;
            }
        }

        // Extrapolation step (independent of lookback): from targetNs -> reqTimeNs.
        // Uses v/w already computed for the target pose (no additional pose filtering latency).
        if (predGain > 0.0 && res_.maxPredict_s > 0.0 && out.hasVel && out.hasAngVel && reqTimeNs > out.receiveTimestamp_ns) {
            const double dtToReq_s = (double)(reqTimeNs - out.receiveTimestamp_ns) * 1e-9;
            double dtExtra_s = (std::min)(dtToReq_s, (std::max)(0.0, res_.maxPredict_s));
            dtExtra_s *= predGain;

            if (dtExtra_s > 0.0) {
                const double t = clamp01(dtExtra_s / (std::max)(1e-6, res_.maxPredict_s));
                out.confidence *= (1.0 - 0.8 * t);
                out.hasConf = true;

                out.p = { out.p[0] + out.v[0] * dtExtra_s,
                          out.p[1] + out.v[1] * dtExtra_s,
                          out.p[2] + out.v[2] * dtExtra_s };

                const std::array<double, 3> halfStep = {
                    0.5 * out.w[0] * dtExtra_s,
                    0.5 * out.w[1] * dtExtra_s,
                    0.5 * out.w[2] * dtExtra_s
                };
                out.q = q_normalize(qMul(out.q, qExp(halfStep)));

                const uint64_t extraNs = (uint64_t)std::llround(dtExtra_s * 1e9);
                out.receiveTimestamp_ns += extraNs;

                if (telem) telem->mark_prediction();
            }
        }

        if (telem) telem->mark_resample();
        return true;
    }

private:
    ResampleCfg     res_{};
    ClampCfg        clamp_{};


    VelLP v_lp_;
    VelLP w_lp_;               // angular velocity vector, same structure
    double velCutHz_ = 40.0;   // tune 20..80
    double angVelCutHz_ = 40.0;
};