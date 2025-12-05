#pragma once
#include <vector>
#include <cstdint>
#include "PoseType.h"
#include "PoseMath.h"
#include "Telemetry.h"

struct ResampleCfg {
    bool   enabled = true;
    bool   adaptive = true;
    double lookback_s = 0.012;
    double maxPredict_s = 0.004;
    double emaAlpha = 0.10;
    double safetyCap_s = 0.015;
};

struct ClampCfg {
    bool   enabled = true;
    double maxSpeed = 3.0;
    double maxOmega = 15.0;
};

struct ResamplerState {
    double emaGapNs = 0.0;
    bool   emaInit = false;
};

class PoseResampler {
public:
    PoseResampler() = default;

    void configure(const ResampleCfg& r, const ClampCfg& c) { 
        res_ = r; 
        clamp_ = c; 
    }
    void reset() { st_ = ResamplerState{}; }

    bool resample(const std::vector<Pose>& snap, uint64_t reqTimeNs, bool stampToReq, Pose& out, const Pose* lastOutOpt, PipelineTelemetry* telem = nullptr)
    {
        if (snap.empty()) return false;

        const Pose& newest = snap[0];
        const Pose& oldest = snap.back();

        // quick way: resampling disabled
        if (!res_.enabled) {
            out = newest;

            const Pose* prev = (snap.size() > 1) ? &snap[1] : (lastOutOpt ? lastOutOpt : nullptr);
            if (prev) {
                const double dt = (std::max)(1e-6, (double)(newest.receiveTimestamp_ns - prev->receiveTimestamp_ns) / 1e9);
                out.v = { (newest.p[0] - prev->p[0]) / dt,
                          (newest.p[1] - prev->p[1]) / dt,
                          (newest.p[2] - prev->p[2]) / dt };
                auto w = posemath::angVelBetween(prev->q, newest.q, dt);
                if (clamp_.enabled) {
                    out.v = posemath::clampMagnitude(out.v, clamp_.maxSpeed);
                    w = posemath::clampMagnitude(w, clamp_.maxOmega);
                }
                out.w = w; 
                out.hasVel = true;
                out.hasAngVel = true;


                const double dtPred = (std::max)(0.0, res_.maxPredict_s);
                if (dtPred > 0.0) {
                    out.p = { newest.p[0] + out.v[0] * dtPred,
                              newest.p[1] + out.v[1] * dtPred,
                              newest.p[2] + out.v[2] * dtPred };
                    const std::array<double, 3> halfStep = { 0.5 * out.w[0] * dtPred,
                                                            0.5 * out.w[1] * dtPred,
                                                            0.5 * out.w[2] * dtPred };
                    out.q = q_normalize(posemath::qMul(newest.q, posemath::qExp(halfStep)));
                    const uint64_t predNs = (uint64_t)std::llround(dtPred * 1e9);
                    out.receiveTimestamp_ns = stampToReq ? (reqTimeNs + predNs) : (newest.receiveTimestamp_ns + predNs);
                    if (telem) telem->mark_prediction();
                }
                else {
                    out.receiveTimestamp_ns = stampToReq ? reqTimeNs : newest.receiveTimestamp_ns;
                }
            }
            else {
                out.hasVel = false; 
                out.hasAngVel = false;
                out.receiveTimestamp_ns = stampToReq ? reqTimeNs : newest.receiveTimestamp_ns;
            }
            if (telem) telem->mark_resample();
            return true;
        }

        const uint64_t lookbackNs = (uint64_t)(res_.lookback_s * 1e9);
        const uint64_t maxPredNs = (uint64_t)(res_.maxPredict_s * 1e9);
        uint64_t targetNs = (reqTimeNs > lookbackNs) ? (reqTimeNs - lookbackNs) : reqTimeNs;

        //adaptive filtering enabled
        if (res_.adaptive && snap.size() >= 2) {
            const uint64_t gapNs = newest.receiveTimestamp_ns - snap[1].receiveTimestamp_ns;
            const double alpha = std::clamp(res_.emaAlpha, 0.0, 1.0);
            if (!st_.emaInit) { 
                st_.emaGapNs = (double) gapNs; 
                st_.emaInit = true; 
            } else { 
                st_.emaGapNs = alpha * (double) gapNs + (1.0 - alpha) * st_.emaGapNs; 
            }
            const uint64_t safetyCapNs = (uint64_t)(res_.safetyCap_s * 1e9);
            const uint64_t safetyNs = std::min<uint64_t>((uint64_t)(st_.emaGapNs * 0.5) + 2'000'000ull, safetyCapNs);
            const uint64_t newestSafePast = (newest.receiveTimestamp_ns > safetyNs) ? (newest.receiveTimestamp_ns - safetyNs) : newest.receiveTimestamp_ns;
            if (targetNs > newestSafePast) targetNs = newestSafePast;

            if (telem) telem->mark_adaptive();
        }

        out = newest;

        // targetNs in future
        if (targetNs > newest.receiveTimestamp_ns) {
            // prediction disabled -> use latest frame
            if (maxPredNs == 0) {
                out = newest; 
                out.receiveTimestamp_ns = newest.receiveTimestamp_ns;
                out.hasVel = false; 
                out.hasAngVel = false;
            }
            // predict what the pose could be at future timestamp using extrapolation
            else {
                const Pose& a = newest;
                const Pose& b = (snap.size() > 1) ? snap[1] : newest;
                const double dt = (std::max)(1e-6, (double)(a.receiveTimestamp_ns - b.receiveTimestamp_ns) / 1e9);
                const double extra = (std::min)((double)maxPredNs / 1e9, (double)(targetNs - a.receiveTimestamp_ns) / 1e9);
                const uint64_t extraNs = (uint64_t)std::llround(extra * 1e9);
                const uint64_t poseTimeNs = a.receiveTimestamp_ns + extraNs;

                out = a;
                out.p = { a.p[0] + (a.p[0] - b.p[0]) / dt * extra,
                          a.p[1] + (a.p[1] - b.p[1]) / dt * extra,
                          a.p[2] + (a.p[2] - b.p[2]) / dt * extra };
                auto wxyz = posemath::angVelBetween(b.q, a.q, dt);

                std::array<double, 3> halfStep = {
                    0.5 * wxyz[0] * extra,
                    0.5 * wxyz[1] * extra,
                    0.5 * wxyz[2] * extra,
                };
                auto dq = posemath::qExp(halfStep);
                out.q = q_normalize(posemath::qMul(a.q, dq));
                out.w = wxyz; 
                out.hasAngVel = true;
                out.v = { (a.p[0] - b.p[0]) / dt, (a.p[1] - b.p[1]) / dt, (a.p[2] - b.p[2]) / dt }; out.hasVel = true;
                out.receiveTimestamp_ns = poseTimeNs;

                if (telem) telem->mark_prediction();
            }
        // targetNs in older history than we have frames (should not occur) -> freeze or use oldest frame
        } else if (targetNs <= oldest.receiveTimestamp_ns) {
            // if we ever outputted a frame to varjo, use it
            if (lastOutOpt) {
                out = *lastOutOpt; 
                out.receiveTimestamp_ns = targetNs;
                out.hasVel = false; 
                out.hasAngVel = false;
            // otherwise use oldest frame
            } else {
                out = oldest; 
                out.receiveTimestamp_ns = targetNs;
            }
        // targetNs is in between two existing frames -> interpolate
        } else {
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
            // none found -> use oldest frame
            if (!found) {
                out = oldest; 
                out.receiveTimestamp_ns = targetNs;
            }
            // surrounding frames found, saved in s0 and s1
            else {
                const double dt = (std::max)(1e-6, (double)(s1.receiveTimestamp_ns - s0.receiveTimestamp_ns) / 1e9);
                const double vx = (s1.p[0] - s0.p[0]) / dt, vy = (s1.p[1] - s0.p[1]) / dt, vz = (s1.p[2] - s0.p[2]) / dt;
                const double speed = std::sqrt(vx * vx + vy * vy + vz * vz);
                auto omg = posemath::angVelBetween(s0.q, s1.q, dt);
                const double omega = std::sqrt(omg[0] * omg[0] + omg[1] * omg[1] + omg[2] * omg[2]);

                // if the movement is two extreme and clamping enabled -> clamp
                if (clamp_.enabled && (speed > clamp_.maxSpeed || omega > clamp_.maxOmega)) {

                    if (telem) telem->mark_clamp();
                    out = (lastOutOpt ? *lastOutOpt : s0);
                    out.receiveTimestamp_ns = targetNs;
                    out.hasVel = false;
                    out.hasAngVel = false;
                    return true;
                }
                // interpolate
                const double span = dt;
                const double u = (double)(targetNs - s0.receiveTimestamp_ns) / 1e9 / span;
                out.p = posemath::lerpP(s0.p, s1.p, u);
                out.q = posemath::slerpQ(s0.q, s1.q, u);
                out.receiveTimestamp_ns = stampToReq ? reqTimeNs : targetNs;
                out.hasVel = true; 
                out.v = { vx, vy, vz };
                out.hasAngVel = true; 
                out.w = omg;
            }
        }

        if (telem) telem->mark_resample();
        return true;
    }

private:
    ResampleCfg     res_{};
    ClampCfg        clamp_{};
    ResamplerState  st_{};
};