#pragma once
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include "PoseType.h"
#include "PoseMath.h"
#include "Telemetry.h"

struct ResampleCfg {
    bool   enabled = true;
    bool   adaptive = true;
    double lookback_s = 0.012;
    double maxPredict_s = 0.03;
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


                const double dtPred = (std::max)(0.0, res_.maxPredict_s);
                if (dtPred > 0.0) {
                    out.p = linearVel(newest, out, dtPred);
                    const std::array<double, 3> halfStep = { 0.5 * out.w[0] * dtPred,
                                                            0.5 * out.w[1] * dtPred,
                                                            0.5 * out.w[2] * dtPred };
                    out.q = q_normalize(qMul(newest.q, qExp(halfStep)));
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
                const double dt = dt_seconds(a.receiveTimestamp_ns, b.receiveTimestamp_ns);
                if (!(dt > 1e-6)) {
                    // keine sinnvolle Ableitung möglich -> kein Predict
                    out = a;
                    out.receiveTimestamp_ns = stampToReq ? reqTimeNs : a.receiveTimestamp_ns;
                    out.hasVel = false;
                    out.hasAngVel = false;
                    return true;
                }

                const double extra = (std::min)((double)maxPredNs / 1e9,
                    (double)(targetNs - a.receiveTimestamp_ns) / 1e9);
                const uint64_t extraNs = (uint64_t)std::llround(extra * 1e9);
                const uint64_t poseTimeNs = a.receiveTimestamp_ns + extraNs;

                std::array<double, 3> vRaw = {
                    (a.p[0] - b.p[0]) / dt,
                    (a.p[1] - b.p[1]) / dt,
                    (a.p[2] - b.p[2]) / dt
                };
                std::array<double, 3> wRaw = angVelBetween(b.q, a.q, dt);

                if (!finite3(vRaw) || !finite3(wRaw)) {
                    out = a;
                    out.receiveTimestamp_ns = poseTimeNs;
                    out.hasVel = false;
                    out.hasAngVel = false;
                    return true;
                }

                auto vClamped = clamp_.enabled ? clampMagnitude(vRaw, clamp_.maxSpeed) : vRaw;
                auto wClamped = clamp_.enabled ? clampMagnitude(wRaw, clamp_.maxOmega) : wRaw;

                if (telem && clamp_.enabled &&
                    (vecLen3(vRaw) > clamp_.maxSpeed || vecLen3(wRaw) > clamp_.maxOmega)) {
                    telem->mark_clamp();
                }

                out = a;

                // Position via vClamped
                out.p = { a.p[0] + vClamped[0] * extra,
                          a.p[1] + vClamped[1] * extra,
                          a.p[2] + vClamped[2] * extra };

                // Rotation via wClamped (in rad/s)
                std::array<double, 3> halfStep = {
                    0.5 * wClamped[0] * extra,
                    0.5 * wClamped[1] * extra,
                    0.5 * wClamped[2] * extra
                };
                out.q = q_normalize(qMul(a.q, qExp(halfStep)));

                out.hasVel = true;     out.v = vClamped;
                out.hasAngVel = true;  out.w = wClamped;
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
                const double dt = dt_seconds(s1.receiveTimestamp_ns, s0.receiveTimestamp_ns);

                // dt-Guard: wenn dt kaputt/zu klein ist, lieber "nearest" statt explodierende v/w
                if (!(dt > 1e-6)) {
                    out = s1;
                    out.receiveTimestamp_ns = stampToReq ? reqTimeNs : targetNs;
                    out.hasVel = false;
                    out.hasAngVel = false;
                    return true;
                }

                // u lieber direkt aus ns (robuster als /span in Sekunden)
                double u = (double)(targetNs - s0.receiveTimestamp_ns) /
                    (double)(s1.receiveTimestamp_ns - s0.receiveTimestamp_ns);
                u = std::clamp(u, 0.0, 1.0);

                // Pose immer interpolieren
                out.p = lerpP(s0.p, s1.p, u);
                out.q = slerpQ(s0.q, s1.q, u);
                out.receiveTimestamp_ns = stampToReq ? reqTimeNs : targetNs;

                // v/w schätzen
                std::array<double, 3> vRaw = {
                    (s1.p[0] - s0.p[0]) / dt,
                    (s1.p[1] - s0.p[1]) / dt,
                    (s1.p[2] - s0.p[2]) / dt
                };
                std::array<double, 3> wRaw = angVelBetween(s0.q, s1.q, dt);

                if (!finite3(vRaw) || !finite3(wRaw)) {
                    out.hasVel = false;
                    out.hasAngVel = false;
                    return true;
                }

                // clamp (skalieren statt freeze)
                auto vClamped = clamp_.enabled ? clampMagnitude(vRaw, clamp_.maxSpeed) : vRaw;
                auto wClamped = clamp_.enabled ? clampMagnitude(wRaw, clamp_.maxOmega) : wRaw;

                if (telem && clamp_.enabled && (vecLen3(vRaw) > clamp_.maxSpeed || vecLen3(wRaw) > clamp_.maxOmega)) {
                    telem->mark_clamp();
                }

                out.hasVel = true; out.v = vClamped;
                out.hasAngVel = true; out.w = wClamped;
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