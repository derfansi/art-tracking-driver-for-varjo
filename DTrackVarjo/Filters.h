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

struct DeadbandCfg {
    bool   enabled = true;
    double vThresh = 0.0002;
    double wThresh = 0.0015;
};

struct OneEuroCfg {
    bool   enabled = true;

    double posMinCut = 1.8;
    double posBeta = 0.01;
    double posDCut = 1.0;

    double rotMinCut = 3.0;
    double rotBeta = 0.02;
    double rotDCut = 1.0;
};

struct StillnessCfg {
    bool     enabled = false;
    double   vThresh = 0.0002;
    double   wThresh = 0.0015;
    uint64_t dwell_ns = 200'000'000;
};

struct OutputCfg {
    bool publishVelocities = true;
    bool stampToReq = false;
};

struct OneEuro1D {
    // verifizierter Filter (heap, damit kein Copy/Double-Free)
    std::unique_ptr<OneEuroFilter> impl;

    // gespeicherte Parameter (damit reset/prime wieder aufbauen kann)
    double minCut = 1.8;
    double beta = 0.01;
    double dCut = 1.0;

    // Start-Frequenz für den Filter (wird pro Sample überschrieben via setFrequency)
    double initFreqHz = 120.0;

    OneEuro1D() = default;

    // wichtig: nicht kopierbar (OneEuroFilter enthält Raw Pointer)
    OneEuro1D(const OneEuro1D&) = delete;
    OneEuro1D& operator=(const OneEuro1D&) = delete;

    // move ist ok (unique_ptr ist moveable)
    OneEuro1D(OneEuro1D&&) = default;
    OneEuro1D& operator=(OneEuro1D&&) = default;

    void setParams(double minCutoff, double beta_, double dCutoff, double freqHz = 120.0) {
        minCut = minCutoff;
        beta = beta_;
        dCut = dCutoff;
        initFreqHz = freqHz;
        // neu aufbauen -> reset + neue Parameter
        impl = std::make_unique<OneEuroFilter>(initFreqHz, minCut, beta, dCut);
    }

    void resetState() {
        impl = std::make_unique<OneEuroFilter>(initFreqHz, minCut, beta, dCut);
    }

    // einmalig initialisieren ("erste Messung" setzen)
    void prime(double x) {
        if (!impl) resetState();
        (void)impl->filter(x, UndefinedTime);  // erste Ausgabe = x, Zustand wird initialisiert
    }

    // deine alte Signatur bleibt: filter(x, dt)
    double filter(double x, double dt) {
        if (!impl) resetState();
        if (dt <= 1e-6) dt = 1e-6;
        // du clampst dt ohnehin in PoseFilterChain (dtMin/dtMax),
        // hier nur ein safety-net:
        impl->setFrequency(1.0 / dt);
        return impl->filter(x, UndefinedTime);
    }
};

class PoseFilterChain {
public:
    void configure(const DeadbandCfg& d, const OneEuroCfg& e, const StillnessCfg& s, const OutputCfg& outCfg) {
        deadb_ = d; 
        euro_ = e; 
        still_ = s; 
        outCfg_ = outCfg;
        for (int i = 0; i < 3; ++i) pos1e_[i].setParams(euro_.posMinCut, euro_.posBeta, euro_.posDCut);
        for (int i = 0; i < 3; ++i) rot1e_[i].setParams(euro_.rotMinCut, euro_.rotBeta, euro_.rotDCut);
    }
    void reset() {
        dtHistCount_ = 0;
        dtHistIdx_ = 0;
        dtHist_.fill(0.0);
        haveFiltered_ = false;
        stillLocked_ = false;
        stillSince_ = 0;
        for (int i = 0; i < 3; ++i) {
            pos1e_[i].setParams(euro_.posMinCut, euro_.posBeta, euro_.posDCut);
            rot1e_[i].setParams(euro_.rotMinCut, euro_.rotBeta, euro_.rotDCut);
        }
    }

    void apply(Pose& io, const Pose* lastOutOpt, PipelineTelemetry* telem = nullptr) {

        // apply deadband if enabled -> remove all velocity components < vThresh to remove tiny wobble
        if (deadb_.enabled && io.hasVel) {
            auto dead = [](double x, double eps) { return (std::fabs(x) < eps) ? 0.0 : x; };
            io.v = { dead(io.v[0], deadb_.vThresh), dead(io.v[1], deadb_.vThresh), dead(io.v[2], deadb_.vThresh) };
            if (telem) telem->mark_deadband();
        }

        // apply 1Eur if enabled -> fast movements, less smoothing; slow movements, more smoothing (less jitter)
        if (euro_.enabled) {
            // first frame: don't filter yet but setup with info from first frame
            if (!haveFiltered_) {
                filtered_ = io;
                haveFiltered_ = true;
                for (int i = 0; i < 3; ++i) { 
                    pos1e_[i].prime(io.p[i]);
                    rot1e_[i].prime(0.0);
                }
            }
            // all other frames: perform 1Eur
            else {
                // linear filtering
                double dtRaw = dt_seconds(io.receiveTimestamp_ns, filtered_.receiveTimestamp_ns);

                push_dt_(dtRaw);
                double dt = clamp_dt_adaptive_(dtRaw);

                Pose f = io;
                for (int i = 0; i < 3; ++i)
                    f.p[i] = pos1e_[i].filter(io.p[i], dt);

                // angular filtering
                auto qd = qMul(qConj(filtered_.q), io.q);
                if (qd[0] < 0) { 
                    qd[0] = -qd[0]; 
                    qd[1] = -qd[1]; 
                    qd[2] = -qd[2]; 
                    qd[3] = -qd[3]; 
                }
                auto r = qLog(qd);

                for (int i = 0; i < 3; ++i)
                    r[i] = rot1e_[i].filter(r[i], dt);

                auto qd_f = qExp(r);
                f.q = q_normalize(qMul(filtered_.q, qd_f));

                // recompute velocities from filtered motion
                if (dt > 1e-6) {
                    f.hasVel = true;
                    f.v = { (f.p[0] - filtered_.p[0]) / dt, (f.p[1] - filtered_.p[1]) / dt, (f.p[2] - filtered_.p[2]) / dt };
                    f.hasAngVel = true;
                    f.w = angVelBetween(filtered_.q, f.q, dt);
                }
                else {
                    f.hasVel = false; 
                    f.hasAngVel = false;
                }

                f.receiveTimestamp_ns = io.receiveTimestamp_ns;
                filtered_ = f;
                io = f;
                if (telem) telem->mark_oneeuro();
            }
        }

        // apply stillness lock if enabled -> lock pose when movement too small
        if (still_.enabled) {
            // get scalar linear speed
            double vmag = 0.0, wmag = 0.0;
            if (io.hasVel) {
                vmag = vecLen3(io.v);
            }
              // fallback: from last outputted frame
            else if (lastOutOpt) {
                double dt = dt_seconds(io.receiveTimestamp_ns, lastOutOpt->receiveTimestamp_ns);
                if (dt <= 1e-6) dt = 1e-6;
                vmag = std::sqrt(
                    std::pow((io.p[0] - lastOutOpt->p[0]) / dt, 2) +
                    std::pow((io.p[1] - lastOutOpt->p[1]) / dt, 2) +
                    std::pow((io.p[2] - lastOutOpt->p[2]) / dt, 2));
            }

            // and scalar angular speed
            if (io.hasAngVel) {
                wmag = std::sqrt(io.w[0] * io.w[0] + io.w[1] * io.w[1] + io.w[2] * io.w[2]);
            }
              // fallback: from last outputted frame
            else if (lastOutOpt) {
                const double dt = dt_seconds(io.receiveTimestamp_ns, lastOutOpt->receiveTimestamp_ns);
                auto wtmp = angVelBetween(lastOutOpt->q, io.q, dt);
                wmag = std::sqrt(wtmp[0] * wtmp[0] + wtmp[1] * wtmp[1] + wtmp[2] * wtmp[2]);
            }

            // lock if scalar is below threshold for at least dwell_ns
            const bool nearStill = (vmag < still_.vThresh) && (wmag < still_.wThresh);
            if (nearStill) {
                if (!stillLocked_) {
                    if (stillSince_ == 0) stillSince_ = io.receiveTimestamp_ns;
                    if (io.receiveTimestamp_ns - stillSince_ >= still_.dwell_ns)
                        stillLocked_ = true;
                }
                else {
                    // freeze output to last output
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

        // finally: publish velocities (or rather unpublish if disabled)
        if (!outCfg_.publishVelocities) { 
            io.hasVel = false; 
            io.hasAngVel = false; 
        }
    }

private:
    DeadbandCfg deadb_{};
    OneEuroCfg  euro_{};
    StillnessCfg still_{};
    OutputCfg   outCfg_{};

    OneEuro1D pos1e_[3];
    OneEuro1D rot1e_[3];
    Pose      filtered_{};
    bool      haveFiltered_ = false;

    bool      stillLocked_ = false;
    uint64_t  stillSince_ = 0;

    // --- Adaptive dt clamp (median-based) ---
    static constexpr int kDtWin = 64;
    std::array<double, kDtWin> dtHist_{};
    int dtHistCount_ = 0;
    int dtHistIdx_ = 0;

    // ART ist 500 Hz => erwartetes dt ~ 2ms
    double dtFallback_ = 1.0 / 500.0;

    // Absolute Schutzplanken (damit Varjo-Requests o.Ä. die Statistik nicht kaputt machen)
    double dtAbsMin_ = 0.0005; // 0.5 ms
    double dtAbsMax_ = 0.0200; // 20 ms

    void push_dt_(double dt) {
        if (!std::isfinite(dt)) return;
        // nur plausible Sensor-dt-Werte sammeln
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

        // optional: exakter Median für gerade Count (mit zweitem nth_element)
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
        // relative Grenzen um Median
        double dtMin = (std::max)(dtAbsMin_, 0.5 * med);
        double dtMax = (std::min)(dtAbsMax_, 2.0 * med);

        // falls es aus irgendeinem Grund invertiert
        if (dtMin > dtMax) { dtMin = dtAbsMin_; dtMax = dtAbsMax_; }

        return std::clamp(dtRaw, dtMin, dtMax);
    }
};