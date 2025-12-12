#pragma once
#include <array>
#include <cstdint>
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
    double xhat = 0.0;
    double dxhat = 0.0;
    bool   has = false;

    double minCut = 1.8;
    double beta = 0.01;
    double dCut = 1.0;

    static inline double alpha(double cutoff, double dt) {
        if (dt <= 1e-6) dt = 1e-6;
        const double r = 2.0 * kPI * cutoff * dt;
        return r / (r + 1.0);
    }
    void setParams(double minCutoff, double beta_, double dCutoff) {
        minCut = minCutoff; 
        beta = beta_; 
        dCut = dCutoff;
    }
    double filter(double x, double dt) {
        if (dt <= 1e-6) dt = 1e-6;
        if (!has) { 
            xhat = x; 
            dxhat = 0.0; 
            has = true; 
            return xhat; 
        }
        const double dx = (x - xhat) / dt;
        const double a_d = alpha(dCut, dt);
        dxhat = a_d * dx + (1.0 - a_d) * dxhat;
        const double cutoff = minCut + beta * std::fabs(dxhat);
        const double a_x = alpha(cutoff, dt);
        xhat = a_x * x + (1.0 - a_x) * xhat;
        return xhat;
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
        haveFiltered_ = false;
        stillLocked_ = false;
        stillSince_ = 0;
        for (int i = 0; i < 3; ++i) {
            pos1e_[i] = OneEuro1D{};
            pos1e_[i].setParams(euro_.posMinCut, euro_.posBeta, euro_.posDCut);
        }
        for (int i = 0; i < 3; ++i) {
            rot1e_[i] = OneEuro1D{};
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
                    pos1e_[i].xhat = io.p[i]; 
                    pos1e_[i].dxhat = 0.0; 
                    pos1e_[i].has = true; 
                }
            }
            // all other frames: perform 1Eur
            else {
                // linear filtering
                double dt = dt_seconds(io.receiveTimestamp_ns, filtered_.receiveTimestamp_ns);

                const double dtMin = 1.0 / 240.0, dtMax = 1.0 / 30.0;
                dt = std::clamp(dt, dtMin, dtMax);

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

                const double a_d = OneEuro1D::alpha(euro_.rotDCut, dt);
                double wmag = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]) / dt;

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
                const double dt = dt_seconds(io.receiveTimestamp_ns, lastOutOpt->receiveTimestamp_ns);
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
};