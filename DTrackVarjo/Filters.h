#pragma once
#include <array>
#include <cstdint>
#include "PoseType.h"
#include "PoseMath.h"
#include "Telemetry.h"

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

    static inline double alpha(double cutoff, double Te) {
        if (Te <= 1e-6) Te = 1e-6;
        const double r = 2.0 * posemath::kPI * cutoff * Te;
        return r / (r + 1.0);
    }
    void setParams(double minCutoff, double beta_, double dCutoff) {
        minCut = minCutoff; 
        beta = beta_; 
        dCut = dCutoff;
    }
    double filter(double x, double Te) {
        if (Te <= 1e-6) Te = 1e-6;
        if (!has) { 
            xhat = x; 
            dxhat = 0.0; 
            has = true; 
            return xhat; 
        }
        const double dx = (x - xhat) / Te;
        const double a_d = alpha(dCut, Te);
        dxhat = a_d * dx + (1.0 - a_d) * dxhat;
        const double cutoff = minCut + beta * std::fabs(dxhat);
        const double a_x = alpha(cutoff, Te);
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
        rotWmagInit_ = false;
        stillLocked_ = false;
        stillSince_ = 0;
        for (int i = 0; i < 3; ++i) pos1e_[i] = OneEuro1D{};
        for (int i = 0; i < 3; ++i) rot1e_[i] = OneEuro1D{};
    }

    void apply(Pose& io, const Pose* lastOutOpt, PipelineTelemetry* telem = nullptr) {

        if (deadb_.enabled && io.hasVel) {
            auto dead = [](double x, double eps) { return (std::fabs(x) < eps) ? 0.0 : x; };
            io.v = { dead(io.v[0], deadb_.vThresh), dead(io.v[1], deadb_.vThresh), dead(io.v[2], deadb_.vThresh) };
            if (telem) telem->mark_deadband();
        }

        if (euro_.enabled) {
            if (!haveFiltered_) {
                filtered_ = io;
                haveFiltered_ = true;
                for (int i = 0; i < 3; ++i) { 
                    pos1e_[i].xhat = io.p[i]; 
                    pos1e_[i].dxhat = 0.0; 
                    pos1e_[i].has = true; 
                }
                rotWmagHat_ = 0.0; 
                rotWmagInit_ = true;
            }
            else {
                double Te = (std::max)(1e-6, (double)(io.receiveTimestamp_ns - filtered_.receiveTimestamp_ns) / 1e9);

                const double TeMin = 1.0 / 240.0, TeMax = 1.0 / 30.0;
                Te = std::clamp(Te, TeMin, TeMax);

                Pose f = io;
                for (int i = 0; i < 3; ++i)
                    f.p[i] = pos1e_[i].filter(io.p[i], Te);

                auto qd = posemath::qMul(posemath::qConj(filtered_.q), io.q);
                if (qd[0] < 0) { 
                    qd[0] = -qd[0]; 
                    qd[1] = -qd[1]; 
                    qd[2] = -qd[2]; 
                    qd[3] = -qd[3]; 
                }
                auto r = posemath::qLog(qd);

                const double a_d = OneEuro1D::alpha(euro_.rotDCut, Te);
                double wmag = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]) / Te;
                if (!rotWmagInit_) { 
                    rotWmagHat_ = wmag; 
                    rotWmagInit_ = true;
                } else { 
                    rotWmagHat_ = a_d * wmag + (1.0 - a_d) * rotWmagHat_; 
                }

                for (int i = 0; i < 3; ++i)
                    r[i] = rot1e_[i].filter(r[i], Te);

                auto qd_f = posemath::qExp(r);
                f.q = q_normalize(posemath::qMul(filtered_.q, qd_f));

                if (Te > 1e-6) {
                    f.hasVel = true;
                    f.v = { (f.p[0] - filtered_.p[0]) / Te, (f.p[1] - filtered_.p[1]) / Te, (f.p[2] - filtered_.p[2]) / Te };
                    f.hasAngVel = true;
                    f.w = posemath::angVelBetween(filtered_.q, f.q, Te);
                }
                else {
                    f.hasVel = false; 
                    f.hasAngVel = false;
                }

                f.receiveTimestamp_ns = io.receiveTimestamp_ns;
                filtered_ = f;
                io = f;
            }
        }
        if (telem) telem->mark_oneeuro();

        if (still_.enabled) {
            double vmag = 0.0, wmag = 0.0;
            if (io.hasVel) {
                vmag = posemath::vecLen3(io.v);
            }
            else if (lastOutOpt) {
                const double Te = (std::max)(1e-6, (double)(io.receiveTimestamp_ns - lastOutOpt->receiveTimestamp_ns) / 1e9);
                vmag = std::sqrt(
                    std::pow((io.p[0] - lastOutOpt->p[0]) / Te, 2) +
                    std::pow((io.p[1] - lastOutOpt->p[1]) / Te, 2) +
                    std::pow((io.p[2] - lastOutOpt->p[2]) / Te, 2));
            }

            if (io.hasAngVel) {
                wmag = std::sqrt(io.w[0] * io.w[0] + io.w[1] * io.w[1] + io.w[2] * io.w[2]);
            }
            else if (lastOutOpt) {
                const double Te = (std::max)(1e-6, (double)(io.receiveTimestamp_ns - lastOutOpt->receiveTimestamp_ns) / 1e9);
                auto wtmp = posemath::angVelBetween(lastOutOpt->q, io.q, Te);
                wmag = std::sqrt(wtmp[0] * wtmp[0] + wtmp[1] * wtmp[1] + wtmp[2] * wtmp[2]);
            }

            const bool nearStill = (vmag < still_.vThresh) && (wmag < still_.wThresh);
            if (nearStill) {
                if (!stillLocked_) {
                    if (stillSince_ == 0) stillSince_ = io.receiveTimestamp_ns;
                    if (io.receiveTimestamp_ns - stillSince_ >= still_.dwell_ns)
                        stillLocked_ = true;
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
    double    rotWmagHat_ = 0.0;
    bool      rotWmagInit_ = false;

    bool      stillLocked_ = false;
    uint64_t  stillSince_ = 0;
};