#pragma once
#include <vector>
#include <cstdint>
#include "PoseType.h"
#include "PoseRing.h"
#include "Resampler.h"
#include "Filters.h"
#include "Telemetry.h"
/*
struct PoseLogRow {
    uint64_t t_ns = 0;
    uint64_t dt_ns = 0;

    std::array<double, 3> raw_p{};
    std::array<double, 4> raw_q{};

    std::array<double, 3> res_p{};
    std::array<double, 4> res_q{};

    std::array<double, 3> filt_p{};
    std::array<double, 4> filt_q{};
};

class CsvPoseLogger {
public:
    void set_path(std::string path) {
        std::lock_guard<std::mutex> lk(mu_);
        path_ = std::move(path);
    }

    void reset() {
        std::lock_guard<std::mutex> lk(mu_);
        rows_.clear();
        last_flush_ns_ = 0;
        last_in_ns_ = 0;
    }

    // append a row; flush every ~5 seconds (based on input timestamp domain)
    void push(const Pose& raw, const Pose& res, const Pose& filtered, uint64_t effective_ts_ns) {
        std::lock_guard<std::mutex> lk(mu_);

        PoseLogRow r;
        r.t_ns = effective_ts_ns;

        if (last_in_ns_ != 0 && effective_ts_ns > last_in_ns_) r.dt_ns = effective_ts_ns - last_in_ns_;
        else r.dt_ns = 0;

        r.raw_p = raw.p;
        r.raw_q = raw.q;
        r.res_p = res.p;
        r.res_q = res.q;
        r.filt_p = filtered.p;
        r.filt_q = filtered.q;

        rows_.push_back(r);
        last_in_ns_ = effective_ts_ns;

        if (last_flush_ns_ == 0) last_flush_ns_ = effective_ts_ns;

        constexpr uint64_t kFlushPeriodNs = 5'000'000'000ULL;
        if (effective_ts_ns >= last_flush_ns_ + kFlushPeriodNs) {
            flush_unsafe_();
            last_flush_ns_ = effective_ts_ns;
        }
    }

private:
    void flush_unsafe_() {
        if (rows_.empty()) return;

        // header if file missing/empty
        bool need_header = true;
        {
            std::ifstream fin(path_, std::ios::in);
            if (fin.good()) {
                const int c = fin.peek();
                need_header = (c == std::ifstream::traits_type::eof());
            }
        }

        std::ofstream fout(path_, std::ios::out | std::ios::app);
        if (!fout.good()) {
            rows_.clear();
            return;
        }

        fout << std::setprecision(17);

        if (need_header) {
            fout
                << "t_ns,dt_ns,"
                << "raw_px,raw_py,raw_pz,raw_qw,raw_qx,raw_qy,raw_qz,"
                << "res_px,res_py,res_pz,res_qw,res_qx,res_qy,res_qz,"
                << "filt_px,filt_py,filt_pz,filt_qw,filt_qx,filt_qy,filt_qz\n";
        }

        for (const auto& r : rows_) {
            fout
                << r.t_ns << "," << r.dt_ns << ","
                << r.raw_p[0] << "," << r.raw_p[1] << "," << r.raw_p[2] << ","
                << r.raw_q[0] << "," << r.raw_q[1] << "," << r.raw_q[2] << "," << r.raw_q[3] << ","
                << r.res_p[0] << "," << r.res_p[1] << "," << r.res_p[2] << ","
                << r.res_q[0] << "," << r.res_q[1] << "," << r.res_q[2] << "," << r.res_q[3] << ","
                << r.filt_p[0] << "," << r.filt_p[1] << "," << r.filt_p[2] << ","
                << r.filt_q[0] << "," << r.filt_q[1] << "," << r.filt_q[2] << "," << r.filt_q[3]
                << "\n";
        }

        rows_.clear();
    }

    std::mutex mu_;
    std::string path_ = "C:\\temp\\pipeline_pose_log.csv";
    std::vector<PoseLogRow> rows_;

    uint64_t last_flush_ns_ = 0;
    uint64_t last_in_ns_ = 0;
};*/

class PosePipeline {
public:
    void configure(const ResampleCfg& r, const ClampCfg& clamp, const OneEuroCfg& euro, const OutputCfg& outCfg)
    {
        resampler_.configure(r, clamp);
        filters_.configure(euro, outCfg);
        outCfg_ = outCfg;
    }

    void reset() {
        resampler_.reset();
        filters_.reset();
        scratch_.clear();
        hasLastOut_ = false;
        lastOut_ = Pose{};
        //logger_.reset();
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
            filters_.apply(held, last, reqTimeNs, telem);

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
        Pose res{};

        if (!resampler_.resample(scratch_, reqTimeNs, out, last, telem))
            return false;

        res = out;
        filters_.apply(out, last, reqTimeNs, telem);

        if (telem && telem->trace) telem->trace->out_pose = out;


        //logger_.push(scratch_[0], res, out, out.receiveTimestamp_ns);
        lastOut_ = out;
        hasLastOut_ = true;
        return true;
    }

private:
    PoseResampler  resampler_{};
    Filters filters_{};
    OutputCfg      outCfg_{};
    std::vector<Pose> scratch_;
    Pose           lastOut_{};
    bool           hasLastOut_ = false;

    //CsvPoseLogger logger_{};
};