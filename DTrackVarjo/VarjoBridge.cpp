#include "pch.h"
#include "Varjo_types.h"
#include "Varjo_plugin_common.h"
#include "Varjo_plugin.h"
#include "Varjo_version.h"

#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <algorithm>
#include <atomic>
#include <new>
#include <vector>
#include <string>
#include <cstdio>

#include "MonotonicClock.h"
#include "PoseRing.h"
#include "DTrackReceiver.h"
#include "DTrackParser.h"
#include "PosePipeline.h"
#include "Resampler.h"
#include "Filters.h"

struct PluginState;
static void logMsg(PluginState* st, const char* fmt, ...);

struct PluginState {
    const varjo_PluginUtilityAPI* util = nullptr;
    varjo_PluginUtilitySession    utilSession = nullptr;

    PoseRing          ring{ 4096 };
    DTrackReceiver    recv{ ring };

    PosePipeline      pipeline;
    OutputCfg         outCfg{};

    std::atomic<int64_t> frameNo{ 0 };

    bool fillAndReturn(varjo_DevicePose& outPose, const Pose& out) {
        outPose.timeStamp = out.receiveTimestamp_ns;
        outPose.frameNo = frameNo.fetch_add(1);
        outPose.position = { out.p[0], out.p[1], out.p[2] };
        outPose.rotation = { out.q[0], out.q[1], out.q[2], out.q[3] };
        outPose.velocity = { out.hasVel ? out.v[0] : 0, out.hasVel ? out.v[1] : 0, out.hasVel ? out.v[2] : 0 };
        outPose.angularVelocity = { out.hasAngVel ? out.w[0] : 0, out.hasAngVel ? out.w[1] : 0, out.hasAngVel ? out.w[2] : 0 };
        outPose.acceleration = { 0,0,0 };
        outPose.confidence = out.confidence;
        outPose.poseFlags =
            varjo_PoseFlags_Ok | varjo_PoseFlags_HasPosition | varjo_PoseFlags_HasRotation |
            (out.hasVel ? varjo_PoseFlags_HasVelocity : 0) |
            (out.hasAngVel ? varjo_PoseFlags_HasAngularVelocity : 0);
        return true;
    }
};

static PluginState* asState(varjo_PluginContext ctx) { return reinterpret_cast<PluginState*>(ctx); }
static varjo_PluginContext asCtx(PluginState* s) { return reinterpret_cast<varjo_PluginContext>(s); }

static void logMsg(PluginState* st, const char* fmt, ...)
{
    if (!st || !st->util) return;
    char buf[512];
    va_list ap; 
    va_start(ap, fmt);
    _vsnprintf_s(buf, sizeof(buf), _TRUNCATE, fmt, ap);
    va_end(ap);
    st->util->WriteLogMessage(st->utilSession, buf);
}

extern "C" VARJO_API varjo_PluginType varjo_GetPluginType()
{
    return varjo_PluginType_HMD_Tracker;
}
extern "C" VARJO_API uint64_t varjo_GetPluginAPIVersion()
{
    return VARJO_PLUGIN_API_VERSION;
}
extern "C" VARJO_API const char* varjo_GetPluginName()
{
    return "ART Tracking Driver";
}
extern "C" VARJO_API const char* varjo_GetPluginStatusDescription(varjo_PluginStatus status)
{
    switch (status) {
    case varjo_PluginStatus_OK: return "OK";
    default:                    return "Unknown/Custom";
    }
}

extern "C" VARJO_API varjo_PluginStatus varjo_PluginInit(const varjo_PluginUtilityAPI* util, varjo_PluginUtilitySession sess, varjo_PluginContext* ctx)
{
    auto* st = new PluginState();
    st->util = util; 
    st->utilSession = sess;
    *ctx = asCtx(st);

    logMsg(st, "[Init] Plugin init. API=%llu", (unsigned long long)VARJO_PLUGIN_API_VERSION);
    if (st->util) {
        auto t = st->util->GetCurrentSystemTime(st->utilSession);
        logMsg(st, "[Init] Varjo system time (ns)=%lld", (long long)t);
    }
    return varjo_PluginStatus_OK;
}

extern "C" VARJO_API varjo_PluginStatus varjo_PluginShutdown(varjo_PluginContext* ctx)
{
    if (!ctx || !*ctx) return varjo_PluginStatus_OK;
    auto* st = asState(*ctx);
    logMsg(st, "[Shutdown] Shutting down plugin");
    if (st->recv.running()) st->recv.stop();
    delete st; 
    *ctx = nullptr;
    return varjo_PluginStatus_OK;
}

static inline std::string toLower(std::string s) { 
    for (auto& c : s) c = char(::tolower((unsigned char)c)); 
    return s; 
}

extern "C" VARJO_API varjo_PluginStatus varjo_TrackerStart(varjo_PluginContext context)
{
    auto* st = asState(context);
    if (!st) return (varjo_PluginStatus)-1;

    st->recv.setLogger([st](const char* m) { logMsg(st, "[Recv] %s", m); });

    if (st->util) {
        st->recv.setTimeSource([st]() -> uint64_t {
            return static_cast<uint64_t>(st->util->GetCurrentSystemTime(st->utilSession));
            });
        logMsg(st, "[TrackerStart] Using Varjo Utility time as timestamp source");
    }

    auto readString = [&](const char* key, std::string& out)->bool {
        if (!st->util) return false;
        char buf[512] = {};
        bool ok = st->util->GetConfigurationString(st->utilSession, key, buf, sizeof(buf));
        if (ok && buf[0] != '\0') { 
            out = buf; 
            return true; 
        }
        return false;
        };
    auto readInt = [&](const char* key, int& out)->bool { 
        std::string s; 
        if (!readString(key, s)) return false; 
        try { 
            out = std::stoi(s); 
            return true; 
        } catch (...) { 
            return false; 
        } 
        };
    auto readDouble = [&](const char* key, double& out)->bool { 
        std::string s; 
        if (!readString(key, s)) return false; 
        try { 
            out = std::stod(s); 
            return true; 
        } catch (...) { 
            return false; 
        } 
        };
    auto readBool = [&](const char* key, bool& dst)->bool {
        std::string v; 
        if (!readString(key, v)) return false; 
        v = toLower(v);
        if (v == "1" || v == "true" || v == "yes" || v == "on") { 
            dst = true;  
            return true; 
        }
        if (v == "0" || v == "false" || v == "no" || v == "off") { 
            dst = false; 
            return true; 
        }
        return false;
        };
    auto readDoubleMs = [&](const char* key, double& dstSeconds)->bool {
        std::string v; 
        if (!readString(key, v)) return false;
        char* end = nullptr; 
        double ms = std::strtod(v.c_str(), &end);
        if (end == v.c_str()) return false; 
        dstSeconds = ms / 1000.0; 
        return true;
        };

    //Network
    DTrackReceiver::Settings net{}; 
    net.ip = "192.168.0.102"; 
    net.port = 5000; 
    net.bodyId = 1;
    std::string s;
    if (readString("serverAddress", s)) net.ip = s;
    readInt("port", net.port);
    readInt("bodyId", net.bodyId);
    const int userBodyId = net.bodyId; 
    net.bodyId = (std::max)(0, userBodyId - 1);

    // Resample
    ResampleCfg res{};
    readBool("enableResample", res.enabled);
    readBool("resample.adaptive", res.adaptive);
    if (readDoubleMs("resample.lookback_ms", res.lookback_s)) res.lookback_s = std::clamp(res.lookback_s, 0.0, 0.050);
    if (readDoubleMs("resample.maxPredict_ms", res.maxPredict_s)) res.maxPredict_s = std::clamp(res.maxPredict_s, 0.0, 0.010);
    readDouble("resample.emaAlpha", res.emaAlpha);
    { 
        double cap_ms; 
        if (readDoubleMs("resample.safetyCap_ms", cap_ms)) res.safetyCap_s = std::clamp(cap_ms, 0.0, 0.050); 
    }

    // Prediction
    bool enablePredict = true; 
    readBool("enablePredict", enablePredict);
    if (!enablePredict) res.maxPredict_s = 0.0;

    // Clamp/Gate
    ClampCfg clamp{};
    readBool("enableClamp", clamp.enabled);
    readDouble("clamp.maxSpeed_mps", clamp.maxSpeed);
    { 
        double om_dps; 
        if (readDouble("clamp.maxOmega_dps", om_dps)) clamp.maxOmega = om_dps * (posemath::kPI / 180.0); 
    }

    // Deadband
    DeadbandCfg deadb{};
    readBool("enableDeadband", deadb.enabled);
    {
        double v_mmps; 
        if (readDouble("deadband.vThresh_mmps", v_mmps)) deadb.vThresh = v_mmps / 1000.0;
        double w_dps;  
        if (readDouble("deadband.wThresh_degps", w_dps))  deadb.wThresh = w_dps * (posemath::kPI / 180.0);
    }

    // One-Euro
    OneEuroCfg euro{};
    readBool("enableOneEuro", euro.enabled);
    readDouble("oneEuro.posMinCut_hz", euro.posMinCut);
    readDouble("oneEuro.posBeta", euro.posBeta);
    readDouble("oneEuro.posDCut_hz", euro.posDCut);
    readDouble("oneEuro.rotMinCut_hz", euro.rotMinCut);
    readDouble("oneEuro.rotBeta", euro.rotBeta);
    readDouble("oneEuro.rotDCut_hz", euro.rotDCut);

    // Stillness
    StillnessCfg still{};
    readBool("enableStillnessLock", still.enabled);
    {
        double dwell_ms; 
        if (readDoubleMs("still.dwell_ms", dwell_ms)) still.dwell_ns = (uint64_t)std::llround(dwell_ms * 1e6);
        double v_mmps; 
        if (readDouble("still.vThresh_mmps", v_mmps)) still.vThresh = v_mmps / 1000.0;
        double w_dps;  
        if (readDouble("still.wThresh_degps", w_dps)) still.wThresh = w_dps * (posemath::kPI / 180.0);
    }

    // Output
    OutputCfg out{};
    readBool("output.publishVelocities", out.publishVelocities);
    readBool("output.stampToReq", out.stampToReq);
    st->outCfg = out;

    // configure pipeline
    st->pipeline.configure(res, clamp, deadb, euro, still, out);

    // log config
    char msg[256];
    std::snprintf(msg, sizeof(msg),
        "[Cfg] res=%d lb=%.1fms pred=%.1fms adapt=%d ema=%.2f cap=%.1fms | clamp=%d v<=%.2f m/s w<=%.1f rad/s | 1euro=%d | dead=%d | still=%d | vel=%d stamp=%d",
        (int)res.enabled, res.lookback_s * 1000.0, res.maxPredict_s * 1000.0, (int)res.adaptive, res.emaAlpha, res.safetyCap_s * 1000.0,
        (int)clamp.enabled, clamp.maxSpeed, clamp.maxOmega,
        (int)euro.enabled, (int)deadb.enabled, (int)still.enabled, (int)out.publishVelocities, (int)out.stampToReq);
    logMsg(st, "%s", msg);

    // start receiver
    st->recv.configure(net);
    if (!st->recv.start()) {
        if (st->util) {
            st->util->SetPluginSystemState(
                st->utilSession, varjo_PluginSystemState_CriticalError, "DTRACK start failed");
            st->util->WriteLogMessage(
                st->utilSession, "DTrackReceiver failed to start (socket/bind?)");
        }
        return (varjo_PluginStatus)-1;
    }

    return varjo_PluginStatus_OK;
}

extern "C" VARJO_API varjo_PluginStatus varjo_TrackerStop(varjo_PluginContext context)
{
    auto* st = asState(context);
    st->recv.stop();
    if (st->util) st->util->SetPluginSystemState(st->utilSession, varjo_PluginSystemState_OK, "Stopped");
    st->pipeline.reset();
    return varjo_PluginStatus_OK;
}

extern "C" VARJO_API varjo_PluginStatus varjo_GetHMDPose(
    varjo_PluginContext context, varjo_Nanoseconds reqTimeNs, varjo_DevicePose* pose)
{
    auto* st = asState(context);
    if (!pose || !st) return (varjo_PluginStatus)-1;

    Pose out{};
    if (!st->pipeline.sampleAndFilter(st->ring, (uint64_t)reqTimeNs, out)) {
        std::memset(pose, 0, sizeof(*pose));
        pose->timeStamp = reqTimeNs;
        pose->poseFlags = varjo_PoseFlags_TrackingLost;
        return varjo_PluginStatus_OK;
    }

    st->fillAndReturn(*pose, out);
    return varjo_PluginStatus_OK;
}