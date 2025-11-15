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
#include <numbers>
#include <cmath>

#include "MonotonicClock.h"
#include "PoseRing.h"
#include "DTrackReceiver.h"


constexpr double kPI = std::numbers::pi_v<double>;
struct PluginState;
static void logMsg(PluginState* st, const char* fmt, ...);

// ================= Configuration blocks =================
struct ResampleCfg {
	bool   enabled = true;   // Resampling insgesamt
	bool   adaptive = true;   // adaptives Targeting
	double lookback_s = 0.012;  // 12 ms
	double maxPredict_s = 0.004;  // 4 ms
	double emaAlpha = 0.10;   // EMA auf Gap
	double safetyCap_s = 0.015;  // 15 ms Obergrenze for Safety
};

struct ClampCfg {
	bool   enabled = true;
	double maxSpeed = 3.0;    // m/s
	double maxOmega = 15.0;   // rad/s (~860 °/s)
};

struct DeadbandCfg {
	bool   enabled = true;
	double vThresh = 0.0002; // m/s  (0.2 mm/s)
	double wThresh = 0.0015; // rad/s (~0.086°/s)
};

struct OneEuroCfg {
	bool   enabled = true;
	// Position
	double posMinCut = 1.8;  // Hz
	double posBeta = 0.01; // 
	double posDCut = 1.0;  // Hz
	// Rotation
	double rotMinCut = 3.0;  // Hz
	double rotBeta = 0.02; // 
	double rotDCut = 1.0;  // Hz
};

struct StillnessCfg {
	bool     enabled = false;
	double   vThresh = 0.0002;      // m/s
	double   wThresh = 0.0015;      // rad/s
	uint64_t dwell_ns = 200'000'000; // 200 ms
};

struct OutputCfg {
	bool publishVelocities = true; // v/w publizieren
	bool stampToReq = false;
};

// --- helpers: slerp/lerp and angular velocity (VarjoBridge.cpp, top) ---
static std::array<double, 4> slerpQ(const std::array<double, 4>& a, const std::array<double, 4>& b, double t) {
	double aw = a[0], ax = a[1], ay = a[2], az = a[3];
	double bw = b[0], bx = b[1], by = b[2], bz = b[3];
	double cosom = aw * bw + ax * bx + ay * by + az * bz;
	std::array<double, 4> bb = (cosom < 0) ? std::array<double, 4>{-bw, -bx, -by, -bz} : b;
	if (cosom < 0) cosom = -cosom;
	double scale0, scale1;
	if ((1.0 - cosom) > 1e-6) {
		double omega = std::acos(cosom);
		double sinom = std::sin(omega);
		scale0 = std::sin((1.0 - t) * omega) / sinom;
		scale1 = std::sin(t * omega) / sinom;
	}
	else { scale0 = 1.0 - t; scale1 = t; }
	return { scale0 * aw + scale1 * bb[0], scale0 * ax + scale1 * bb[1],
			 scale0 * ay + scale1 * bb[2], scale0 * az + scale1 * bb[3] };
}

static inline std::array<double, 3> lerpP(const std::array<double, 3>& a, const std::array<double, 3>& b, double t) {
	return { a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t };
}

// returns angular velocity (rad/s) approximated between q0@t0 and q1@t1
static std::array<double, 3> angVelBetween(const std::array<double, 4>& q0, const std::array<double, 4>& q1, double dt) {
	if (dt <= 1e-6) return { 0,0,0 };
	// delta = q0^{-1} * q1
	double w0 = q0[0], x0 = q0[1], y0 = q0[2], z0 = q0[3];
	double w1 = q1[0], x1 = q1[1], y1 = q1[2], z1 = q1[3];
	// q0^{-1}
	double iw = w0, ix = -x0, iy = -y0, iz = -z0;
	// multiply (iw,ix,iy,iz) * q1
	double dw = iw * w1 - ix * x1 - iy * y1 - iz * z1;
	double dx = iw * x1 + ix * w1 + iy * z1 - iz * y1;
	double dy = iw * y1 - ix * z1 + iy * w1 + iz * x1;
	double dz = iw * z1 + ix * y1 - iy * x1 + iz * w1;
	// axis-angle from delta
	double angle = 2.0 * std::acos((std::max)(-1.0, (std::min)(1.0, dw)));
	double s = std::sqrt((std::max)(1e-12, 1.0 - dw * dw));
	double ax = (s > 0) ? dx / s : 0, ay = (s > 0) ? dy / s : 0, az = (s > 0) ? dz / s : 0;
	// shortest arc convention
	if (angle > kPI) angle -= 2.0 * kPI;
	return { ax * (angle / dt), ay * (angle / dt), az * (angle / dt) };
}

// --- quaternion helpers for delta filtering (exp/log) ---
static inline std::array<double, 4> qConj(const std::array<double, 4>& q) {
	return { q[0], -q[1], -q[2], -q[3] };
}
static inline std::array<double, 4> qMul(const std::array<double, 4>& a, const std::array<double, 4>& b) {
	return {
		a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
		a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
		a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
		a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]
	};
}
static inline std::array<double, 3> qLog(const std::array<double, 4>& q) {
	const double w = q[0], x = q[1], y = q[2], z = q[3];
	const double vnorm = std::sqrt(x * x + y * y + z * z);
	if (vnorm < 1e-12) return { 0,0,0 };
	const double theta = std::atan2(vnorm, w);
	const double s = theta / vnorm;
	return { x * s, y * s, z * s };
}
static inline std::array<double, 4> qExp(const std::array<double, 3>& v) {
	const double a = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
	if (a < 1e-12) return { 1,0,0,0 };
	const double sa = std::sin(a) / a;
	return { std::cos(a), v[0] * sa, v[1] * sa, v[2] * sa };
}

// --- 3D vector helpers (magnitude + clamp) ---
static inline double vecLen3(const std::array<double, 3>& v) {
	return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}
static inline std::array<double, 3> clampMagnitude(const std::array<double, 3>& v, double maxLen) {
	if (maxLen <= 0.0) return v;
	const double len = vecLen3(v);
	if (len <= maxLen || len <= 1e-12) return v;
	const double s = maxLen / len;
	return { v[0] * s, v[1] * s, v[2] * s };
}

// --- 1€ Filter (One-Euro) for 1D ---
struct OneEuro1D {
	double xhat = 0.0;   // gefilterter Wert
	double dxhat = 0.0;  // gefilterte Ableitung
	bool   has = false;

	// Parameter
	double minCut = 1.8;   // Hz (Position)
	double beta = 0.01;  // Anpassung mit |dx|
	double dCut = 1.0;   // Hz (Ableitung)

	static inline double alpha(double cutoff, double Te) {
		if (Te <= 1e-6) Te = 1e-6;
		const double r = 2.0 * kPI * cutoff * Te;
		return r / (r + 1.0);
	}
	void setParams(double minCutoff, double beta_, double dCutoff) {
		minCut = minCutoff; beta = beta_; dCut = dCutoff;
	}
	double filter(double x, double Te) {
		if (Te <= 1e-6) Te = 1e-6;
		if (!has) { xhat = x; dxhat = 0.0; has = true; return xhat; }
		const double dx = (x - xhat) / Te;
		const double a_d = alpha(dCut, Te);
		dxhat = a_d * dx + (1.0 - a_d) * dxhat;
		const double cutoff = minCut + beta * std::fabs(dxhat);
		const double a_x = alpha(cutoff, Te);
		xhat = a_x * x + (1.0 - a_x) * xhat;
		return xhat;
	}
};

struct PluginState {

	bool stillLocked = false;
	uint64_t stillSince = 0;

	const varjo_PluginUtilityAPI* util = nullptr;
	varjo_PluginUtilitySession    utilSession = nullptr;

	Pose lastOut{ };
	bool hasLastOut = false;
	PoseRing          ring{ 4096 };
	DTrackReceiver    recv{ ring };

	std::atomic<int64_t> frameNo{ 0 };

	// --- settings blocks ---
	ResampleCfg  res;
	ClampCfg     clamp;
	DeadbandCfg  deadb;
	OneEuroCfg   euro;
	StillnessCfg still;
	OutputCfg    outCfg;

	// --- 1€ Filter state (falls noch nicht vorhanden) ---
	OneEuro1D euroPos[3];
	OneEuro1D euroRot[3];
	Pose      filtered{};
	bool      haveFiltered = false;
	double    rotWmagHat = 0.0;
	bool      rotWmagInit = false;

	// --- Resample helpers/state (falls noch nicht vorhanden) ---
	double   emaGapNs = 0.0;
	bool     emaInit = false;

	// --- Snapshot scratch (Allokationen vermeiden) ---
	std::vector<Pose> scratch;

	bool fillAndReturn(varjo_DevicePose& outPose, const Pose& out) {
		outPose.timeStamp = out.receiveTimestamp_ns;               // resamplte Zielzeit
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

	bool sampleAt(varjo_Nanoseconds reqTimeNs, varjo_DevicePose& outPose)
	{
		// 1) Snapshot current history
		if (ring.snapshot_into(scratch) == 0) return false;
		auto& snap = scratch;

		//resampling switch
		const Pose& newest = snap[0];

		if (!res.enabled) {
			// Direct/Zero-lag path with velocities + optional micro-prediction
			Pose out = newest;

			// Pick a previous sample for finite-diff velocities (prefer ring[1], else lastOut)
			const Pose* prev = nullptr;
			if (scratch.size() > 1)       prev = &scratch[1];
			else if (hasLastOut)          prev = &lastOut;

			std::array<double, 3> v = { 0,0,0 };
			std::array<double, 3> w = { 0,0,0 };

			if (prev) {
				const double dt = (std::max)(1e-6, (double)(newest.receiveTimestamp_ns - prev->receiveTimestamp_ns) / 1e9);
				// linear velocity (m/s)
				v = { (newest.p[0] - prev->p[0]) / dt,
					  (newest.p[1] - prev->p[1]) / dt,
					  (newest.p[2] - prev->p[2]) / dt };
				// angular velocity (rad/s) from delta quaternion
				w = angVelBetween(prev->q, newest.q, dt);

				// clamp to configured caps if enabled
				if (clamp.enabled) {
					v = clampMagnitude(v, clamp.maxSpeed);
					w = clampMagnitude(w, clamp.maxOmega);
				}

				out.hasVel = true;   out.v = v;
				out.hasAngVel = true; out.w = w;
			}
			else {
				out.hasVel = false; out.hasAngVel = false;
			}

			// Optional: micro-prediction toward display time using existing res.maxPredict_s
			const double dtPred = (std::max)(0.0, res.maxPredict_s);   // set via "resample.maxPredict_ms"
			if (dtPred > 0.0 && prev) {
				// p_pred = p + v * dt
				out.p = { newest.p[0] + v[0] * dtPred,
						  newest.p[1] + v[1] * dtPred,
						  newest.p[2] + v[2] * dtPred };
				// q_pred = q * exp(0.5 * ω * dt)   (qExp expects half-angle vector magnitude)
				const std::array<double, 3> halfStep = { 0.5 * w[0] * dtPred, 0.5 * w[1] * dtPred, 0.5 * w[2] * dtPred };
				out.q = q_normalize(qMul(newest.q, qExp(halfStep)));
				const varjo_Nanoseconds predNs = (varjo_Nanoseconds)std::llround(dtPred * 1e9);
				out.receiveTimestamp_ns = outCfg.stampToReq ? (reqTimeNs + predNs) : (newest.receiveTimestamp_ns + predNs);

			}
			else {
				out.p = newest.p; out.q = newest.q;
				out.receiveTimestamp_ns = outCfg.stampToReq ? reqTimeNs : newest.receiveTimestamp_ns;

			}

			// Allow user to turn velocity publishing off
			if (!outCfg.publishVelocities) { out.hasVel = false; out.hasAngVel = false; }

			// Keep lastOut for next diff
			lastOut = out; hasLastOut = true;

			return fillAndReturn(outPose, out);
		}

		// 2) Choose a render-aligned target time: slightly in the past to ensure interpolation
		const uint64_t lookbackNs = (uint64_t)(res.lookback_s * 1e9);
		const uint64_t maxPredictNs = (uint64_t)(res.maxPredict_s * 1e9);
		const uint64_t targetNs = (reqTimeNs > lookbackNs) ? (reqTimeNs - lookbackNs) : reqTimeNs;

		const Pose& oldest = snap.back();

		uint64_t target = targetNs;
		if (res.adaptive && snap.size() >= 2) {
			const uint64_t gapNs = newest.receiveTimestamp_ns - snap[1].receiveTimestamp_ns;

			const double alpha = std::clamp(res.emaAlpha, 0.0, 1.0);
			if (!emaInit) { emaGapNs = (double)gapNs; emaInit = true; }
			else { emaGapNs = alpha * (double)gapNs + (1.0 - alpha) * emaGapNs; }

			const uint64_t safetyCapNs = (uint64_t)(res.safetyCap_s * 1e9);
			const uint64_t safetyNs = std::min<uint64_t>((uint64_t)(emaGapNs * 0.5) + 2'000'000ull, safetyCapNs);

			const uint64_t newestSafePast = (newest.receiveTimestamp_ns > safetyNs) ? (newest.receiveTimestamp_ns - safetyNs) : newest.receiveTimestamp_ns;
			if (target > newestSafePast) target = newestSafePast;
		}

		Pose out = newest; // fallback init
		bool interpolated = false, predicted = false;

		// 3) Cases: future (micro-predict), past beyond oldest (clamp), or normal interpolation
		if (target > newest.receiveTimestamp_ns) {

			if (maxPredictNs == 0) {
				out = newest;
				out.receiveTimestamp_ns = newest.receiveTimestamp_ns;
				out.hasVel = false; out.hasAngVel = false;
			}
			else {
				// micro prediction using the two newest samples
				const Pose& a = newest;
				const Pose& b = (snap.size() > 1) ? snap[1] : newest;
				const double dt = (std::max)(1e-6, (double)(a.receiveTimestamp_ns - b.receiveTimestamp_ns) / 1e9);
				const double extra = (std::min)((double)maxPredictNs / 1e9, (double)(target - a.receiveTimestamp_ns) / 1e9);

				out = a;
				out.p = { a.p[0] + (a.p[0] - b.p[0]) / dt * extra,
						  a.p[1] + (a.p[1] - b.p[1]) / dt * extra,
						  a.p[2] + (a.p[2] - b.p[2]) / dt * extra };
				// small-angle rotational extrapolation
				auto wxyz = angVelBetween(b.q, a.q, dt); // rad/s
				out.w = wxyz; out.hasAngVel = true;
				out.hasVel = true;
				out.v = { (a.p[0] - b.p[0]) / dt, (a.p[1] - b.p[1]) / dt, (a.p[2] - b.p[2]) / dt };
				out.receiveTimestamp_ns = target;
				predicted = true;
			}
		}
		else if (target <= oldest.receiveTimestamp_ns) {
			if (hasLastOut) {
				out = lastOut;                 // halte letzte Pose (weicher als wegspringen)
				out.receiveTimestamp_ns = lastOut.receiveTimestamp_ns + (target > lastOut.receiveTimestamp_ns ? (target - lastOut.receiveTimestamp_ns) : 0);
				out.hasVel = false; out.hasAngVel = false; // bei Hold: keine Velocity melden
			}
			else {
				out = newest;                  // Fallback: nimm aktuellstes
				out.receiveTimestamp_ns = newest.receiveTimestamp_ns;
			}
		}
		else {
			// find [s0, s1] such that s0.t <= target <= s1.t
			Pose s0 = newest, s1 = newest;
			bool found = false;
			for (size_t i = 0; i + 1 < snap.size(); ++i) {
				const Pose& newer = snap[i];
				const Pose& older = snap[i + 1];
				if (older.receiveTimestamp_ns <= target && newer.receiveTimestamp_ns >= target) {
					s0 = older; s1 = newer; found = true; break;
				}
			}
			if (!found) { // safety clamp
				out = oldest;
				out.receiveTimestamp_ns = target;
			}
			else {
				const double dt = (std::max)(1e-6, (double)(s1.receiveTimestamp_ns - s0.receiveTimestamp_ns) / 1e9);
				const double vx = (s1.p[0] - s0.p[0]) / dt, vy = (s1.p[1] - s0.p[1]) / dt, vz = (s1.p[2] - s0.p[2]) / dt;
				const double speed = std::sqrt(vx * vx + vy * vy + vz * vz);
				auto omg = angVelBetween(s0.q, s1.q, dt);
				const double omega = std::sqrt(omg[0] * omg[0] + omg[1] * omg[1] + omg[2] * omg[2]); // rad/s

				// Grenzen großzügig: Kopf ~ < 3 m/s, < ~15 rad/s (~860°/s)
				if (clamp.enabled && (speed > clamp.maxSpeed || omega > clamp.maxOmega)) {
					// Ausreißer: halte lieber letzte Ausgabe oder nimm s0 (glatt)
					if (hasLastOut) {
						out = lastOut; out.receiveTimestamp_ns = target; out.hasVel = false; out.hasAngVel = false;
						// optional: loggen
						// logMsg(this, "[Gate] outlier rejected: v=%.2f m/s, w=%.1f rad/s", speed, omega);
					}
					else {
						// Fallback: s0 auf target verschieben
						out = s0; out.receiveTimestamp_ns = target; out.hasVel = false; out.hasAngVel = false;
					}
					return fillAndReturn(outPose, out);
				}

				const double span = (std::max)(1e-6, (double)(s1.receiveTimestamp_ns - s0.receiveTimestamp_ns) / 1e9);
				const double u = (double)(target - s0.receiveTimestamp_ns) / 1e9 / span;
				out.p = lerpP(s0.p, s1.p, u);
				out.q = slerpQ(s0.q, s1.q, u);
				out.q = q_normalize(out.q);
				out.receiveTimestamp_ns = target;
				// velocities from bracketing samples (centered estimate)
				out.hasVel = true;
				out.v = { (s1.p[0] - s0.p[0]) / span, (s1.p[1] - s0.p[1]) / span, (s1.p[2] - s0.p[2]) / span };
				out.hasAngVel = true;
				out.w = angVelBetween(s0.q, s1.q, span);
				interpolated = true;
			}
		}

		// 4) Optional gentle deadband to suppress stillness glitter
		auto dead = [](double x, double eps) { return (std::fabs(x) < eps) ? 0.0 : x; };
		if (deadb.enabled && out.hasVel) {
			out.v = { dead(out.v[0], deadb.vThresh), dead(out.v[1], deadb.vThresh), dead(out.v[2], deadb.vThresh) }; // ~0.2 mm/s
		}

		if (euro.enabled) {
			if (!haveFiltered) {
				// Initialisieren beim ersten Mal
				filtered = out;
				haveFiltered = true;
				for (int i = 0; i < 3; ++i) {
					euroPos[i].xhat = out.p[i];
					euroPos[i].dxhat = 0.0;
					euroPos[i].has = true;
				}
				rotWmagHat = 0.0;
				rotWmagInit = true;
			}
			else {
				// --- stable time step for 1€ (clamp) ---
				double Te = (double)(out.receiveTimestamp_ns - filtered.receiveTimestamp_ns) / 1e9;
				const double TeMin = 1.0 / 240.0;  // ~4.17 ms
				const double TeMax = 1.0 / 30.0;   // ~33.3 ms
				Te = std::clamp(Te, TeMin, TeMax);

				// --- Position 1€ (per axis) ---
				Pose f = out;
				for (int i = 0; i < 3; ++i) {
					f.p[i] = euroPos[i].filter(out.p[i], Te);
				}

				// --- Rotation 1€: filter the delta in log-space ---
				const double a_d = OneEuro1D::alpha(euro.rotDCut, Te);

				// incremental rotation from previous filtered to current out
				auto qd = qMul(qConj(filtered.q), out.q);
				// shortest path
				if (qd[0] < 0) { qd[0] = -qd[0]; qd[1] = -qd[1]; qd[2] = -qd[2]; qd[3] = -qd[3]; }

				// map delta to tangent space
				auto r = qLog(qd);

				// update smoothed angular rate magnitude (for adaptive cutoff)
				double wmag = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]) / Te;
				if (!rotWmagInit) { rotWmagHat = wmag; rotWmagInit = true; }
				else { rotWmagHat = a_d * wmag + (1.0 - a_d) * rotWmagHat; }

				// apply 1€ to the delta components
				for (int i = 0; i < 3; ++i)
					r[i] = euroRot[i].filter(r[i], Te);

				// back to quaternion and compose with previous filtered orientation
				auto qd_f = qExp(r);
				f.q = q_normalize(qMul(filtered.q, qd_f));

				// --- Consistent velocities from filtered poses ---
				if (Te > 1e-6) {
					f.hasVel = true;
					f.v = { (f.p[0] - filtered.p[0]) / Te, (f.p[1] - filtered.p[1]) / Te, (f.p[2] - filtered.p[2]) / Te };
					f.hasAngVel = true;
					f.w = angVelBetween(filtered.q, f.q, Te);
				}
				else {
					f.hasVel = false; f.hasAngVel = false;
				}

				f.receiveTimestamp_ns = out.receiveTimestamp_ns;     // keep resampled timestamp
				filtered = f;            // update filter state
				out = f;            // publish filtered
			}
		}

		if (still.enabled) {
			double vmag = 0.0, wmag = 0.0;

			if (out.hasVel) {
				vmag = std::sqrt(out.v[0] * out.v[0] + out.v[1] * out.v[1] + out.v[2] * out.v[2]);
			}
			else if (hasLastOut) {
				const double Te = (std::max)(1e-6, (double)(out.receiveTimestamp_ns - lastOut.receiveTimestamp_ns) / 1e9);
				vmag = std::sqrt(
					std::pow((out.p[0] - lastOut.p[0]) / Te, 2) +
					std::pow((out.p[1] - lastOut.p[1]) / Te, 2) +
					std::pow((out.p[2] - lastOut.p[2]) / Te, 2));
			}

			if (out.hasAngVel) {
				wmag = std::sqrt(out.w[0] * out.w[0] + out.w[1] * out.w[1] + out.w[2] * out.w[2]);
			}
			else if (hasLastOut) {
				const double Te = (std::max)(1e-6, (double)(out.receiveTimestamp_ns - lastOut.receiveTimestamp_ns) / 1e9);
				auto wtmp = angVelBetween(lastOut.q, out.q, Te);
				wmag = std::sqrt(wtmp[0] * wtmp[0] + wtmp[1] * wtmp[1] + wtmp[2] * wtmp[2]);
			}

			const bool nearStill = (vmag < still.vThresh) && (wmag < still.wThresh);
			if (nearStill) {
				if (!stillLocked) {
					if (stillSince == 0) stillSince = out.receiveTimestamp_ns;
					if (out.receiveTimestamp_ns - stillSince >= still.dwell_ns) {
						stillLocked = true;
					}
				}
				else {
					// Pose halten (kein Lag bei Start/Stop, da sofort freigegeben)
					if (hasLastOut) { out.p = lastOut.p; out.q = lastOut.q; }
					out.hasVel = false; out.hasAngVel = false;
				}
			}
			else {
				stillLocked = false;
				stillSince = 0;
			}
		}

		if (!outCfg.publishVelocities) {
			out.hasVel = false;
			out.hasAngVel = false;
		}

		// 5) Fill Varjo pose
		fillAndReturn(outPose, out);
		
		lastOut = out;
		hasLastOut = true;
		return true;
	}
};

static PluginState* asState(varjo_PluginContext ctx) { return reinterpret_cast<PluginState*>(ctx); }
static varjo_PluginContext asCtx(PluginState* s) { return reinterpret_cast<varjo_PluginContext>(s); }

static void logMsg(PluginState* st, const char* fmt, ...)
{
	if (!st || !st->util) return;
	char buf[512];
	va_list ap; va_start(ap, fmt);
	_vsnprintf_s(buf, sizeof(buf), _TRUNCATE, fmt, ap);
	va_end(ap);
	//st->util->WriteLogMessage(st->utilSession, buf);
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

extern "C" VARJO_API varjo_PluginStatus varjo_PluginInit(
	const varjo_PluginUtilityAPI* util, varjo_PluginUtilitySession sess, varjo_PluginContext* ctx)
{
	auto* st = new PluginState();
	st->util = util; st->utilSession = sess;
	*ctx = asCtx(st);

	st->scratch.reserve(4096);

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
	delete st; *ctx = nullptr;
	return varjo_PluginStatus_OK;
}

// Hilfsfunktion: lowercase
static inline std::string toLower(std::string s) { for (auto& c : s) c = char(::tolower((unsigned char)c)); return s; }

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

	// ---- Hilfsfunktionen zum robusten Lesen/Parsen aus der Utility-API ----

	auto readString = [&](const char* key, std::string& out)->bool {
		if (!st->util) return false;
		// Typisch: fester Puffer; Utility API füllt C-String
		char buf[512] = {};
		bool ok = st->util->GetConfigurationString(st->utilSession, key, buf, sizeof(buf));
		if (ok && buf[0] != '\0') { out = buf; return true; }
		return false;
		};
	auto readInt = [&](const char* key, int& out)->bool {
		std::string s;
		if (!readString(key, s)) return false;
		try { out = std::stoi(s); return true; }
		catch (...) { return false; }
		};
	auto readDouble = [&](const char* key, double& out)->bool {
		std::string s;
		if (!readString(key, s)) return false;
		try { out = std::stod(s); return true; }
		catch (...) { return false; }
		};

	auto readBool = [&](const char* key, bool& dst)->bool {
		std::string v;
		if (!readString(key, v)) return false;
		v = toLower(v);
		if (v == "1" || v == "true" || v == "yes" || v == "on") { dst = true;  return true; }
		if (v == "0" || v == "false" || v == "no" || v == "off") { dst = false; return true; }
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

	// ---- Defaults (falls Feld im Manifest fehlt oder Parsing fehlschlägt) ----
	DTrackReceiver::Settings net{};
	net.ip = "192.168.0.1";
	net.port = 5000;
	net.bodyId = 2;

	// ---- Konfiguration aus Varjo Base lesen (so benennst du die Keys im Manifest) ----
	std::string s;

	if (readString("serverAddress", s))
		net.ip = s;
	readInt("port", net.port);
	readInt("bodyId", net.bodyId);
	//transform bodyId from 1-based to 0-based
	const int userBodyId = net.bodyId;
	net.bodyId = (std::max)(0, userBodyId - 1);

	// ============ Resample ============
	readBool("enableResample", st->res.enabled);
	readBool("resample.adaptive", st->res.adaptive);
	if (readDoubleMs("resample.lookback_ms", st->res.lookback_s))   st->res.lookback_s = std::clamp(st->res.lookback_s, 0.0, 0.050);
	if (readDoubleMs("resample.maxPredict_ms", st->res.maxPredict_s)) st->res.maxPredict_s = std::clamp(st->res.maxPredict_s, 0.0, 0.010);
	if (readDouble("resample.emaAlpha", st->res.emaAlpha))          st->res.emaAlpha = std::clamp(st->res.emaAlpha, 0.0, 1.0);
	{
		double cap_ms;
		if (readDoubleMs("resample.safetyCap_ms", cap_ms)) st->res.safetyCap_s = std::clamp(cap_ms, 0.0, 50.0 / 1000.0);
	}

	// ============ Prediction (ein/aus) ============
	bool enablePredict = true;
	readBool("enablePredict", enablePredict);
	if (!enablePredict) st->res.maxPredict_s = 0.0;

	// ============ Clamping / Outlier-Gating ============
	readBool("enableClamp", st->clamp.enabled);
	readDouble("clamp.maxSpeed_mps", st->clamp.maxSpeed);
	{
		double om_dps;
		if (readDouble("clamp.maxOmega_dps", om_dps)) st->clamp.maxOmega = om_dps * (kPI / 180.0);
	}

	// ============ Deadband ============
	readBool("enableDeadband", st->deadb.enabled);
	{
		double v_mmps; if (readDouble("deadband.vThresh_mmps", v_mmps)) st->deadb.vThresh = v_mmps / 1000.0;
		double w_dps;  if (readDouble("deadband.wThresh_degps", w_dps)) st->deadb.wThresh = w_dps * (kPI / 180.0);
	}

	// ============ 1-Euro ============
	readBool("enableOneEuro", st->euro.enabled);
	if (readDouble("oneEuro.posMinCut_hz", st->euro.posMinCut)) {}
	if (readDouble("oneEuro.posBeta", st->euro.posBeta)) {}
	if (readDouble("oneEuro.posDCut_hz", st->euro.posDCut)) {}
	if (readDouble("oneEuro.rotMinCut_hz", st->euro.rotMinCut)) {}
	if (readDouble("oneEuro.rotBeta", st->euro.rotBeta)) {}
	if (readDouble("oneEuro.rotDCut_hz", st->euro.rotDCut)) {}

	for (int i = 0; i < 3; ++i) st->euroPos[i].setParams(st->euro.posMinCut, st->euro.posBeta, st->euro.posDCut);
	for (int i = 0; i < 3; ++i) st->euroRot[i].setParams(st->euro.rotMinCut, st->euro.rotBeta, st->euro.rotDCut);

	// ============ Stillness-Lock ============
	readBool("enableStillnessLock", st->still.enabled);
	{
		double dwell_ms;
		if (readDoubleMs("still.dwell_ms", dwell_ms)) st->still.dwell_ns = (uint64_t)std::llround(dwell_ms * 1e6);
		double v_mmps; if (readDouble("still.vThresh_mmps", v_mmps)) st->still.vThresh = v_mmps / 1000.0;
		double w_dps;  if (readDouble("still.wThresh_degps", w_dps)) st->still.wThresh = w_dps * (kPI / 180.0);
	}

	// ============ Output ============
	readBool("output.publishVelocities", st->outCfg.publishVelocities);
	readBool("output.stampToReq", st->outCfg.stampToReq);

	// Log kurz zusammenfassen
	char msg[256];
	std::snprintf(msg, sizeof(msg),
		"[Cfg] res=%d lb=%.1fms pred=%.1fms adapt=%d ema=%.2f cap=%.1fms | clamp=%d v<=%.2f m/s w<=%.1f rad/s | 1euro=%d | dead=%d | still=%d | vel=%d stamp=%d",
		(int)st->res.enabled, st->res.lookback_s * 1000.0, st->res.maxPredict_s * 1000.0, (int)st->res.adaptive, st->res.emaAlpha, st->res.safetyCap_s * 1000.0,
		(int)st->clamp.enabled, st->clamp.maxSpeed, st->clamp.maxOmega,
		(int)st->euro.enabled, (int)st->deadb.enabled, (int)st->still.enabled, (int)st->outCfg.publishVelocities, (int)st->outCfg.stampToReq);
	st->util->WriteLogMessage(st->utilSession, msg);

	// ---- Receiver konfigurieren & starten ----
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
	return varjo_PluginStatus_OK;
}


extern "C" VARJO_API varjo_PluginStatus varjo_GetHMDPose(
	varjo_PluginContext context, varjo_Nanoseconds reqTimeNs, varjo_DevicePose* pose)
{
	auto* st = asState(context);
	if (!pose || !st) return (varjo_PluginStatus)-1;

	if (!st->sampleAt(reqTimeNs, *pose)) {
		std::memset(pose, 0, sizeof(*pose));
		pose->timeStamp = reqTimeNs;
		pose->poseFlags = varjo_PoseFlags_TrackingLost;
		return varjo_PluginStatus_OK;
	}

	return varjo_PluginStatus_OK;
}