#include "DTrackParser.h"
#include "PoseType.h"
#include <sstream>
#include <vector>
#include <cctype>


static std::array<double, 4> quatFromR(double r11, double r12, double r13,
    double r21, double r22, double r23,
    double r31, double r32, double r33)
{
    double w, x, y, z; 
    const double tr = r11 + r22 + r33;
    if (tr > 0) {
        double S = std::sqrt(tr + 1.0) * 2.0;
        w = 0.25 * S; 
        x = (r32 - r23) / S; 
        y = (r13 - r31) / S; 
        z = (r21 - r12) / S;
    }
    else if (r11 > r22 && r11 > r33) {
        double S = std::sqrt(1.0 + r11 - r22 - r33) * 2.0;
        w = (r32 - r23) / S; 
        x = 0.25 * S; 
        y = (r12 + r21) / S; 
        z = (r13 + r31) / S;
    }
    else if (r22 > r33) {
        double S = std::sqrt(1.0 + r22 - r11 - r33) * 2.0;
        w = (r13 - r31) / S; 
        x = (r12 + r21) / S; 
        y = 0.25 * S; 
        z = (r23 + r32) / S;
    }
    else {
        double S = std::sqrt(1.0 + r33 - r11 - r22) * 2.0;
        w = (r21 - r12) / S; 
        x = (r13 + r31) / S; 
        y = (r23 + r32) / S; 
        z = 0.25 * S;
    }
    return q_normalize({ w,x,y,z });
}
static std::array<double, 4> quatFromEulerDegXYZ(double ex_deg, double ey_deg, double ez_deg)
{
    auto rad = [](double d) { return d * 3.14159265358979323846 / 180.0; };
    const double ex = rad(ex_deg), ey = rad(ey_deg), ez = rad(ez_deg);
    const double cx = cos(ex * 0.5), sx = sin(ex * 0.5);
    const double cy = cos(ey * 0.5), sy = sin(ey * 0.5);
    const double cz = cos(ez * 0.5), sz = sin(ez * 0.5);
    double w = cx * cy * cz - sx * sy * sz;
    double x = sx * cy * cz + cx * sy * sz;
    double y = cx * sy * cz - sx * cy * sz;
    double z = cx * cy * sz + sx * sy * cz;
    return q_normalize({ w,x,y,z });
}

static std::string_view trim(std::string_view s) {
    while (!s.empty() && (s.front() == ' ' || s.front() == '\t')) s.remove_prefix(1);
    while (!s.empty() && (s.back() == '\r' || s.back() == ' ' || s.back() == '\t')) s.remove_suffix(1);
    return s;
}

bool DTrackParser::parse(std::string_view packet, int wantedId0, Pose& out, DTrackMeta* metaOut, std::string* dbg) const
{
    if (dbg) *dbg = {};
    DTrackMeta meta{};

    std::string sixdLine;
    int count6d = -1;

    // get metadata + pose
    size_t pos = 0;
    while (pos < packet.size()) {
        size_t next = packet.find('\n', pos);
        std::string_view line = (next == std::string_view::npos) ? packet.substr(pos)
            : packet.substr(pos, next - pos);
        pos = (next == std::string_view::npos) ? packet.size() : next + 1;

        line = trim(line);
        if (line.size() < 2) continue;

        // fr
        if (line.rfind("fr", 0) == 0) {
            std::istringstream is(std::string(line.substr(2)));
            uint64_t frTmp = 0;
            if (is >> frTmp) { 
                meta.fr = frTmp; 
            }
            continue;
        }
        // ts2
        if (line.rfind("ts2", 0) == 0) {
            std::istringstream is(std::string(line.substr(3)));
            uint64_t sec = 0; 
            uint32_t usec = 0, 
                latency = 0;
            if (is >> sec >> usec >> latency) {
                meta.ts2_s = sec; 
                meta.ts2_us = usec; 
                meta.ts2_latency_us = latency;
            }
            continue;
        }
        // check if pose present
        if (line.rfind("6d", 0) == 0) {

            sixdLine = std::string(line);

            std::istringstream is(std::string(line.substr(2)));
            if (!(is >> count6d)) count6d = -1;
        }
    }

    if (metaOut) *metaOut = meta;

    if (count6d <= 0 || sixdLine.empty()) { 
        if (dbg) *dbg = "(no usable 6d header)"; 
        return false; 
    }

    // extract pose data
    std::vector<std::string> blocks;
    for (size_t p = 0; p < sixdLine.size();) {
        size_t lb = sixdLine.find('[', p);
        if (lb == std::string::npos) break;
        size_t rb = sixdLine.find(']', lb + 1);
        if (rb == std::string::npos) break;
        blocks.emplace_back(sixdLine.substr(lb + 1, rb - lb - 1));
        p = rb + 1;
    }
    if (blocks.size() < 3) { 
        if (dbg) *dbg = "(6d bracketed but <3 blocks)"; 
        return false; 
    }

    // get id, quality from 6d line
    {
        std::istringstream b0(blocks[0]);
        int id; 
        double q;
        if (!(b0 >> id >> q)) { 
            if (dbg) *dbg = "(bad block0)"; 
            return false; 
        }
        if (wantedId0 >= 0 && id != wantedId0) {
            if (dbg) *dbg = "seen id=" + std::to_string(id) + " not wanted";
            return false;
        }
        out.confidence = q;
        out.dtrackFr = meta.fr;
        out.dtrackTimestamp_us = meta.ts2_epoch_us();
        out.dtrackLatency_us = meta.ts2_latency_us;
    }
    // get pos and euler rot
    double ex_deg = 0, ey_deg = 0, ez_deg = 0;
    {
        std::istringstream b1(blocks[1]);
        double px_mm, py_mm, pz_mm;
        if (!(b1 >> px_mm >> py_mm >> pz_mm >> ex_deg >> ey_deg >> ez_deg)) {
            if (dbg) *dbg = "(bad block1)"; 
            return false;
        }
        out.p = { px_mm * 1e-3, py_mm * 1e-3, pz_mm * 1e-3 };
    }
    // compute rotation, prefer rotation matrix, alternatively take euler
    {
        std::istringstream b2(blocks[2]);
        double r11, r12, r13, r21, r22, r23, r31, r32, r33;
        if (b2 >> r11 >> r12 >> r13 >> r21 >> r22 >> r23 >> r31 >> r32 >> r33) {
            std::swap(r12, r21); 
            std::swap(r13, r31); 
            std::swap(r23, r32);
            out.q = quatFromR(r11, r12, r13, r21, r22, r23, r31, r32, r33);
            if (dbg) *dbg = "parsed 6d (matrix path)";
            return true;
        }
        else {
            out.q = quatFromEulerDegXYZ(ex_deg, ey_deg, ez_deg);
            if (dbg) *dbg = "parsed 6d (euler fallback)";
            return true;
        }
    }
}