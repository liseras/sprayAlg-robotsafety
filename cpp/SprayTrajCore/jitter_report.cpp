// jitter_report.cpp —— 对最终轨迹 CSV 运行 WB-001 抖动评估并输出逐拐角计算报告
//
// 用法：
//   spray_jitter_report.exe <traj.csv> <out_prefix> <T_ms> <d_mm> <gain> <falloff_mm> <roundFactor> [target=80]
// 输入 CSV：spray_driver 输出（X,Y,Z,I,J,K,speed,spray[,kind]），首行表头自动跳过。
// 输出：
//   <out_prefix>_corners.csv   逐拐角：有效几何 / 预测值 / 推荐周期 / 状态 / 原因
//   <out_prefix>_summary.csv   全局汇总（最差拐角、推荐周期、代价、可行性）
#include "jitter_eval.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

static std::string reasonText(int reasons) {
    static const int kBits[] = {
        SPRAY_JITTER_REASON_STRAIGHT, SPRAY_JITTER_REASON_SHARP_CORNER,
        SPRAY_JITTER_REASON_WINDOW_TRUNCATED, SPRAY_JITTER_REASON_ATTITUDE_DOMINATED,
        SPRAY_JITTER_REASON_OUT_OF_MODEL, SPRAY_JITTER_REASON_OVERLAP_UNVERIFIED,
        SPRAY_JITTER_REASON_PERIOD_OVER_MAX, SPRAY_JITTER_REASON_MIN_SPACING,
        SPRAY_JITTER_REASON_SPACING_MISMATCH, SPRAY_JITTER_REASON_E_ZERO,
        SPRAY_JITTER_REASON_NO_FEASIBLE, SPRAY_JITTER_REASON_U_TURN_UNVERIFIED,
        SPRAY_JITTER_REASON_PROCESS_BOUNDARY};
    std::string s;
    for (int bit : kBits) {
        if (!(reasons & bit)) continue;
        if (!s.empty()) s += "|";
        s += spray_jitter_reason_text(bit);
    }
    return s.empty() ? "none" : s;
}

static double inOutTurnDeg(const std::vector<SprayTrajPoint>& pts, int a, int b) {
    if (a < 0 || b <= a || b >= (int)pts.size()) return 0.0;
    const auto sub = [](const SprayTrajPoint& p, const SprayTrajPoint& q) {
        return std::vector<double>{p.x - q.x, p.y - q.y, p.z - q.z};
    };
    const auto norm = [](const std::vector<double>& v) {
        const double l = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        return l > 1e-12 ? std::vector<double>{v[0] / l, v[1] / l, v[2] / l} : std::vector<double>{0, 0, 0};
    };
    const std::vector<double> u = norm(sub(pts[a], pts[std::max(0, a - 1)]));
    const std::vector<double> v = norm(sub(pts[std::min((int)pts.size() - 1, b + 1)], pts[b]));
    const double c = std::max(-1.0, std::min(1.0, u[0] * v[0] + u[1] * v[1] + u[2] * v[2]));
    return std::acos(c) * 180.0 / 3.14159265358979323846;
}

static bool parsePoint(const char* line, SprayTrajPoint& q) {
    double v[8] = {0};
    int n = 0;
    const char* p = line;
    while (*p && n < 8) {
        char* end = nullptr;
        const double d = std::strtod(p, &end);
        if (end == p) break;
        v[n++] = d;
        p = end;
        while (*p == ' ' || *p == '\t') ++p;
        if (*p == ',') ++p;
        else if (*p == '\0' || *p == '\r' || *p == '\n') break;
    }
    if (n < 8) return false;
    std::memset(&q, 0, sizeof(q));
    q.x = v[0]; q.y = v[1]; q.z = v[2];
    q.i = v[3]; q.j = v[4]; q.k = v[5];
    q.speed = v[6];
    q.spray = (int)std::llround(v[7]);
    return true;
}

int main(int argc, char** argv) {
    if (argc < 8) {
        std::printf("usage: %s <traj.csv> <out_prefix> <T_ms> <d_mm> <gain> <falloff_mm> <roundFactor> "
                    "[target=80] [tail_first=-1] [tail_d0=0] [tail_chords=9] [tail_min=2.5]\n", argv[0]);
        return 2;
    }
    const char* inPath = argv[1];
    const std::string prefix = argv[2];
    SprayJitterEvalParams ep;
    spray_jitter_default_eval_params(&ep);
    ep.cmdPeriodMs = std::atof(argv[3]);
    ep.pointSpacingMm = std::atof(argv[4]);
    ep.gain = std::atof(argv[5]);
    ep.falloffMm = std::atof(argv[6]);
    ep.roundFactor = std::atof(argv[7]);
    if (argc > 8) ep.p99Target = std::atof(argv[8]);
    const int tailFirst = argc > 9 ? std::atoi(argv[9]) : -1;
    const double tailD0 = argc > 10 ? std::atof(argv[10]) : 0.0;
    const int tailChords = argc > 11 ? std::atoi(argv[11]) : 9;
    const double tailMin = argc > 12 ? std::atof(argv[12]) : 2.5;

    FILE* f = std::fopen(inPath, "r");
    if (!f) { std::printf("cannot open %s\n", inPath); return 1; }
    std::vector<SprayTrajPoint> pts;
    char line[2048];
    bool first = true;
    while (std::fgets(line, sizeof(line), f)) {
        if (first) {
            first = false;
            // 表头：首个非空白字符不是数字/负号/小数点 → 跳过
            const char* p = line;
            while (*p == ' ' || *p == '\t') ++p;
            if (!((*p >= '0' && *p <= '9') || *p == '-' || *p == '+' || *p == '.')) continue;
        }
        SprayTrajPoint q;
        if (parsePoint(line, q)) pts.push_back(q);
    }
    std::fclose(f);
    if (pts.size() < 2) { std::printf("not enough points: %zu\n", pts.size()); return 1; }

    SprayJitterReport r;
    SprayJitterTailInfo ti;
    std::memset(&ti, 0, sizeof(ti));
    int rc = 0;
    if (tailFirst >= 0 && tailD0 > 0.0) {
        SprayJitterTailEval te;
        std::memset(&te, 0, sizeof(te));
        te.firstPoint = tailFirst;
        te.chordCount = tailChords;
        te.d0Mm = tailD0;
        te.minChordMm = tailMin;
        te.version = SPRAY_JITTER_ABI_VERSION;
        rc = spray_jitter_eval_tail_v1(pts.data(), (int)pts.size(), &ep, &te, &r, &ti);
    } else {
        rc = spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
    }
    if (rc != 0) { std::printf("eval failed rc=%d\n", rc); return 1; }

    {
        const std::string p = prefix + "_corners.csv";
        FILE* o = std::fopen(p.c_str(), "w");
        if (o) {
            std::fprintf(o, "corner,first_point,last_point,center_point,worst_point,overlap,status,status_text,reasons,"
                            "center_arc_mm,total_turn_deg,angle_weight,radius_nominal_mm,radius_effective_mm,"
                            "gain_effective,falloff_input_mm,falloff_effective_mm,falloff_rms_mm,"
                            "straight_spacing_mm,min_spacing_mm,actual_gain,v_mm_per_s,x1,x2,p99,rms,"
                            "required_period_ms,recommended_period_ms,recommended_p99,recommended_rms,"
                            "speed_cost_ratio,axis_turn_deg,max_axis_step_deg,reason_text,in_out_turn_deg\n");
            for (int i = 0; i < r.cornerCount; ++i) {
                const SprayJitterCorner& c = r.corners[i];
                const std::string why = reasonText(c.reasons);
                const double ioTurn = inOutTurnDeg(pts, c.firstPoint, c.lastPoint);
                std::fprintf(o, "%d,%d,%d,%d,%d,%d,%d,%s,%d,"
                                "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,"
                                "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,"
                                "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,\"%s\",%.4f\n",
                             c.index, c.firstPoint, c.lastPoint, c.centerPoint, c.worstPoint,
                             c.overlap, c.status, spray_jitter_status_text(c.status), c.reasons,
                             c.centerArcMm, c.totalTurnDeg, c.angleWeight, c.radiusNominalMm,
                             c.radiusEffectiveMm, c.gainEffective, c.falloffInputMm,
                             c.falloffEffectiveMm, c.falloffRmsMm, c.straightSpacingMm,
                             c.minSpacingMm, c.actualGain, c.vMmPerS, c.x1, c.x2, c.p99, c.rms,
                             c.requiredPeriodMs, c.recommendedPeriodMs, c.recommendedP99,
                             c.recommendedRms, c.speedCostRatio, c.axisTurnDeg, c.maxAxisStepDeg,
                             why.c_str(), ioTurn);
            }
            std::fclose(o);
        }
    }
    int uTurnUnverifiedCount = 0;
    for (int i = 0; i < r.cornerCount; ++i)
        if (r.corners[i].reasons & SPRAY_JITTER_REASON_U_TURN_UNVERIFIED) ++uTurnUnverifiedCount;
    {
        const std::string p = prefix + "_summary.csv";
        FILE* o = std::fopen(p.c_str(), "w");
        if (o) {
            std::fprintf(o, "key,value\n");
            std::fprintf(o, "abi_version,%d\n", r.version);
            std::fprintf(o, "point_count,%d\n", r.pointCount);
            std::fprintf(o, "corner_count,%d\n", r.cornerCount);
            std::fprintf(o, "overlap_count,%d\n", r.overlapCount);
            std::fprintf(o, "unverified_count,%d\n", r.unverifiedCount);
            std::fprintf(o, "u_turn_unverified_count,%d\n", uTurnUnverifiedCount);
            std::fprintf(o, "worst_corner,%d\n", r.worstCorner);
            std::fprintf(o, "worst_center_point,%d\n", r.worstCenterPoint);
            std::fprintf(o, "worst_center_arc_mm,%.4f\n", r.worstCenterArcMm);
            std::fprintf(o, "worst_p99,%.4f\n", r.worstP99);
            std::fprintf(o, "worst_rms,%.4f\n", r.worstRms);
            std::fprintf(o, "worst_x1,%.4f\n", r.worstX1);
            std::fprintf(o, "worst_x2,%.4f\n", r.worstX2);
            std::fprintf(o, "cmd_period_ms,%.4f\n", r.cmdPeriodMs);
            std::fprintf(o, "recommended_period_ms,%.4f\n", r.recommendedPeriodMs);
            std::fprintf(o, "speed_cost_ratio,%.6f\n", r.speedCostRatio);
            std::fprintf(o, "total_time_ms,%.4f\n", r.totalTimeMs);
            std::fprintf(o, "span_time_ms,%.4f\n", r.spanTimeMs);
            std::fprintf(o, "recommended_total_time_ms,%.4f\n", r.recommendedTotalTimeMs);
            std::fprintf(o, "straight_spacing_mm,%.4f\n", r.straightSpacingMm);
            std::fprintf(o, "measured_straight_spacing_mm,%.4f\n", r.measuredStraightSpacingMm);
            std::fprintf(o, "min_spacing_mm,%.4f\n", r.minSpacingMm);
            std::fprintf(o, "total_length_mm,%.4f\n", r.totalLengthMm);
            std::fprintf(o, "max_envelope_deviation,%.6f\n", r.maxEnvelopeDeviation);
            std::fprintf(o, "model_status,%d\n", r.modelStatus);
            std::fprintf(o, "model_status_text,%s\n", spray_jitter_status_text(r.modelStatus));
            std::fprintf(o, "overall_infeasible,%d\n", r.feasibility);
            std::fprintf(o, "feasibility,%d\n", r.feasibility);
            std::fprintf(o, "conflict_corner,%d\n", r.conflictCorner);
            std::fprintf(o, "conflict_arc_mm,%.4f\n", r.conflictArcMm);
            std::fprintf(o, "period_reference_ms,%.4f\n", r.recommendedPeriodMs);
            std::fprintf(o, "period_reference_note,%s\n",
                         "jitter model p99 period reference only; not final feasibility");
            std::fprintf(o, "min_spacing_violation,%d\n",
                         r.minSpacingMm < ep.minCornerSpacingMm - 1e-9 ? 1 : 0);
            std::fprintf(o, "flags,%d\n", r.flags);
            std::fprintf(o, "tail_enabled,%d\n", ti.enabled);
            std::fprintf(o, "tail_first_point,%d\n", ti.firstPoint);
            std::fprintf(o, "tail_last_point,%d\n", ti.lastPoint);
            std::fprintf(o, "tail_chord_count,%d\n", ti.chordCount);
            std::fprintf(o, "tail_d0_mm,%.4f\n", ti.d0Mm);
            std::fprintf(o, "tail_min_chord_mm,%.4f\n", ti.minChordMm);
            std::fprintf(o, "tail_last_chord_mm,%.4f\n", ti.lastChordMm);
            std::fprintf(o, "tail_max_deviation,%.6f\n", ti.maxDeviation);
            std::fprintf(o, "tail_max_deviation_arc_mm,%.4f\n", ti.maxDeviationArcMm);
            std::fprintf(o, "tail_min_spacing_violation,%d\n", ti.minSpacingViolation);
            std::fprintf(o, "tail_spacing_mismatch,%d\n", ti.spacingMismatch);
            std::fprintf(o, "tail_duplicate_endpoint,%d\n", ti.duplicateEndpoint);
            std::fprintf(o, "tail_process_boundary,%d\n", ti.processBoundary);
            std::fprintf(o, "tail_flags,%d\n", ti.flags);
            std::fclose(o);
        }
    }
    std::printf("points=%d corners=%d overlap=%d unverified=%d worst=%d p99=%.3f rms=%.3f "
                "T=%.1f->%.1f status=%s overall_infeasible=%d period_ref=%.1fms "
                "min_spacing=%.4f min_spacing_violation=%d maxEnvDev=%.4f\n",
                r.pointCount, r.cornerCount, r.overlapCount, r.unverifiedCount, r.worstCorner,
                r.worstP99, r.worstRms, r.cmdPeriodMs, r.recommendedPeriodMs,
                spray_jitter_status_text(r.modelStatus), r.feasibility, r.recommendedPeriodMs,
                r.minSpacingMm, r.minSpacingMm < ep.minCornerSpacingMm - 1e-9 ? 1 : 0,
                r.maxEnvelopeDeviation);
    if (ti.enabled)
        std::printf("tail: first=%d chords=%d d0=%.4f minChord=%.4f lastChord=%.4f "
                    "maxDev=%.6f minViol=%d mismatch=%d dupEnd=%d procBoundary=%d flags=%d\n",
                    ti.firstPoint, ti.chordCount, ti.d0Mm, ti.minChordMm, ti.lastChordMm,
                    ti.maxDeviation, ti.minSpacingViolation, ti.spacingMismatch,
                    ti.duplicateEndpoint, ti.processBoundary, ti.flags);
    spray_jitter_free_report(&r);
    return 0;
}
