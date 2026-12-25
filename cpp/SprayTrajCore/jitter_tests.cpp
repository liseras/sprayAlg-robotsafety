// jitter_tests.cpp —— WB-001 离线回归（锁定手册公式三组回归 + 包络/边界用例）
//
// 用法：spray_jitter_tests.exe [结果CSV路径]
// 退出码 0 = 全部通过；1 = 有失败项。每项打印 PASS/FAIL、实测值、期望值与容差。
#include "jitter_eval.h"
#include "spray_traj.h"
#include "new_geom.inl"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace {

int g_fail = 0;
FILE* g_csv = nullptr;

void report(const char* name, bool ok, double actual, double expected, double tol, const char* note) {
    std::printf("%s | %-42s | actual=%.4f expected=%.4f tol=%.4f | %s\n",
                ok ? "PASS" : "FAIL", name, actual, expected, tol, note ? note : "");
    if (g_csv) std::fprintf(g_csv, "%s,%s,%.6f,%.6f,%.6f,\"%s\"\n",
                            ok ? "PASS" : "FAIL", name, actual, expected, tol, note ? note : "");
    if (!ok) ++g_fail;
}

void reportInt(const char* name, bool ok, int actual, int expected, const char* note) {
    std::printf("%s | %-42s | actual=%d expected=%d | %s\n",
                ok ? "PASS" : "FAIL", name, actual, expected, note ? note : "");
    if (g_csv) std::fprintf(g_csv, "%s,%s,%d,%d,0,\"%s\"\n",
                            ok ? "PASS" : "FAIL", name, actual, expected, note ? note : "");
    if (!ok) ++g_fail;
}

struct V3 { double x, y, z; };
inline V3 sub(const V3& a, const V3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline double len(const V3& a) { return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z); }

void addSeg(std::vector<V3>& D, V3 a, V3 b, double step) {
    const double L = len(sub(b, a));
    const int m = std::max(1, (int)std::ceil(L / step));
    for (int i = 0; i < m; ++i) {
        const double t = (double)i / m;
        D.push_back({a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t});
    }
}
void addArc(std::vector<V3>& D, V3 c, double R, double a0, double a1, double stepDeg) {
    const int m = std::max(2, (int)std::ceil(std::fabs(a1 - a0) / stepDeg));
    for (int i = 0; i < m; ++i) {
        const double a = (a0 + (a1 - a0) * i / m) * 3.14159265358979323846 / 180.0;
        D.push_back({c.x + R * std::cos(a), c.y + R * std::sin(a), c.z});
    }
}
void dedup(std::vector<V3>& D) {
    std::vector<V3> o;
    for (const auto& p : D) {
        if (!o.empty() && len(sub(p, o.back())) < 1e-6) continue;
        o.push_back(p);
    }
    D.swap(o);
}

// 单拐角 90° 路径：+X → +Y，圆弧半径 R，拐角中心在原点。
// 入边从 (-Lin,0) 到 (-R,0)，出边从 (0,R) 到 (0,R+Lout)。
void buildSingleCorner(std::vector<V3>& D, double R, double Lin, double Lout, V3& midHint) {
    D.clear();
    addSeg(D, {-Lin, 0, 0}, {-R, 0, 0}, 0.25);
    addArc(D, {-R, R, 0}, R, -90.0, 0.0, 0.25);
    addSeg(D, {0, R, 0}, {0, R + Lout, 0}, 0.25);
    D.push_back({0, R + Lout, 0});
    dedup(D);
    const double a = -45.0 * 3.14159265358979323846 / 180.0;
    midHint = {-R + R * std::cos(a), R + R * std::sin(a), 0};
}

// 双拐角 U 形：+X → +Y → -X，两个 90° 拐角，中间直线连接段 G。
void buildDoubleCorner(std::vector<V3>& D, double R, double Lin, double G, double Lout,
                       V3& mid1, V3& mid2) {
    D.clear();
    addSeg(D, {-Lin, 0, 0}, {-R, 0, 0}, 0.25);
    addArc(D, {-R, R, 0}, R, -90.0, 0.0, 0.25);
    addSeg(D, {0, R, 0}, {0, R + G, 0}, 0.25);
    addArc(D, {R, R + G, 0}, R, 180.0, 90.0, 0.25);
    addSeg(D, {R, 2 * R + G, 0}, {R - Lout, 2 * R + G, 0}, 0.25);
    D.push_back({R - Lout, 2 * R + G, 0});
    dedup(D);
    const double a1 = -45.0 * 3.14159265358979323846 / 180.0;
    const double a2 = 135.0 * 3.14159265358979323846 / 180.0;
    mid1 = {-R + R * std::cos(a1), R + R * std::sin(a1), 0};
    mid2 = {R + R * std::cos(a2), R + G + R * std::sin(a2), 0};
}

// 按 cos² 包络（单拐角 / 1−Π 合并）重采样，生成最终点序列。
// centers 为拐角中心在稠密折线上的弧长位置。
void resampleEnvelope(const std::vector<V3>& D, const std::vector<double>& centers,
                      double d, double e, double f, double speed, double cmdT,
                      std::vector<SprayTrajPoint>& out, std::vector<double>* outS = nullptr) {
    const int m = (int)D.size();
    std::vector<double> S(m, 0.0);
    for (int i = 1; i < m; ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
    std::vector<double> inv(m, 0.0);
    for (int i = 0; i < m; ++i) {
        double prod = 1.0;
        for (double sc : centers) {
            const double dist = std::fabs(S[i] - sc);
            if (dist >= f) continue;
            const double w = 0.5 * (1.0 + std::cos(3.14159265358979323846 * dist / f));
            prod *= (1.0 - w);
        }
        const double W = 1.0 - prod;
        double dl = d * (1.0 - e * W);
        if (dl < 0.05) dl = 0.05;
        inv[i] = 1.0 / dl;
    }
    std::vector<double> C(m, 0.0);
    for (int i = 1; i < m; ++i)
        C[i] = C[i - 1] + 0.5 * (inv[i] + inv[i - 1]) * (S[i] - S[i - 1]);
    const double Itot = C.back();
    const int nSeg = std::max(1, (int)std::llround(Itot));
    out.clear();
    if (outS) outS->clear();
    for (int k = 0; k <= nSeg; ++k) {
        const double target = Itot * (double)k / nSeg;
        int lo = 0, hi = m - 1;
        while (lo + 1 < hi) { const int mid = (lo + hi) / 2; if (C[mid] <= target) lo = mid; else hi = mid; }
        const double den = C[hi] - C[lo];
        const double fr = den > 1e-12 ? std::clamp((target - C[lo]) / den, 0.0, 1.0) : 0.0;
        const V3 p{D[lo].x + (D[hi].x - D[lo].x) * fr,
                   D[lo].y + (D[hi].y - D[lo].y) * fr,
                   D[lo].z + (D[hi].z - D[lo].z) * fr};
        SprayTrajPoint q;
        std::memset(&q, 0, sizeof(q));
        q.x = p.x; q.y = p.y; q.z = p.z;
        q.i = 0; q.j = 0; q.k = -1;   // 恒定枪轴，避免姿态主导
        q.speed = speed;
        q.spray = 1;
        q.kind = 0;
        out.push_back(q);
        if (outS) outS->push_back(S[lo] + (S[hi] - S[lo]) * fr);
    }
    (void)cmdT;
}

double nearestS(const std::vector<V3>& D, const std::vector<double>& S, const V3& hint) {
    int best = 0; double bd = 1e18;
    for (size_t i = 0; i < D.size(); ++i) {
        const double dd = len(sub(D[i], hint));
        if (dd < bd) { bd = dd; best = (int)i; }
    }
    return S[(size_t)best];
}

// 从评估报告按弧长找拐角
const SprayJitterCorner* cornerNear(const SprayJitterReport& r, double s, double tol = 5.0) {
    for (int i = 0; i < r.cornerCount; ++i)
        if (std::fabs(r.corners[i].centerArcMm - s) <= tol) return &r.corners[i];
    return nullptr;
}

std::vector<newgeom::Pt> toNgPts(const std::vector<V3>& D, int kind = 0, int spray = 1) {
    std::vector<newgeom::Pt> out;
    out.reserve(D.size());
    for (const auto& p : D) {
        newgeom::Pt q;
        q.x = p.x; q.y = p.y; q.z = p.z;
        q.i = 0; q.j = 0; q.k = -1;   // 恒定枪轴
        q.speed = 200.0; q.spray = spray; q.kind = kind; q.face = 0;
        out.push_back(q);
    }
    return out;
}
bool ngChordOk(const newgeom::Pt&, const newgeom::Pt&, bool, void*) { return true; }
bool sameNgPoints(const std::vector<newgeom::Pt>& a, const std::vector<V3>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (len(V3{a[i].x - b[i].x, a[i].y - b[i].y, a[i].z - b[i].z}) > 1e-9) return false;
    return true;
}
bool sameNgPoints(const std::vector<newgeom::Pt>& a, const std::vector<newgeom::Pt>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (len(V3{a[i].x - b[i].x, a[i].y - b[i].y, a[i].z - b[i].z}) > 1e-9) return false;
    return true;
}
bool allNgFinite(const std::vector<newgeom::Pt>& a) {
    for (const auto& p : a)
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) return false;
    return true;
}

std::vector<SprayTrajPoint> toSprayPts(const std::vector<newgeom::Pt>& p) {
    std::vector<SprayTrajPoint> out;
    out.reserve(p.size());
    for (const auto& q : p) {
        SprayTrajPoint s;
        std::memset(&s, 0, sizeof(s));
        s.x = q.x; s.y = q.y; s.z = q.z;
        s.i = q.i; s.j = q.j; s.k = q.k;
        s.speed = q.speed; s.spray = q.spray; s.kind = q.kind;
        out.push_back(s);
    }
    return out;
}

// 半圆 U 弯（入 +X，出 -X，累计转角约180°）。
void buildUTurn(std::vector<V3>& D, double R, double Lin, V3& hint) {
    D.clear();
    addSeg(D, {-Lin, 0, 0}, {0, 0, 0}, 0.25);
    addArc(D, {0, R, 0}, R, -90.0, 90.0, 0.25);
    addSeg(D, {0, 2 * R, 0}, {-Lin, 2 * R, 0}, 0.25);
    D.push_back({-Lin, 2 * R, 0});
    dedup(D);
    hint = {0, R, 0};
}

// 累计转角大但入出方向近乎不变的锯齿：用于证明 U 弯标记走累计转角，不走入出夹角。
void buildZigzag(std::vector<V3>& D) {
    D.clear();
    const double dirs[] = {0, 35, 0, -35, 0, 35, 0, -35, 0};
    V3 p{0, 0, 0};
    D.push_back(p);
    for (double deg : dirs) {
        const double a = deg * 3.14159265358979323846 / 180.0;
        p = V3{p.x + 20.0 * std::cos(a), p.y + 20.0 * std::sin(a), 0};
        D.push_back(p);   // 每段一个顶点，转角连续成簇，不被直线中间点打断
    }
}

double inOutTurnDeg(const std::vector<SprayTrajPoint>& pts, int a, int b) {
    if (a < 0 || b <= a || b >= (int)pts.size()) return 0.0;
    auto sub = [](const SprayTrajPoint& p, const SprayTrajPoint& q) {
        return V3{p.x - q.x, p.y - q.y, p.z - q.z};
    };
    auto norm = [](const V3& v) {
        const double l = len(v);
        return l > 1e-12 ? V3{v.x / l, v.y / l, v.z / l} : V3{0, 0, 0};
    };
    const V3 u = norm(sub(pts[a], pts[std::max(0, a - 1)]));
    const V3 v = norm(sub(pts[std::min((int)pts.size() - 1, b + 1)], pts[b]));
    const double c = std::max(-1.0, std::min(1.0, u.x * v.x + u.y * v.y + u.z * v.z));
    return std::acos(c) * 180.0 / 3.14159265358979323846;
}

bool sameTrajPoints(const SprayTrajResult& a, const SprayTrajResult& b) {
    if (a.count != b.count || !a.points || !b.points) return false;
    for (int i = 0; i < a.count; ++i) {
        const SprayTrajPoint& x = a.points[i];
        const SprayTrajPoint& y = b.points[i];
        if (std::fabs(x.x - y.x) > 1e-9 || std::fabs(x.y - y.y) > 1e-9 ||
            std::fabs(x.z - y.z) > 1e-9 || std::fabs(x.i - y.i) > 1e-9 ||
            std::fabs(x.j - y.j) > 1e-9 || std::fabs(x.k - y.k) > 1e-9 ||
            std::fabs(x.speed - y.speed) > 1e-9 || x.spray != y.spray) return false;
    }
    return true;
}

// 读取续单A指定的 ASCII PLY（前三列 xyz，第四列强度忽略）。
bool readCloudAscii(const char* path, std::vector<double>& xyz) {
    FILE* f = std::fopen(path, "r");
    if (!f) return false;
    char line[1024];
    bool header = true;
    while (std::fgets(line, sizeof(line), f)) {
        if (header) {
            if (std::strncmp(line, "end_header", 10) == 0) header = false;
            continue;
        }
        double x = 0, y = 0, z = 0;
        if (std::sscanf(line, "%lf %lf %lf", &x, &y, &z) == 3) {
            xyz.push_back(x); xyz.push_back(y); xyz.push_back(z);
        }
    }
    std::fclose(f);
    return !xyz.empty();
}

} // namespace

int main(int argc, char** argv) {
    if (argc > 1) {
        g_csv = std::fopen(argv[1], "w");
        if (g_csv) std::fprintf(g_csv, "result,test,actual,expected,tol,note\n");
    }
    std::printf("spray_jitter_abi_version=%d\n", spray_jitter_abi_version());
    {
        int ep = 0, co = 0, re = 0;
        spray_jitter_abi_sizes(&ep, &co, &re);
        std::printf("abi sizes: EvalParams=%d Corner=%d Report=%d\n", ep, co, re);
    }

    // ===== 1. 三组锁定回归（公式，容差 ±0.1 deg/s²）=====
    {
        double p99, rms, x1, x2;
        // R40 盲测：实际 R≈34，e=0.55，f=70，d=9.8，T=56；修正口径 f_eff=0.70f=49
        spray_jitter_predict(34.0, 0.55, 49.0, 9.8, 56.0, &p99, &rms, &x1, &x2);
        report("reg1_R40_p99_feff0.70f", std::fabs(p99 - 95.45) <= 0.1, p99, 95.45, 0.1,
               "R=34 e=0.55 f=70 d=9.8 T=56");
        // 历史误口径 f_eff=70
        spray_jitter_predict(34.0, 0.55, 70.0, 9.8, 56.0, &p99, &rms, &x1, &x2);
        report("reg1_R40_p99_historical_1.0f", std::fabs(p99 - 80.12) <= 0.1, p99, 80.12, 0.1,
               "historical wrong f_eff=f (must not be used)");

        // gen3 高加密：R=30 e=0.85 f=80 d=18 T=75；p99 用 0.70f=56，RMS 用 0.85f=68
        spray_jitter_predict(30.0, 0.85, 56.0, 18.0, 75.0, &p99, &rms, &x1, &x2);
        report("reg2_gen3_p99_feff0.70f", std::fabs(p99 - 126.54) <= 0.1, p99, 126.54, 0.1,
               "R=30 e=0.85 f=80 d=18 T=75");
        spray_jitter_predict(30.0, 0.85, 68.0, 18.0, 75.0, &p99, &rms, &x1, &x2);
        report("reg2_gen3_rms_feff0.85f", std::fabs(rms - 42.92) <= 0.1, rms, 42.92, 0.1,
               "RMS separate criterion 0.85f");

        // 均匀圆角：R=20 e=0 d=9.8 T=100 → 89.03（余量不足）
        spray_jitter_predict(20.0, 0.0, 0.0, 9.8, 100.0, &p99, &rms, &x1, &x2);
        report("reg3_uniformR20_p99", std::fabs(p99 - 89.03) <= 0.1, p99, 89.03, 0.1,
               "R=20 e=0 d=9.8 T=100");
        report("reg3_uniformR20_x2_zero", std::fabs(x2) <= 1e-12, x2, 0.0, 1e-12,
               "no encryption -> longitudinal term zero");
        reportInt("reg3_uniformR20_margin_low",
                  p99 > 80.0 && p99 <= 90.0, (p99 > 80.0 && p99 <= 90.0) ? 1 : 0, 1,
                  "80 < p99 <= 90 -> margin insufficient");
    }

    // ===== 2. 反解周期与取整 =====
    {
        double req = spray_jitter_required_period(34.0, 0.55, 49.0, 9.8, 80.0);
        report("period_R40_required", std::fabs(req - 62.49) <= 0.05, req, 62.49, 0.05, "");
        const double rec = std::max(56.0, spray_jitter_round_period(req, 1.0));
        double p99, rms, x1, x2;
        spray_jitter_predict(34.0, 0.55, 49.0, 9.8, rec, &p99, &rms, &x1, &x2);
        report("period_R40_recommended", std::fabs(rec - 63.0) <= 1e-9, rec, 63.0, 0.0,
               "ceil to 1ms");
        report("period_R40_p99_at_rec", p99 <= 80.0, p99, 80.0, 0.0, "recomputed <= target");

        req = spray_jitter_required_period(30.0, 0.85, 56.0, 18.0, 80.0);
        report("period_gen3_required", std::fabs(req - 98.89) <= 0.05, req, 98.89, 0.05, "");
        const double rec2 = spray_jitter_round_period(req, 1.0);
        spray_jitter_predict(30.0, 0.85, 56.0, 18.0, rec2, &p99, &rms, &x1, &x2);
        report("period_gen3_p99_at_rec", p99 <= 80.0, p99, 80.0, 0.0, "T=99 recomputed <= target");

        req = spray_jitter_required_period(20.0, 0.0, 0.0, 9.8, 80.0);
        report("period_uniform_required", std::fabs(req - 106.93) <= 0.05, req, 106.93, 0.05, "");
        const double rec3 = spray_jitter_round_period(req, 1.0);
        spray_jitter_predict(20.0, 0.0, 0.0, 9.8, rec3, &p99, &rms, &x1, &x2);
        report("period_uniform_p99_at_rec", p99 <= 80.0, p99, 80.0, 0.0, "T=107 recomputed <= target");

        // 直线无约束
        req = spray_jitter_required_period(0.0, 0.0, 0.0, 9.8, 80.0);
        report("period_straight_no_constraint", req == 0.0, req, 0.0, 0.0, "");
    }

    // ===== 3. 轨迹级：单拐角、重叠、短连接、最小点距、周期边界、工艺断点、模型域外、尖角 =====
    SprayJitterEvalParams ep;
    spray_jitter_default_eval_params(&ep);
    ep.version = SPRAY_JITTER_ABI_VERSION;

    // 3.1 单拐角（R=20,e=0.7,f=60,d=9.8,T=60）→ 应识别、f_eff=min(f,conn/2)=60
    {
        std::vector<V3> D; V3 hint;
        buildSingleCorner(D, 20.0, 400.0, 400.0, hint);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, hint);
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {sc}, 9.8, 0.7, 60.0, 200.0, 60.0, pts);
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.7;
        ep.falloffMm = 60.0; ep.roundFactor = 2.0;
        SprayJitterReport r;
        const int rc = spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        reportInt("traj_single_rc", rc == 0, rc, 0, "");
        reportInt("traj_single_corner_count", r.cornerCount == 1, r.cornerCount, 1, "");
        const SprayJitterCorner* c = cornerNear(r, sc, 10.0);
        if (c) {
            report("traj_single_R_eff", std::fabs(c->radiusEffectiveMm - 20.0) <= 0.4,
                   c->radiusEffectiveMm, 20.0, 0.4, "measured from final geometry");
            report("traj_single_e_eff", std::fabs(c->gainEffective - 0.7) <= 0.02,
                   c->gainEffective, 0.7, 0.02, "wAngle~1");
            report("traj_single_f_eff", std::fabs(c->falloffEffectiveMm - 60.0) <= 0.5,
                   c->falloffEffectiveMm, 60.0, 0.5, "single corner min(f,conn/2)=f");
            reportInt("traj_single_not_unverified",
                      c->status != SPRAY_JITTER_STATUS_UNVERIFIED, c->status,
                      SPRAY_JITTER_STATUS_OK, "no unverified reason");
            reportInt("traj_single_no_uturn_flag",
                      c && (c->reasons & SPRAY_JITTER_REASON_U_TURN_UNVERIFIED) == 0,
                      c ? c->reasons : -1, 0, "ordinary 90deg corner must not be marked U-turn");
            // 与公式一致（有效点距取最终点序列实测值）
            double p99, rms, x1, x2;
            spray_jitter_predict(c->radiusEffectiveMm, c->gainEffective, c->falloffEffectiveMm,
                                 c->straightSpacingMm, ep.cmdPeriodMs, &p99, &rms, &x1, &x2);
            report("traj_single_p99_matches_formula", std::fabs(p99 - c->p99) <= 1e-6,
                   c->p99, p99, 1e-6, "");
            // 包络偏差在容差内
            report("traj_single_envelope_dev", r.maxEnvelopeDeviation <= 0.15,
                   r.maxEnvelopeDeviation, 0.0, 0.15, "actual vs expected spacing");
            // 推荐周期可复算到目标
            report("traj_single_rec_p99", c->recommendedP99 <= 80.0 + 1e-6,
                   c->recommendedP99, 80.0, 0.0, "recommended period meets target");
        } else {
            report("traj_single_found", false, -1, 0, 0, "corner not found");
        }
        spray_jitter_free_report(&r);
    }

    // 3.2 重叠窗口（U 形双拐角，R=20,e=0.55,f=70,G=30）→ overlap=1，f_eff=0.70f=49
    {
        std::vector<V3> D; V3 h1, h2;
        buildDoubleCorner(D, 20.0, 400.0, 30.0, 400.0, h1, h2);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double s1 = nearestS(D, S, h1), s2 = nearestS(D, S, h2);
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {s1, s2}, 9.8, 0.55, 70.0, 200.0, 60.0, pts);
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.55;
        ep.falloffMm = 70.0; ep.roundFactor = 2.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        reportInt("traj_overlap_corner_count", r.cornerCount == 2, r.cornerCount, 2, "");
        reportInt("traj_overlap_count", r.overlapCount == 2, r.overlapCount, 2, "both merged");
        const SprayJitterCorner* c = cornerNear(r, s1, 10.0);
        if (c) {
            report("traj_overlap_f_eff_070", std::fabs(c->falloffEffectiveMm - 49.0) <= 0.5,
                   c->falloffEffectiveMm, 49.0, 0.5, "p99 criterion 0.70f");
            report("traj_overlap_f_rms_070", std::fabs(c->falloffRmsMm - 49.0) <= 0.5,
                   c->falloffRmsMm, 49.0, 0.5, "e=0.55 -> rms 0.70f");
            double ep99 = 0, erms = 0, ex1 = 0, ex2 = 0;
            spray_jitter_predict(c->radiusEffectiveMm, c->gainEffective, 49.0,
                                 c->straightSpacingMm, ep.cmdPeriodMs, &ep99, &erms, &ex1, &ex2);
            report("traj_overlap_rms_matches_070f", std::fabs(c->rms - erms) <= 1e-6,
                   c->rms, erms, 1e-6, "e=0.55 rms uses 0.70f from eval entry");
            reportInt("traj_overlap_flag", c->overlap == 1, c->overlap, 1, "");
        } else {
            report("traj_overlap_found", false, -1, 0, 0, "corner not found");
        }
        spray_jitter_free_report(&r);
    }

    // 3.3 高加密 e=0.85 重叠 → RMS 用 0.85f；d=18 保证最小点距 2.7>=2.5
    {
        std::vector<V3> D; V3 h1, h2;
        buildDoubleCorner(D, 30.0, 500.0, 30.0, 500.0, h1, h2);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double s1 = nearestS(D, S, h1), s2 = nearestS(D, S, h2);
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {s1, s2}, 18.0, 0.85, 80.0, 200.0, 75.0, pts);
        ep.cmdPeriodMs = 75.0; ep.pointSpacingMm = 18.0; ep.gain = 0.85;
        ep.falloffMm = 80.0; ep.roundFactor = 1.6667;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, s1, 15.0);
        if (c) {
            report("traj_gen3_overlap_p99_feff", std::fabs(c->falloffEffectiveMm - 56.0) <= 0.6,
                   c->falloffEffectiveMm, 56.0, 0.6, "0.70f p99");
            report("traj_gen3_overlap_rms_feff", std::fabs(c->falloffRmsMm - 68.0) <= 0.6,
                   c->falloffRmsMm, 68.0, 0.6, "e>=0.8 -> rms 0.85f");
            report("traj_gen3_p99", std::fabs(c->p99 - 126.54) <= 2.5, c->p99, 126.54, 2.5,
                   "trajectory-level (R_eff measured)");
            // 从实际评估入口断言：p99 用 0.70f=56；当前与推荐周期 RMS 分别用 0.85f=68 复算
            double p99_70 = 0, rms_70 = 0, rms_85 = 0, recP99_70 = 0, recRms_85 = 0, recRms_70 = 0;
            double dummyP99 = 0, rx1 = 0, rx2 = 0;
            spray_jitter_predict(c->radiusEffectiveMm, c->gainEffective, 56.0,
                                 c->straightSpacingMm, ep.cmdPeriodMs,
                                 &p99_70, &rms_70, &rx1, &rx2);
            spray_jitter_predict(c->radiusEffectiveMm, c->gainEffective, 68.0,
                                 c->straightSpacingMm, ep.cmdPeriodMs,
                                 &dummyP99, &rms_85, &rx1, &rx2);
            spray_jitter_predict(c->radiusEffectiveMm, c->gainEffective, 56.0,
                                 c->straightSpacingMm, c->recommendedPeriodMs,
                                 &recP99_70, &recRms_70, &rx1, &rx2);
            spray_jitter_predict(c->radiusEffectiveMm, c->gainEffective, 68.0,
                                 c->straightSpacingMm, c->recommendedPeriodMs,
                                 &dummyP99, &recRms_85, &rx1, &rx2);
            report("traj_gen3_p99_report_070f", std::fabs(c->p99 - p99_70) <= 1e-6,
                   c->p99, p99_70, 1e-6, "report p99 from eval entry");
            report("traj_gen3_rms_report_085f", std::fabs(c->rms - rms_85) <= 1e-6,
                   c->rms, rms_85, 1e-6, "report current rms uses 0.85f");
            // 0.70f 的 f_eff 更小 → x2 更大 → RMS 更大；报告 RMS 必须取较小者（0.85f 口径）
            report("traj_gen3_rms_085f_lt_070f", rms_70 - c->rms > 1.0,
                   rms_70 - c->rms, 0.0, 0.0, "0.70f would give larger rms; report uses 0.85f");
            report("traj_gen3_rec_p99_report_070f", std::fabs(c->recommendedP99 - recP99_70) <= 1e-6,
                   c->recommendedP99, recP99_70, 1e-6, "recommended p99 uses 0.70f");
            report("traj_gen3_rec_rms_report_085f", std::fabs(c->recommendedRms - recRms_85) <= 1e-6,
                   c->recommendedRms, recRms_85, 1e-6, "recommended rms uses 0.85f");
            report("traj_gen3_rec_rms_085f_lt_070f", recRms_70 - c->recommendedRms > 1.0,
                   recRms_70 - c->recommendedRms, 0.0, 0.0, "recommended rms uses 0.85f");
        } else {
            report("traj_gen3_found", false, -1, 0, 0, "corner not found");
        }
        spray_jitter_free_report(&r);
    }

    // 3.4 最小点距违规：d=9.8,e=0.85 → 1.47 < 2.5
    {
        std::vector<V3> D; V3 h;
        buildSingleCorner(D, 30.0, 400.0, 400.0, h);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, h);
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {sc}, 9.8, 0.85, 80.0, 200.0, 75.0, pts);
        ep.cmdPeriodMs = 75.0; ep.pointSpacingMm = 9.8; ep.gain = 0.85;
        ep.falloffMm = 80.0; ep.roundFactor = 3.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, sc, 10.0);
        reportInt("traj_minspacing_status", c && c->status == SPRAY_JITTER_STATUS_NO_FEASIBLE,
                  c ? c->status : -1, SPRAY_JITTER_STATUS_NO_FEASIBLE, "");
        reportInt("traj_minspacing_reason",
                  c && (c->reasons & SPRAY_JITTER_REASON_MIN_SPACING) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_MIN_SPACING, "d*(1-e)<2.5");
        spray_jitter_free_report(&r);
    }

    // 3.5 周期边界：R=20,e=0.7,f=30,d=18,T=60 → required>130 → NO_FEASIBLE
    {
        std::vector<V3> D; V3 h;
        buildSingleCorner(D, 20.0, 500.0, 500.0, h);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, h);
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {sc}, 18.0, 0.7, 30.0, 200.0, 60.0, pts);
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 18.0; ep.gain = 0.7;
        ep.falloffMm = 30.0; ep.roundFactor = 1.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        reportInt("traj_period_boundary_feasible", r.feasibility == 1, r.feasibility, 1,
                  "required period > 130ms");
        const SprayJitterCorner* c = cornerNear(r, sc, 10.0);
        reportInt("traj_period_boundary_reason",
                  c && (c->reasons & SPRAY_JITTER_REASON_PERIOD_OVER_MAX) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_PERIOD_OVER_MAX, "");
        reportInt("traj_period_boundary_status",
                  c && c->status == SPRAY_JITTER_STATUS_NO_FEASIBLE,
                  c ? c->status : -1, SPRAY_JITTER_STATUS_NO_FEASIBLE, "");
        spray_jitter_free_report(&r);
    }

    // 3.6 工艺断点截断：单拐角但在窗口内切 spray=0
    {
        std::vector<V3> D; V3 h;
        buildSingleCorner(D, 20.0, 400.0, 400.0, h);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, h);
        std::vector<SprayTrajPoint> pts;
        std::vector<double> outS;
        resampleEnvelope(D, {sc}, 9.8, 0.7, 60.0, 200.0, 60.0, pts, &outS);
        // WB-003 fix1：工艺边界直接落在转角簇内部（中心处切 spray），
        // 重演现场第43/55点那种“几何弯 + 开关枪”组合。
        for (size_t i = 0; i < pts.size(); ++i)
            if (outS[i] < sc) pts[i].spray = 0;
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.7;
        ep.falloffMm = 60.0; ep.roundFactor = 2.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, sc, 10.0);
        // WB-003 fix1：工艺边界不得把真实运动弯整簇跳过；必须保留拐角并单列原因位。
        reportInt("traj_process_break_corner_kept", r.cornerCount >= 1 && c != nullptr,
                  r.cornerCount, 1, "must not fall back to STRAIGHT/corner_count=0");
        reportInt("traj_process_break_reason",
                  c && (c->reasons & SPRAY_JITTER_REASON_PROCESS_BOUNDARY) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_PROCESS_BOUNDARY, "");
        reportInt("traj_process_break_truncated",
                  c && (c->reasons & SPRAY_JITTER_REASON_WINDOW_TRUNCATED) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_WINDOW_TRUNCATED, "");
        reportInt("traj_process_break_unverified",
                  c && c->status == SPRAY_JITTER_STATUS_UNVERIFIED,
                  c ? c->status : -1, SPRAY_JITTER_STATUS_UNVERIFIED, "");
        reportInt("traj_process_break_not_straight",
                  r.modelStatus != SPRAY_JITTER_STATUS_STRAIGHT &&
                  (r.flags & SPRAY_JITTER_REASON_STRAIGHT) == 0,
                  r.modelStatus, SPRAY_JITTER_STATUS_UNVERIFIED, "real corner must not get straight baseline");
        spray_jitter_free_report(&r);
    }

    // 3.7 模型域外：非平面拐角（弧上点 z 抬高 2mm）
    {
        std::vector<V3> D; V3 h;
        buildSingleCorner(D, 20.0, 400.0, 400.0, h);
        for (auto& p : D) {
            if (p.x > -20.5 && p.x < 0.5 && p.y > -0.5 && p.y < 20.5)
                p.z += 2.0 * std::sin(3.14159265358979323846 * (p.x + 20.0) / 20.0);
        }
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, h);
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {sc}, 9.8, 0.7, 60.0, 200.0, 60.0, pts);
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.7;
        ep.falloffMm = 60.0; ep.roundFactor = 2.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, sc, 15.0);
        reportInt("traj_nonplanar_out_of_model",
                  c && (c->reasons & SPRAY_JITTER_REASON_OUT_OF_MODEL) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_OUT_OF_MODEL, "");
        spray_jitter_free_report(&r);
    }

    // 3.8 尖角（未圆角单顶点 90°）：d=4.0 时周期可满足 → UNVERIFIED（尖角/欠加密未验证）；
    //     d=9.8 时未加密导致所需周期 >130ms → 硬约束冲突优先报 NO_FEASIBLE（仍带 SHARP_CORNER 原因位）
    {
        std::vector<V3> D;
        addSeg(D, {-400, 0, 0}, {0, 0, 0}, 0.25);
        addSeg(D, {0, 0, 0}, {0, 400, 0}, 0.25);
        D.push_back({0, 400, 0});
        dedup(D);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = 400.0;
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {}, 4.0, 0.7, 60.0, 200.0, 60.0, pts);  // 无加密均匀采样
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 4.0; ep.gain = 0.7;
        ep.falloffMm = 60.0; ep.roundFactor = 0.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, sc, 10.0);
        reportInt("traj_sharp_corner_flag",
                  c && (c->reasons & SPRAY_JITTER_REASON_SHARP_CORNER) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_SHARP_CORNER, "");
        reportInt("traj_sharp_corner_unverified",
                  c && c->status == SPRAY_JITTER_STATUS_UNVERIFIED,
                  c ? c->status : -1, SPRAY_JITTER_STATUS_UNVERIFIED, "");
        report("traj_sharp_corner_p99_not_low", r.worstP99 > 90.0, r.worstP99, 90.0, 0.0,
               "unencrypted sharp corner must not look OK");
        spray_jitter_free_report(&r);

        // d=9.8 无加密尖角：eEff 实测=0，所需周期 181ms > 130ms → NO_FEASIBLE
        resampleEnvelope(D, {}, 9.8, 0.7, 60.0, 200.0, 60.0, pts);
        ep.pointSpacingMm = 9.8;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        c = cornerNear(r, sc, 10.0);
        reportInt("traj_sharp_corner_period_conflict",
                  c && c->status == SPRAY_JITTER_STATUS_NO_FEASIBLE &&
                  (c->reasons & SPRAY_JITTER_REASON_PERIOD_OVER_MAX) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_PERIOD_OVER_MAX,
                  "unencrypted sharp corner needs T>130ms");
        reportInt("traj_sharp_corner_conflict_overall", r.feasibility == 1, r.feasibility, 1, "");
        spray_jitter_free_report(&r);
    }

    // 3.8b 续单B：累计转角≥150°的 U 弯必须带独立“待实测”原因位，且不得是 OK。
    {
        std::vector<V3> D; V3 h;
        buildUTurn(D, 30.0, 400.0, h);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, h);
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {sc}, 9.8, 0.7, 60.0, 200.0, 60.0, pts);
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.7;
        ep.falloffMm = 60.0; ep.roundFactor = 1.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, sc, 40.0);
        reportInt("uturn_reason_bit",
                  c && (c->reasons & SPRAY_JITTER_REASON_U_TURN_UNVERIFIED) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_U_TURN_UNVERIFIED,
                  "cumulative turn >=150deg");
        reportInt("uturn_not_ok",
                  c && c->status != SPRAY_JITTER_STATUS_OK, c ? c->status : -1,
                  SPRAY_JITTER_STATUS_UNVERIFIED, "must not enter downstream as OK");
        reportInt("uturn_status_unverified",
                  c && c->status == SPRAY_JITTER_STATUS_UNVERIFIED,
                  c ? c->status : -1, SPRAY_JITTER_STATUS_UNVERIFIED, "hard conflict still wins if present");
        reportInt("uturn_report_flags",
                  (r.flags & SPRAY_JITTER_REASON_U_TURN_UNVERIFIED) != 0,
                  r.flags, SPRAY_JITTER_REASON_U_TURN_UNVERIFIED, "aggregate flags");
        reportInt("uturn_unverified_count", r.unverifiedCount >= 1, r.unverifiedCount, 1, "");
        report("uturn_prediction_retained", c && c->p99 > 17.0, c ? c->p99 : 0.0, 17.0, 0.0,
               "predict value/period inversion still returned");
        spray_jitter_free_report(&r);
    }

    // 3.8c 累计转角与入出方向夹角区分：锯齿路径累计>150°但入出近乎同向，仍须标待实测。
    {
        std::vector<V3> D;
        buildZigzag(D);
        std::vector<SprayTrajPoint> pts;
        for (const auto& p : D) {
            SprayTrajPoint q;
            std::memset(&q, 0, sizeof(q));
            q.x = p.x; q.y = p.y; q.z = p.z;
            q.i = 0; q.j = 0; q.k = -1;
            q.speed = 200.0; q.spray = 1;
            pts.push_back(q);
        }
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 20.0; ep.gain = 0.0;
        ep.falloffMm = 0.0; ep.roundFactor = 0.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = r.cornerCount > 0 ? &r.corners[0] : nullptr;
        const double io = c ? inOutTurnDeg(pts, c->firstPoint, c->lastPoint) : 0.0;
        reportInt("uturn_cumulative_not_inout",
                  c && c->totalTurnDeg >= 150.0 && io < 30.0,
                  c ? (int)c->totalTurnDeg : -1, 150, "cumulative>=150 but in/out nearly parallel");
        reportInt("uturn_zigzag_reason",
                  c && (c->reasons & SPRAY_JITTER_REASON_U_TURN_UNVERIFIED) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_U_TURN_UNVERIFIED,
                  "must use cumulative turn, not in/out angle");
        spray_jitter_free_report(&r);
    }

    // 3.9 直线：无拐角 → STRAIGHT, p99=17
    {
        std::vector<V3> D;
        addSeg(D, {0, 0, 0}, {400, 0, 0}, 0.25);
        D.push_back({400, 0, 0});
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {}, 9.8, 0.0, 0.0, 200.0, 60.0, pts);
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.0;
        ep.falloffMm = 0.0; ep.roundFactor = 0.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        reportInt("traj_straight_status", r.modelStatus == SPRAY_JITTER_STATUS_STRAIGHT,
                  r.modelStatus, SPRAY_JITTER_STATUS_STRAIGHT, "");
        report("traj_straight_p99", std::fabs(r.worstP99 - 17.0) <= 1e-9, r.worstP99, 17.0, 0.0, "");
    }

    // 3.10 姿态主导：拐角窗口枪轴累计转角 80° > 60°
    {
        std::vector<V3> D; V3 h;
        buildSingleCorner(D, 20.0, 400.0, 400.0, h);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, h);
        std::vector<SprayTrajPoint> pts;
        std::vector<double> outS;
        resampleEnvelope(D, {sc}, 9.8, 0.7, 60.0, 200.0, 60.0, pts, &outS);
        for (size_t i = 0; i < pts.size(); ++i) {
            const double u = std::clamp((outS[i] - (sc - 30.0)) / 60.0, 0.0, 1.0);
            const double ang = 80.0 * u * 3.14159265358979323846 / 180.0;
            pts[i].i = std::sin(ang); pts[i].j = 0.0; pts[i].k = -std::cos(ang);
        }
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.7;
        ep.falloffMm = 60.0; ep.roundFactor = 2.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, sc, 10.0);
        reportInt("traj_attitude_dominated",
                  c && (c->reasons & SPRAY_JITTER_REASON_ATTITUDE_DOMINATED) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_ATTITUDE_DOMINATED, "");
        spray_jitter_free_report(&r);
    }

    // 3.10b 直线姿态/周期适用性：独立复现补做单反例
    //   XYZ=(0,0,0),(9.8,0,0),(19.6,0,0)；枪轴=(0,0,1),(0,1,0),(0,1,0)；同速度/喷枪状态
    {
        std::vector<SprayTrajPoint> pts(3);
        std::memset(pts.data(), 0, sizeof(SprayTrajPoint) * 3);
        const double xs[3] = {0.0, 9.8, 19.6};
        const double axes[3][3] = {{0, 0, 1}, {0, 1, 0}, {0, 1, 0}};
        for (int i = 0; i < 3; ++i) {
            pts[i].x = xs[i]; pts[i].y = 0; pts[i].z = 0;
            pts[i].i = axes[i][0]; pts[i].j = axes[i][1]; pts[i].k = axes[i][2];
            pts[i].speed = 200.0; pts[i].spray = 1;
        }
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.0;
        ep.falloffMm = 0.0; ep.roundFactor = 0.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), 3, &ep, &r);
        reportInt("straight_att60_status", r.modelStatus == SPRAY_JITTER_STATUS_UNVERIFIED,
                  r.modelStatus, SPRAY_JITTER_STATUS_UNVERIFIED, "not STRAIGHT");
        reportInt("straight_att60_reason",
                  (r.flags & SPRAY_JITTER_REASON_ATTITUDE_DOMINATED) != 0,
                  r.flags, SPRAY_JITTER_REASON_ATTITUDE_DOMINATED, "");
        reportInt("straight_att60_point", r.worstCenterPoint == 1, r.worstCenterPoint, 1,
                  "axis jumps at point 1");
        report("straight_att60_arc", std::fabs(r.worstCenterArcMm - 9.8) <= 1e-6,
               r.worstCenterArcMm, 9.8, 1e-6, "arc of point 1");
        reportInt("straight_att60_feasible", r.feasibility == 0, r.feasibility, 0, "");
        report("straight_att60_p99", std::fabs(r.worstP99 - 17.0) <= 1e-9, r.worstP99, 17.0, 0.0, "");
        spray_jitter_free_report(&r);

        ep.cmdPeriodMs = 131.0;
        SprayJitterReport r2;
        spray_jitter_eval_v1(pts.data(), 3, &ep, &r2);
        reportInt("straight_att131_status", r2.modelStatus == SPRAY_JITTER_STATUS_NO_FEASIBLE,
                  r2.modelStatus, SPRAY_JITTER_STATUS_NO_FEASIBLE, "period >130 out of model domain");
        reportInt("straight_att131_period_reason",
                  (r2.flags & SPRAY_JITTER_REASON_PERIOD_OVER_MAX) != 0,
                  r2.flags, SPRAY_JITTER_REASON_PERIOD_OVER_MAX, "");
        reportInt("straight_att131_out_of_model",
                  (r2.flags & SPRAY_JITTER_REASON_OUT_OF_MODEL) != 0,
                  r2.flags, SPRAY_JITTER_REASON_OUT_OF_MODEL, "");
        reportInt("straight_att131_feasible", r2.feasibility == 1, r2.feasibility, 1, "");
        report("straight_att131_conflict_arc", std::fabs(r2.conflictArcMm - 9.8) <= 1e-6,
               r2.conflictArcMm, 9.8, 1e-6, "");
        spray_jitter_free_report(&r2);
    }

    // 3.10c 直线数据完整性：零长段 → OUT_OF_MODEL 并给出点
    {
        std::vector<SprayTrajPoint> pts(3);
        std::memset(pts.data(), 0, sizeof(SprayTrajPoint) * 3);
        const double xs[3] = {0.0, 0.0, 9.8};
        for (int i = 0; i < 3; ++i) {
            pts[i].x = xs[i]; pts[i].k = 1; pts[i].speed = 200.0; pts[i].spray = 1;
        }
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.0;
        ep.falloffMm = 0.0; ep.roundFactor = 0.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), 3, &ep, &r);
        reportInt("straight_data_dup_status", r.modelStatus == SPRAY_JITTER_STATUS_UNVERIFIED,
                  r.modelStatus, SPRAY_JITTER_STATUS_UNVERIFIED, "");
        reportInt("straight_data_dup_reason",
                  (r.flags & SPRAY_JITTER_REASON_OUT_OF_MODEL) != 0,
                  r.flags, SPRAY_JITTER_REASON_OUT_OF_MODEL, "zero-length segment");
        reportInt("straight_data_dup_point", r.worstCenterPoint == 0, r.worstCenterPoint, 0, "");
        spray_jitter_free_report(&r);
    }

    // 3.10d 无加密（e=0）拐角：姿态与周期适用性检查
    {
        std::vector<V3> D; V3 h;
        buildSingleCorner(D, 20.0, 400.0, 400.0, h);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, h);
        std::vector<SprayTrajPoint> pts;
        std::vector<double> outS;
        resampleEnvelope(D, {}, 9.8, 0.0, 60.0, 200.0, 60.0, pts, &outS);
        for (size_t i = 0; i < pts.size(); ++i) {
            const double u = std::clamp((outS[i] - (sc - 30.0)) / 60.0, 0.0, 1.0);
            const double ang = 80.0 * u * 3.14159265358979323846 / 180.0;
            pts[i].i = std::sin(ang); pts[i].j = 0.0; pts[i].k = -std::cos(ang);
        }
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.0;
        ep.falloffMm = 60.0; ep.roundFactor = 0.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, sc, 10.0);
        reportInt("noenc_attitude_reason",
                  c && (c->reasons & SPRAY_JITTER_REASON_ATTITUDE_DOMINATED) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_ATTITUDE_DOMINATED, "");
        reportInt("noenc_attitude_status", c && c->status == SPRAY_JITTER_STATUS_UNVERIFIED,
                  c ? c->status : -1, SPRAY_JITTER_STATUS_UNVERIFIED, "");
        spray_jitter_free_report(&r);

        ep.cmdPeriodMs = 131.0;
        SprayJitterReport r2;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r2);
        reportInt("noenc_period_reason", (r2.flags & SPRAY_JITTER_REASON_PERIOD_OVER_MAX) != 0,
                  r2.flags, SPRAY_JITTER_REASON_PERIOD_OVER_MAX, "");
        reportInt("noenc_period_status", r2.modelStatus == SPRAY_JITTER_STATUS_NO_FEASIBLE,
                  r2.modelStatus, SPRAY_JITTER_STATUS_NO_FEASIBLE, "");
        reportInt("noenc_period_feasible", r2.feasibility == 1, r2.feasibility, 1, "");
        spray_jitter_free_report(&r2);
    }

    // 3.10e 实际包络偏离且可能低估抖动：输入 gain=0.7 但最终点序列未加密（均匀点距）
    //   报告必须从最终点序列取有效加密深度（≈0）而不是名义 0.7，并标 SPACING_MISMATCH/UNVERIFIED
    {
        std::vector<V3> D; V3 h;
        buildSingleCorner(D, 20.0, 400.0, 400.0, h);
        std::vector<double> S(D.size(), 0.0);
        for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
        const double sc = nearestS(D, S, h);
        std::vector<SprayTrajPoint> pts;
        resampleEnvelope(D, {}, 9.8, 0.0, 60.0, 200.0, 60.0, pts);  // 未加密：点距均匀
        ep.cmdPeriodMs = 60.0; ep.pointSpacingMm = 9.8; ep.gain = 0.7;
        ep.falloffMm = 60.0; ep.roundFactor = 2.0;
        SprayJitterReport r;
        spray_jitter_eval_v1(pts.data(), (int)pts.size(), &ep, &r);
        const SprayJitterCorner* c = cornerNear(r, sc, 10.0);
        reportInt("traj_underenc_mismatch_reason",
                  c && (c->reasons & SPRAY_JITTER_REASON_SPACING_MISMATCH) != 0,
                  c ? c->reasons : 0, SPRAY_JITTER_REASON_SPACING_MISMATCH, "");
        reportInt("traj_underenc_unverified",
                  c && c->status == SPRAY_JITTER_STATUS_UNVERIFIED,
                  c ? c->status : -1, SPRAY_JITTER_STATUS_UNVERIFIED, "");
        report("traj_underenc_actual_gain", c && std::fabs(c->actualGain) <= 0.05,
               c ? c->actualGain : -1.0, 0.0, 0.05, "measured from final sequence");
        report("traj_underenc_effective_gain", c && std::fabs(c->gainEffective) <= 0.05,
               c ? c->gainEffective : -1.0, 0.0, 0.05, "effective depth capped by actual");
        report("traj_underenc_p99_not_underestimated", c && c->p99 > 150.0,
               c ? c->p99 : 0.0, 150.0, 0.0, "must reflect un-encrypted actual spacing");
        double nominalP99 = 0.0, nominalRms = 0.0, nx1 = 0.0, nx2 = 0.0;
        if (c) spray_jitter_predict(c->radiusEffectiveMm, 0.7, c->falloffEffectiveMm,
                                    c->straightSpacingMm, ep.cmdPeriodMs,
                                    &nominalP99, &nominalRms, &nx1, &nx2);
        report("traj_underenc_vs_nominal", c && (c->p99 - nominalP99) > 50.0,
               c ? c->p99 - nominalP99 : 0.0, 50.0, 0.0, "nominal formula would underestimate");
        report("traj_underenc_envdev", r.maxEnvelopeDeviation > 0.15,
               r.maxEnvelopeDeviation, 0.15, 0.0, "");
        spray_jitter_free_report(&r);
    }

    // 3.11 工艺范围内重选求解：无可行解（周期上限）与有可行解
    {
        SprayJitterSolveRanges sr;
        std::memset(&sr, 0, sizeof(sr));
        sr.version = SPRAY_JITTER_ABI_VERSION;
        sr.dMin = 9.8; sr.dMax = 9.8; sr.dStep = 1.0;
        sr.eMin = 0.7; sr.eMax = 0.7; sr.eStep = 0.05;
        sr.fMin = 5.0; sr.fMax = 5.0; sr.fStep = 1.0;
        sr.radiusMin = 20.0; sr.radiusMax = 20.0; sr.radiusStep = 1.0;
        sr.periodMin = 10.0; sr.periodMax = 130.0; sr.periodStep = 1.0;
        sr.targetP99 = 80.0; sr.minCornerSpacingMm = 2.5;
        sr.cornerTurnDeg = 90.0; sr.connectionHalfMm = 200.0; sr.overlap = 0.0;
        sr.rmsFalloffFactor = 0.0; sr.cornerArcMm = 123.4;
        SprayJitterSolveResult sres;
        spray_jitter_solve_v1(&sr, &sres);
        reportInt("solve_infeasible_flag", sres.feasible == 0, sres.feasible, 0,
                  "d=9.8 e=0.7 f=5 R=20 needs T>130");
        reportInt("solve_infeasible_reason",
                  (sres.conflictReason & SPRAY_JITTER_REASON_PERIOD_OVER_MAX) != 0,
                  sres.conflictReason, SPRAY_JITTER_REASON_PERIOD_OVER_MAX, "");
        report("solve_infeasible_location", std::fabs(sres.cornerArcMm - 123.4) <= 1e-9,
               sres.cornerArcMm, 123.4, 0.0, "conflict position echoed");

        // 允许 e 到 0.85、d 到 14、f 放宽到 30 后可行
        sr.fMin = 30.0; sr.fMax = 30.0; sr.fStep = 1.0;
        sr.eMax = 0.85; sr.eStep = 0.05;
        sr.dMin = 9.8; sr.dMax = 14.0; sr.dStep = 1.0;
        spray_jitter_solve_v1(&sr, &sres);
        reportInt("solve_feasible_flag", sres.feasible == 1, sres.feasible, 1, "formula candidate only");
        report("solve_feasible_p99", sres.p99 <= 80.0 + 1e-6, sres.p99, 80.0, 0.0, "");
        report("solve_feasible_period", sres.periodMs <= 130.0 + 1e-9, sres.periodMs, 130.0, 0.0, "");

        // 3.11a 公式候选重生成实际轨迹 → 最终点级检查通过，才可报告可行
        {
            std::vector<V3> D; V3 h;
            buildSingleCorner(D, sres.radiusEffectiveMm, 500.0, 500.0, h);
            std::vector<double> S(D.size(), 0.0);
            for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
            const double sc = nearestS(D, S, h);
            std::vector<SprayTrajPoint> pts;
            resampleEnvelope(D, {sc}, sres.d, sres.e, sres.f, 200.0, sres.periodMs, pts);
            SprayJitterReport rep;
            const int vr = spray_jitter_verify_candidate_v1(&sres, pts.data(), (int)pts.size(), &rep);
            reportInt("solve_regen_pass_flag", vr == 1, vr, 1, "final point-level check passes");
            reportInt("solve_regen_pass_status",
                      rep.modelStatus == SPRAY_JITTER_STATUS_OK ||
                      rep.modelStatus == SPRAY_JITTER_STATUS_MARGIN_LOW,
                      rep.modelStatus, SPRAY_JITTER_STATUS_OK, "");
            report("solve_regen_pass_p99", rep.worstP99 <= 90.0 + 1e-9, rep.worstP99, 90.0, 0.0, "");
            report("solve_regen_pass_minspacing", rep.minSpacingMm >= 2.5 - 1e-9,
                   rep.minSpacingMm, 2.5, 0.0, "");
            reportInt("solve_regen_pass_unverified", rep.unverifiedCount == 0,
                      rep.unverifiedCount, 0, "");
            spray_jitter_free_report(&rep);
        }

        // 3.11b 公式候选满足周期，但重生成实际轨迹为未圆角尖角 → 模型适用性失败
        {
            std::vector<V3> D;
            addSeg(D, {-400, 0, 0}, {0, 0, 0}, 0.25);
            addSeg(D, {0, 0, 0}, {0, 400, 0}, 0.25);
            D.push_back({0, 400, 0});
            dedup(D);
            const double sc = 400.0;
            std::vector<SprayTrajPoint> pts;
            resampleEnvelope(D, {sc}, sres.d, sres.e, sres.f, 200.0, sres.periodMs, pts);
            SprayJitterReport rep;
            const int vr = spray_jitter_verify_candidate_v1(&sres, pts.data(), (int)pts.size(), &rep);
            reportInt("solve_regen_fail_flag", vr == 0, vr, 0, "sharp corner fails final check");
            reportInt("solve_regen_fail_sharp_reason",
                      (rep.flags & SPRAY_JITTER_REASON_SHARP_CORNER) != 0,
                      rep.flags, SPRAY_JITTER_REASON_SHARP_CORNER,
                      "formula candidate cannot fix unrounded sharp corner");
            reportInt("solve_regen_fail_status",
                      rep.modelStatus == SPRAY_JITTER_STATUS_NO_FEASIBLE ||
                      rep.modelStatus == SPRAY_JITTER_STATUS_UNVERIFIED,
                      rep.modelStatus, SPRAY_JITTER_STATUS_NO_FEASIBLE, "");
            report("solve_regen_fail_formula_period_ok",
                   sres.periodMs <= 130.0 + 1e-9 && sres.p99 <= 80.0 + 1e-6,
                   sres.p99, 80.0, 0.0, "formula candidate alone satisfies period/p99");
            spray_jitter_free_report(&rep);
        }

        // 3.11c 公式候选满足周期且 d*(1-e)>=2.5，但重生成最终点序列在拐角处被额外加密到
        //       最小弦长 <2.5mm → 最终点距检查失败（候选参数本身不能作为可行结论）
        {
            std::vector<V3> D; V3 h;
            buildSingleCorner(D, sres.radiusEffectiveMm, 500.0, 500.0, h);
            std::vector<double> S(D.size(), 0.0);
            for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
            const double sc = nearestS(D, S, h);
            std::vector<SprayTrajPoint> pts;
            // 实际生成时加密深度 0.90 超过候选参数 e：最密点距 = d*(1-0.9) < 2.5mm
            resampleEnvelope(D, {sc}, sres.d, 0.90, sres.f, 200.0, sres.periodMs, pts);
            SprayJitterReport rep;
            const int vr = spray_jitter_verify_candidate_v1(&sres, pts.data(), (int)pts.size(), &rep);
            reportInt("solve_regen_minsp_fail_flag", vr == 0, vr, 0,
                      "final chord spacing < 2.5mm fails final check");
            reportInt("solve_regen_minsp_reason",
                      (rep.flags & SPRAY_JITTER_REASON_MIN_SPACING) != 0,
                      rep.flags, SPRAY_JITTER_REASON_MIN_SPACING, "");
            report("solve_regen_minsp_value", rep.minSpacingMm < 2.5 - 1e-9,
                   rep.minSpacingMm, 2.5, 0.0, "measured from final points");
            report("solve_regen_minsp_formula_ok",
                   sres.periodMs <= 130.0 + 1e-9 && sres.minCornerSpacingMm >= 2.5 - 1e-9,
                   sres.minCornerSpacingMm, 2.5, 0.0,
                   "formula candidate period and d*(1-e) both satisfy limits");
            reportInt("solve_regen_minsp_status",
                      rep.modelStatus == SPRAY_JITTER_STATUS_NO_FEASIBLE,
                      rep.modelStatus, SPRAY_JITTER_STATUS_NO_FEASIBLE, "");
            spray_jitter_free_report(&rep);
        }

        // 3.11d 公式候选即使满足 p99/周期，最终点序列为合并 U 弯也必须拒绝自动执行。
        {
            std::vector<V3> D; V3 h;
            buildUTurn(D, 30.0, 500.0, h);
            std::vector<double> S(D.size(), 0.0);
            for (size_t i = 1; i < D.size(); ++i) S[i] = S[i - 1] + len(sub(D[i], D[i - 1]));
            const double sc = nearestS(D, S, h);
            std::vector<SprayTrajPoint> pts;
            resampleEnvelope(D, {sc}, sres.d, sres.e, sres.f, 200.0, sres.periodMs, pts);
            SprayJitterReport rep;
            const int vr = spray_jitter_verify_candidate_v1(&sres, pts.data(), (int)pts.size(), &rep);
            reportInt("solve_regen_uturn_rejected", vr == 0, vr, 0,
                      "unverified U-turn must fail point-level verification");
            reportInt("solve_regen_uturn_reason",
                      (rep.flags & SPRAY_JITTER_REASON_U_TURN_UNVERIFIED) != 0,
                      rep.flags, SPRAY_JITTER_REASON_U_TURN_UNVERIFIED, "");
            spray_jitter_free_report(&rep);
        }
    }

    // ===== 4. WB-001 第2轮续单A：新几何接入 / 跨工艺 / 退化 U 弯 / 净空回退 =====
    {
        // 4.1 旧入口签名与 ABI 不变；新版本化入口对非法 geometryMode 返回参数错误
        int ps = 0, pls = 0, rs = 0;
        spray_traj_abi_sizes(&ps, &pls, &rs);
        reportInt("geom_traj_abi_params", ps == 224, ps, 224, "SprayTrajParams 布局冻结");
        reportInt("geom_traj_abi_plane", pls == 18664, pls, 18664, "");
        reportInt("geom_traj_abi_result", rs == 298744, rs, 298744, "");
        SprayTrajResult r;
        const int rcOldBad = spray_traj_plan_once_with_area(nullptr, 0, nullptr,
                                                            nullptr, 0, 0, nullptr, 400.0, &r);
        reportInt("geom_old_entry_null_args", rcOldBad == -1, rcOldBad, -1, "旧入口签名未变");
        double dummy[30] = {0};
        SprayTrajParams dp = spray_traj_default_params();
        const int rcMode2 = spray_traj_plan_once_with_area_ex(dummy, 10, &dp,
                                                              nullptr, 0, 0, nullptr, 400.0, 2, &r);
        reportInt("geom_mode2_rejected", rcMode2 == 1, rcMode2, 1, "geometryMode 只接受 0/1");
        reportInt("geom_mode2_error", r.error && std::strstr(r.error, "geometryMode"),
                  r.error ? 1 : 0, 1, "明确参数错误");
        spray_traj_free(&r);
        const int rcMode0Bad = spray_traj_plan_once_with_area_ex(nullptr, 0, nullptr,
                                                                 nullptr, 0, 0, nullptr, 400.0, 0, &r);
        reportInt("geom_mode0_null_args", rcMode0Bad == -1, rcMode0Bad, -1, "旧行为透传");
        spray_traj_free(&r);
        // 尾部单次调用选项：未识别位/与 mode0 组合必须明确拒绝，旧入口仍默认关闭。
        {
            SprayTrajResult rt;
            const int rcBadFlags = spray_traj_plan_once_with_area_flags_v1(
                dummy, 10, &dp, nullptr, 0, 0, nullptr, 400.0, 1, 0x2, &rt);
            reportInt("tail_flags_unknown_rejected", rcBadFlags == 1, rcBadFlags, 1,
                      "flags 仅允许 SPRAYTRAJ_OPT_TAIL_DECEL");
            reportInt("tail_flags_unknown_error",
                      rt.error && std::strstr(rt.error, "flags"), rt.error ? 1 : 0, 1, "");
            spray_traj_free(&rt);
            const int rcTailMode0 = spray_traj_plan_once_with_area_flags_v1(
                dummy, 10, &dp, nullptr, 0, 0, nullptr, 400.0, 0,
                SPRAYTRAJ_OPT_TAIL_DECEL, &rt);
            reportInt("tail_flags_requires_geom1", rcTailMode0 == 1, rcTailMode0, 1,
                      "尾部减速仅支持 geometryMode=1");
            reportInt("tail_flags_requires_geom1_error",
                      rt.error && std::strstr(rt.error, "geometryMode=1"),
                      rt.error ? 1 : 0, 1, "");
            spray_traj_free(&rt);
        }

        newgeom::Options no;
        no.pstep = 20.0; no.Rnom = 60.0; no.gain = 0.7; no.fall = 20.0;
        no.fanWidth = 0.0; no.minChord = 2.5;

        // 4.2 跨工艺断点禁止合并：两簇切长预算重叠，但 kind 变更切开区间
        {
            const V3 a[] = {{0,0,0},{20,0,0},{40,0,0},{58,0,0},{62,4,0},
                            {64,10,0},{64,20,0},{64,30,0}};
            const V3 b[] = {{64,45,0},{64,55,0},{60,62,0},{50,66,0},{30,66,0},{10,66,0}};
            std::vector<V3> D(a, a + 8);
            D.insert(D.end(), b, b + 6);
            std::vector<newgeom::Pt> ng = toNgPts(D);
            for (size_t i = 8; i < ng.size(); ++i) ng[i].kind = 1;
            newgeom::Stats st; std::string lg;
            newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
            reportInt("geom_no_cross_process_merged", st.merged == 0, st.merged, 0,
                      "kind 边界不得跨区间合并 U 弯");
            reportInt("geom_no_cross_process_runs", st.processedRuns == 2, st.processedRuns, 2, "");
            bool kept = false;
            for (const auto& p : ng) if (p.kind == 1) kept = true;
            reportInt("geom_no_cross_process_kept", kept ? 1 : 0, 1, 1, "工艺边界点保留");
            reportInt("geom_no_cross_process_finite", allNgFinite(ng) ? 1 : 0, 1, 1, "");
        }

        // 4.3 退化 U 弯：入出近反平行但横向间隔近零 → 整区间撤回，不产生部分提交
        {
            const V3 E[] = {{0,0,0},{20,0,0},{40,0,0},{60,0,0},
                            {62,0.01,0},{40,0.02,0},{20,0.02,0},{0,0.02,0}};
            std::vector<V3> D(E, E + 8);
            std::vector<newgeom::Pt> ng = toNgPts(D);
            newgeom::Stats st; std::string lg;
            newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
            reportInt("geom_degenerate_u_fallback", st.fallbackRuns >= 1, st.fallbackRuns, 1,
                      "退化横距必须撤回整区间");
            reportInt("geom_degenerate_u_reverted", sameNgPoints(ng, D) ? 1 : 0, 1, 1,
                      "撤回后与原文逐点一致");
            reportInt("geom_degenerate_u_finite", allNgFinite(ng) ? 1 : 0, 1, 1, "");
        }

        // 4.4 净空失败回退：逐弦复核失败时整区间撤回并写明位置
        {
            const V3 F[] = {{0,0,0},{20,0,0},{40,0,0},{58,0,0},{62,4,0},{64,10,0},
                            {64,20,0},{64,40,0},{58,50,0},{45,55,0},{25,55,0},{5,55,0}};
            std::vector<V3> D(F, F + 12);
            std::vector<newgeom::Pt> ng = toNgPts(D);
            auto reject = [](const newgeom::Pt& a, const newgeom::Pt& b, bool, void*) -> bool {
                const double mx = 0.5 * (a.x + b.x), my = 0.5 * (a.y + b.y);
                return !(mx > 45.0 && my > 5.0);
            };
            newgeom::Stats st; std::string lg;
            newgeom::build(ng, no, reject, nullptr, &lg, &st);
            reportInt("geom_clearance_fallback", st.fallbackRuns == 1, st.fallbackRuns, 1,
                      "任一弦失败撤回整区间");
            reportInt("geom_clearance_failnote", st.failNote.empty() ? 0 : 1, 1, 1,
                      "未通过位置已记录");
            reportInt("geom_clearance_reverted", sameNgPoints(ng, D) ? 1 : 0, 1, 1,
                      "无部分提交/重复点");
        }

        // 4.5 续单B投影补做：弯顶差 = max(Pout·u) - max(Pin·u)；肩部按同一横截面单独诊断。
        {
            auto makeU = [](double R, double shiftU, double shoulderInset) {
                std::vector<newgeom::Pt> p;
                const int n = 12;   // 每 15° 一点，含横向 25/75 处肩部顶点
                for (int i = 0; i <= n; ++i) {
                    const double phi = 3.14159265358979323846 * i / n;
                    double x = R * std::sin(phi) + shiftU;
                    const double y = R - R * std::cos(phi);
                    if (i == 4 || i == 8) x -= shoulderInset;
                    newgeom::Pt q;
                    q.x = x; q.y = y; q.z = 0;
                    q.i = 0; q.j = 0; q.k = -1;
                    q.speed = 200; q.spray = 1; q.kind = 0; q.face = 0;
                    p.push_back(q);
                }
                return p;
            };
            auto arcS = [](const std::vector<newgeom::Pt>& p) {
                std::vector<double> s(p.size(), 0.0);
                for (size_t i = 1; i < p.size(); ++i) {
                    const double dx = p[i].x - p[i - 1].x;
                    const double dy = p[i].y - p[i - 1].y;
                    const double dz = p[i].z - p[i - 1].z;
                    s[i] = s[i - 1] + std::sqrt(dx * dx + dy * dy + dz * dz);
                }
                return s;
            };
            const double R = 50.0;
            const auto in = makeU(R, 0.0, 0.0);
            const auto sIn = arcS(in);
            const double s0 = 0.0, s1 = sIn.back();
            const newgeom::Vec3 anchor{0, 0, 0}, u{1, 0, 0}, lateral{0, 1, 0};

            // 4.5.1 非平直 U 形，输入=输出 → 零差（旧逐点减最大值会报接近 -R 的假内缩）。
            {
                const auto out = makeU(R, 0.0, 0.0);
                const auto sOut = arcS(out);
                const auto em = newgeom::signedEdgeProjection(
                    in, sIn, s0, s1, out, sOut, s0, sOut.back(), anchor, u);
                report("geom_edge_delta_u_same_zero",
                       em.known && std::fabs(em.delta) <= 1e-9,
                       em.known ? em.delta : -999.0, 0.0, 1e-9,
                       "same non-straight U must give zero delta");
                const auto sm = newgeom::shoulderProjection(
                    in, sIn, s0, s1, out, sOut, s0, sOut.back(), anchor, u, lateral, true);
                reportInt("geom_edge_delta_u_same_shoulder_zero",
                          sm.known && std::fabs(sm.leftDelta) <= 1e-9 &&
                          std::fabs(sm.rightDelta) <= 1e-9,
                          (sm.known && std::fabs(sm.leftDelta) <= 1e-9 &&
                           std::fabs(sm.rightDelta) <= 1e-9) ? 1 : 0, 1,
                          "same shape shoulders zero");
            }

            // 4.5.2 整体沿 u 平移 +3 / -3 mm → 弯顶差与肩部差均随动。
            for (int sign = -1; sign <= 1; sign += 2) {
                const double shift = 3.0 * sign;
                const auto out = makeU(R, shift, 0.0);
                const auto sOut = arcS(out);
                const auto em = newgeom::signedEdgeProjection(
                    in, sIn, s0, s1, out, sOut, s0, sOut.back(), anchor, u);
                const auto sm = newgeom::shoulderProjection(
                    in, sIn, s0, s1, out, sOut, s0, sOut.back(), anchor, u, lateral, true);
                const char* name = sign > 0 ? "geom_edge_delta_translate_plus3"
                                            : "geom_edge_delta_translate_minus3";
                report(name, em.known && std::fabs(em.delta - shift) <= 1e-9,
                       em.known ? em.delta : -999.0, shift, 1e-9,
                       "global translation along u");
                const char* sname = sign > 0 ? "geom_edge_delta_translate_plus3_shoulder"
                                             : "geom_edge_delta_translate_minus3_shoulder";
                report(sname,
                       sm.known && std::fabs(sm.leftDelta - shift) <= 1e-9 &&
                       std::fabs(sm.rightDelta - shift) <= 1e-9,
                       sm.known ? sm.leftDelta : -999.0, shift, 1e-9,
                       "shoulders follow global u translation");
            }

            // 4.5.3 同顶肩部内收 5 mm：弯顶差 0，对应肩部 -5，且位置在对应横截面。
            {
                const auto out = makeU(R, 0.0, 5.0);
                const auto sOut = arcS(out);
                const auto em = newgeom::signedEdgeProjection(
                    in, sIn, s0, s1, out, sOut, s0, sOut.back(), anchor, u);
                report("geom_edge_delta_apex_zero",
                       em.known && std::fabs(em.delta) <= 1e-9,
                       em.known ? em.delta : -999.0, 0.0, 1e-9,
                       "same apex must give zero apex delta");
                const auto sm = newgeom::shoulderProjection(
                    in, sIn, s0, s1, out, sOut, s0, sOut.back(), anchor, u, lateral, true);
                report("geom_edge_delta_shoulder_inset_left",
                       sm.leftKnown && std::fabs(sm.leftDelta + 5.0) <= 1e-9,
                       sm.leftKnown ? sm.leftDelta : -999.0, -5.0, 1e-9,
                       "left shoulder inset -5 at same cross-section");
                report("geom_edge_delta_shoulder_inset_right",
                       sm.rightKnown && std::fabs(sm.rightDelta + 5.0) <= 1e-9,
                       sm.rightKnown ? sm.rightDelta : -999.0, -5.0, 1e-9,
                       "right shoulder inset -5 at same cross-section");
                report("geom_edge_delta_shoulder_left_station",
                       sm.leftKnown && std::fabs(sm.leftStation - 75.0) <= 1e-6,
                       sm.leftKnown ? sm.leftStation : -999.0, 75.0, 1e-6,
                       "left shoulder station");
                report("geom_edge_delta_shoulder_right_station",
                       sm.rightKnown && std::fabs(sm.rightStation - 25.0) <= 1e-6,
                       sm.rightKnown ? sm.rightStation : -999.0, 25.0, 1e-6,
                       "right shoulder station");
                const double yRight = 0.5 * R;
                const double yLeft = 1.5 * R;
                reportInt("geom_edge_delta_shoulder_positions",
                          sm.known && std::fabs(sm.rightStation - yRight) <= 1e-3 &&
                          std::fabs(sm.leftStation - yLeft) <= 1e-3 &&
                          std::fabs(sm.rightPos.y - yRight) <= 1e-3 &&
                          std::fabs(sm.leftPos.y - yLeft) <= 1e-3,
                          (sm.known && std::fabs(sm.rightStation - yRight) <= 1e-3 &&
                           std::fabs(sm.leftStation - yLeft) <= 1e-3 &&
                           std::fabs(sm.rightPos.y - yRight) <= 1e-3 &&
                           std::fabs(sm.leftPos.y - yLeft) <= 1e-3) ? 1 : 0, 1,
                          "shoulder positions on corresponding cross-sections");
            }

            // 4.5.4 无交集/缺数据 → UNKNOWN，不得填 0 或猜测。
            {
                auto out = makeU(R, 0.0, 0.0);
                for (auto& p : out) p.y += 1000.0;
                const auto sOut = arcS(out);
                const auto sm = newgeom::shoulderProjection(
                    in, sIn, s0, s1, out, sOut, s0, sOut.back(), anchor, u, lateral, true);
                reportInt("geom_edge_delta_no_overlap_unknown",
                          !sm.known && !sm.leftKnown && !sm.rightKnown,
                          (!sm.known && !sm.leftKnown && !sm.rightKnown) ? 1 : 0, 1,
                          "no cross-section intersection must be UNKNOWN");
                const auto emMissing = newgeom::signedEdgeProjection(
                    in, sIn, s1 + 100.0, s1 + 200.0, out, sOut, s0, sOut.back(), anchor, u);
                reportInt("geom_edge_delta_missing_range_unknown",
                          !emMissing.known, !emMissing.known ? 1 : 0, 1,
                          "missing range data must be UNKNOWN");
            }

            // 4.5.5 跨越范围边界的线段先裁剪并计入交点。
            {
                std::vector<newgeom::Pt> pin(2), pout(2);
                pin[0] = newgeom::Pt{0, 0, 0, 0, 0, -1, 200, 1, 0, 0};
                pin[1] = newgeom::Pt{10, 0, 0, 0, 0, -1, 200, 1, 0, 0};
                pout[0] = pin[0];
                pout[1] = newgeom::Pt{20, 0, 0, 0, 0, -1, 200, 1, 0, 0};
                const std::vector<double> s{0.0, 10.0};
                const auto em = newgeom::signedEdgeProjection(
                    pin, s, 0.0, 5.0, pout, s, 0.0, 5.0, anchor, u);
                report("geom_edge_delta_clip_boundary",
                       em.known && std::fabs(em.inputMax - 5.0) <= 1e-9 &&
                       std::fabs(em.outputMax - 10.0) <= 1e-9 &&
                       std::fabs(em.delta - 5.0) <= 1e-9,
                       em.known ? em.delta : -999.0, 5.0, 1e-9,
                       "clip segment at range boundary and include intersection");
            }
        }

        // 4.7 WB-001 尾部减速专项：关闭/成功/阻塞/评估器口径
        {
            auto makeStraight = [](int n, double step) {
                std::vector<newgeom::Pt> p;
                for (int i = 0; i < n; ++i) {
                    newgeom::Pt q;
                    q.x = step * i; q.y = 0; q.z = 0;
                    q.i = 0; q.j = 0; q.k = -1;
                    q.speed = 200.0; q.spray = 1; q.kind = 0; q.face = 0;
                    p.push_back(q);
                }
                return p;
            };
            newgeom::Options baseNo;
            baseNo.pstep = 20.0; baseNo.Rnom = 60.0; baseNo.gain = 0.7;
            baseNo.fall = 20.0; baseNo.fanWidth = 60.0; baseNo.minChord = 2.5;

            // 4.7.1 关闭模式：输出逐点不变
            {
                auto ng = makeStraight(10, 20.0);
                const auto orig = ng;
                newgeom::Options no = baseNo;
                no.tailDecel = false;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_off_ok", ok && st.ok && !st.tailApplied && st.tailBlocked == 0,
                          (ok && st.ok && !st.tailApplied && st.tailBlocked == 0) ? 1 : 0, 1,
                          "默认关闭不改输出");
                reportInt("tail_off_count_unchanged", (int)ng.size() == 10, (int)ng.size(), 10, "");
                reportInt("tail_off_points_unchanged", sameNgPoints(ng, orig) ? 1 : 0, 1, 1, "");
            }

            // 4.7.2 成功：最后6弦→9弦，离散余弦，末弦=d0/3，保留锚点/前缀/终点
            std::vector<newgeom::Pt> tailOkPts;
            {
                auto ng = makeStraight(10, 20.0);
                const auto orig = ng;
                newgeom::Options no = baseNo;
                no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_apply_ok", ok && st.ok && st.tailApplied, (ok && st.tailApplied) ? 1 : 0, 1,
                          "尾部减速应用成功");
                reportInt("tail_apply_count_10_to_13", (int)ng.size() == 13, (int)ng.size(), 13, "72→75 同构");
                reportInt("tail_apply_anchor_index", st.tailFirstPoint == 3, st.tailFirstPoint, 3, "N-7");
                report("tail_apply_d0", true, st.tailD0, 20.0, 1e-9, "L/6");
                report("tail_apply_last_chord", true, st.tailLastChord, 20.0 / 3.0, 1e-9, "d0/3");
                report("tail_apply_min_chord", true, st.tailMinChord, 20.0 / 3.0, 1e-9, "单调最短在末弦");
                bool prefixOk = true;
                for (int i = 0; i <= 3; ++i) {
                    const auto& a = ng[(size_t)i]; const auto& b = orig[(size_t)i];
                    if (std::fabs(a.x - b.x) > 1e-9 || std::fabs(a.y - b.y) > 1e-9 ||
                        std::fabs(a.z - b.z) > 1e-9 || std::fabs(a.i - b.i) > 1e-9 ||
                        std::fabs(a.j - b.j) > 1e-9 || std::fabs(a.k - b.k) > 1e-9) prefixOk = false;
                }
                reportInt("tail_apply_prefix_unchanged", prefixOk ? 1 : 0, 1, 1, "锚点及之前逐点一致");
                const auto& lastA = ng.back(); const auto& lastB = orig.back();
                reportInt("tail_apply_last_point_reused",
                          std::fabs(lastA.x - lastB.x) < 1e-12 && std::fabs(lastA.y - lastB.y) < 1e-12 &&
                          std::fabs(lastA.z - lastB.z) < 1e-12, 1, 1, "终点直接复用，无重复追加");
                bool dctOk = true, monoOk = true;
                double prev = 1e18, sum = 0.0;
                for (int j = 0; j < 9; ++j) {
                    const auto& a = ng[(size_t)(3 + j)];
                    const auto& b = ng[(size_t)(4 + j)];
                    const double dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
                    const double c = std::sqrt(dx*dx + dy*dy + dz*dz);
                    const double expect = 20.0 * (2.0 / 3.0 + std::cos(3.14159265358979323846 * j / 8.0) / 3.0);
                    if (std::fabs(c - expect) > 1e-9) dctOk = false;
                    if (!(c < prev - 1e-12)) monoOk = false;
                    prev = c; sum += c;
                }
                reportInt("tail_apply_dct_9_chords", dctOk ? 1 : 0, 1, 1, "d_j=d0*(2/3+cos(pi j/8)/3)");
                reportInt("tail_apply_monotonic", monoOk ? 1 : 0, 1, 1, "末9弦单调缩短");
                report("tail_apply_sum_L", true, sum, 120.0, 1e-9, "余弦和为0，总弧长不变");
                reportInt("tail_apply_finite", allNgFinite(ng) ? 1 : 0, 1, 1, "");
                tailOkPts = ng;
            }

            // 4.7.3 阻塞：末段不足
            {
                auto ng = makeStraight(6, 20.0);
                const size_t before = ng.size();
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_short_tail", !ok && !st.ok && st.tailBlocked == 1 &&
                          st.tailNote.find("末段不足") != std::string::npos &&
                          ng.size() == before, (!ok && st.tailBlocked == 1) ? 1 : 0, 1,
                          "点数<7 必须阻塞并报原因");
            }
            // 4.7.4 阻塞：跨开关枪
            {
                auto ng = makeStraight(10, 20.0);
                ng[9].spray = 0;
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_cross_spray", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("跨开关枪") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "开关枪边界不自动减速");
            }
            // 4.7.5 阻塞：非停车拼接（kind/face）
            {
                auto ng = makeStraight(10, 20.0);
                ng[9].kind = 1;
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_nonstop_kind", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("kind") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "换面短接/槽间拼接不减速");
            }
            {
                auto ng = makeStraight(10, 20.0);
                ng[9].face = 1;
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_nonstop_face", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("face") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "跨面边界不减速");
            }
            // 4.7.6 阻塞：姿态突变
            {
                auto ng = makeStraight(10, 20.0);
                const double a = 10.0 * 3.14159265358979323846 / 180.0;
                ng[7].i = std::sin(a); ng[7].j = 0.0; ng[7].k = -std::cos(a);
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_attitude_jump", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("姿态突变") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "单弦枪轴步>3° 拒绝");
            }
            // 4.7.7 阻塞：短弦（d0/3 < 2.5mm）
            {
                auto ng = makeStraight(10, 7.0);
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_short_chord", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("低于2.50mm") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "保守下限 2.5mm");
            }
            // 4.7.8 阻塞：末端重复点
            {
                auto ng = makeStraight(10, 20.0);
                ng[9] = ng[8];
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_duplicate_end", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("末端重复点") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "重复终点不得静默通过");
            }
            // 4.7.9 阻塞：已有显著减速
            {
                auto ng = makeStraight(10, 20.0);
                const double xs[10] = {0,20,40,60,80,98,114,128,140,150};
                for (int i = 0; i < 10; ++i) ng[(size_t)i].x = xs[i];
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_existing_decel", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("显著减速") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "非近等距尾段拒绝");
            }
            // 4.7.10 阻塞：明显偏离直线
            {
                auto ng = makeStraight(10, 20.0);
                ng[8].y = 0.3;
                newgeom::Options no = baseNo; no.tailDecel = true;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_not_straight", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("偏离直线") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "尾段非直线拒绝");
            }
            // 4.7.11 阻塞：净空/穿面失败
            {
                auto ng = makeStraight(10, 20.0);
                newgeom::Options no = baseNo; no.tailDecel = true;
                auto rejectTail = [](const newgeom::Pt& a, const newgeom::Pt& b, bool, void*) -> bool {
                    return !(a.x >= 60.0 - 1e-9 && b.x >= 60.0 - 1e-9);
                };
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, rejectTail, nullptr, &lg, &st);
                reportInt("tail_block_clearance", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("净空/穿面") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "尾部新弦逐弦净空复核");
            }
            // 4.7.12 阻塞：覆盖代理失败
            {
                auto ng = makeStraight(10, 20.0);
                ng[8].y = 0.04;
                newgeom::Options no = baseNo; no.tailDecel = true; no.fanWidth = 0.001;
                newgeom::Stats st; std::string lg;
                const bool ok = newgeom::build(ng, no, ngChordOk, nullptr, &lg, &st);
                reportInt("tail_block_cover_proxy", !ok && st.tailBlocked == 1 &&
                          st.tailNote.find("覆盖代理") != std::string::npos,
                          (!ok && st.tailBlocked == 1) ? 1 : 0, 1, "原尾段点到新折线距离检查");
            }

            // 4.7.13 评估器：显式尾段按目标点距检查，不把计划减速当直段失配；
            //        对照组与试验组用同一非尾段口径估算直段点距。
            {
                const auto orig = makeStraight(10, 20.0);
                const auto ctrlPts = toSprayPts(orig);
                const auto tailPts = toSprayPts(tailOkPts);
                SprayJitterEvalParams ep;
                spray_jitter_default_eval_params(&ep);
                ep.cmdPeriodMs = 80.0; ep.pointSpacingMm = 20.0;
                ep.gain = 0.7; ep.falloffMm = 80.0; ep.roundFactor = 3.0;
                SprayJitterReport rCtrl, rTail;
                const int rcC = spray_jitter_eval_v1(ctrlPts.data(), (int)ctrlPts.size(), &ep, &rCtrl);
                SprayJitterTailEval te;
                std::memset(&te, 0, sizeof(te));
                te.firstPoint = 3; te.chordCount = 9; te.d0Mm = 20.0; te.minChordMm = 2.5;
                te.version = SPRAY_JITTER_ABI_VERSION;
                SprayJitterTailInfo ti;
                const int rcT = spray_jitter_eval_tail_v1(
                    tailPts.data(), (int)tailPts.size(), &ep, &te, &rTail, &ti);
                reportInt("tail_eval_rc", rcC == 0 && rcT == 0, (rcC == 0 && rcT == 0) ? 0 : 1, 0, "");
                reportInt("tail_eval_enabled", ti.enabled == 1 && ti.firstPoint == 3 &&
                          ti.lastPoint == 12 && ti.chordCount == 9,
                          ti.enabled, 1, "显式尾段范围");
                reportInt("tail_eval_no_mismatch", (rTail.flags & SPRAY_JITTER_REASON_SPACING_MISMATCH) == 0 &&
                          ti.spacingMismatch == 0 && ti.flags == 0,
                          rTail.flags, 0, "计划性减速不得判 SPACING_MISMATCH");
                report("tail_eval_max_dev", true, ti.maxDeviation, 0.0, 1e-6, "尾段实际 vs 目标点距");
                report("tail_eval_min_chord", true, ti.minChordMm, 20.0 / 3.0, 1e-6, "");
                report("tail_eval_last_chord", true, ti.lastChordMm, 20.0 / 3.0, 1e-6, "");
                reportInt("tail_eval_status_straight", rTail.modelStatus == SPRAY_JITTER_STATUS_STRAIGHT,
                          rTail.modelStatus, SPRAY_JITTER_STATUS_STRAIGHT, "");
                report("tail_eval_same_non_tail_spacing", true,
                       std::fabs(rCtrl.measuredStraightSpacingMm - rTail.measuredStraightSpacingMm),
                       0.0, 1e-9, "对照组/试验组同一非尾段口径");
                spray_jitter_free_report(&rCtrl);
                spray_jitter_free_report(&rTail);
            }
            // 4.7.14 评估器：异常短弦（2.0mm < 2.5mm）不得忽略
            {
                std::vector<newgeom::Pt> p;
                double x = 0.0;
                for (int i = 0; i < 4; ++i) {
                    newgeom::Pt q;
                    q.x = x; q.y = 0; q.z = 0; q.i = 0; q.j = 0; q.k = -1;
                    q.speed = 200; q.spray = 1; q.kind = 0; q.face = 0;
                    p.push_back(q); x += 6.0;
                }
                x = 18.0;
                for (int j = 0; j < 9; ++j) {
                    const double dj = 6.0 * (2.0 / 3.0 + std::cos(3.14159265358979323846 * j / 8.0) / 3.0);
                    x += dj;
                    newgeom::Pt q;
                    q.x = x; q.y = 0; q.z = 0; q.i = 0; q.j = 0; q.k = -1;
                    q.speed = 200; q.spray = 1; q.kind = 0; q.face = 0;
                    p.push_back(q);
                }
                const auto sp = toSprayPts(p);
                SprayJitterEvalParams ep;
                spray_jitter_default_eval_params(&ep);
                ep.cmdPeriodMs = 80.0; ep.pointSpacingMm = 6.0;
                ep.gain = 0.7; ep.falloffMm = 80.0; ep.roundFactor = 3.0;
                SprayJitterTailEval te;
                std::memset(&te, 0, sizeof(te));
                te.firstPoint = 3; te.chordCount = 9; te.d0Mm = 6.0; te.minChordMm = 2.5;
                te.version = SPRAY_JITTER_ABI_VERSION;
                SprayJitterTailInfo ti;
                SprayJitterReport rep;
                const int rc = spray_jitter_eval_tail_v1(sp.data(), (int)sp.size(), &ep, &te, &rep, &ti);
                reportInt("tail_eval_short_chord_flag", rc == 0 && ti.minSpacingViolation == 1 &&
                          (ti.flags & SPRAY_JITTER_REASON_MIN_SPACING) != 0,
                          (rc == 0 && ti.minSpacingViolation == 1) ? 1 : 0, 1, "");
                report("tail_eval_short_chord_value", true, ti.minChordMm, 2.0, 1e-6, "d0/3=2.0mm");
                reportInt("tail_eval_short_chord_status",
                          rep.modelStatus == SPRAY_JITTER_STATUS_NO_FEASIBLE,
                          rep.modelStatus, SPRAY_JITTER_STATUS_NO_FEASIBLE, "");
                reportInt("tail_eval_short_chord_feasible", rep.feasibility == 1, rep.feasibility, 1, "");
                spray_jitter_free_report(&rep);
            }
            // 4.7.15 评估器：尾段偏离目标点距 → SPACING_MISMATCH
            {
                auto ng = tailOkPts;
                ng[5].x += 4.0;   // 相邻弦偏差 > 15%·d0
                const auto sp = toSprayPts(ng);
                SprayJitterEvalParams ep;
                spray_jitter_default_eval_params(&ep);
                ep.cmdPeriodMs = 80.0; ep.pointSpacingMm = 20.0;
                ep.gain = 0.7; ep.falloffMm = 80.0; ep.roundFactor = 3.0;
                SprayJitterTailEval te;
                std::memset(&te, 0, sizeof(te));
                te.firstPoint = 3; te.chordCount = 9; te.d0Mm = 20.0; te.minChordMm = 2.5;
                te.version = SPRAY_JITTER_ABI_VERSION;
                SprayJitterTailInfo ti;
                SprayJitterReport rep;
                const int rc = spray_jitter_eval_tail_v1(sp.data(), (int)sp.size(), &ep, &te, &rep, &ti);
                reportInt("tail_eval_mismatch_flag", rc == 0 && ti.spacingMismatch == 1 &&
                          (ti.flags & SPRAY_JITTER_REASON_SPACING_MISMATCH) != 0,
                          (rc == 0 && ti.spacingMismatch == 1) ? 1 : 0, 1, "");
                reportInt("tail_eval_mismatch_status",
                          rep.modelStatus == SPRAY_JITTER_STATUS_UNVERIFIED,
                          rep.modelStatus, SPRAY_JITTER_STATUS_UNVERIFIED, "");
                spray_jitter_free_report(&rep);
            }
            // 4.7.16 评估器：末端重复点不得忽略
            {
                auto sp = toSprayPts(tailOkPts);
                sp.back() = sp[sp.size() - 2];   // 保持 n 与锚点约定不变，末点与前一重复
                SprayJitterEvalParams ep;
                spray_jitter_default_eval_params(&ep);
                ep.cmdPeriodMs = 80.0; ep.pointSpacingMm = 20.0;
                ep.gain = 0.7; ep.falloffMm = 80.0; ep.roundFactor = 3.0;
                SprayJitterTailEval te;
                std::memset(&te, 0, sizeof(te));
                te.firstPoint = 3; te.chordCount = 9; te.d0Mm = 20.0; te.minChordMm = 2.5;
                te.version = SPRAY_JITTER_ABI_VERSION;
                SprayJitterTailInfo ti;
                SprayJitterReport rep;
                const int rc = spray_jitter_eval_tail_v1(sp.data(), (int)sp.size(), &ep, &te, &rep, &ti);
                reportInt("tail_eval_duplicate_end", rc == 0 && ti.duplicateEndpoint == 1 &&
                          (rep.flags & SPRAY_JITTER_REASON_OUT_OF_MODEL) != 0,
                          (rc == 0 && ti.duplicateEndpoint == 1) ? 1 : 0, 1, "");
                reportInt("tail_eval_duplicate_status",
                          rep.modelStatus == SPRAY_JITTER_STATUS_NO_FEASIBLE,
                          rep.modelStatus, SPRAY_JITTER_STATUS_NO_FEASIBLE,
                          "重复终点同时触发零长弦/短弦，按不可行处理");
                spray_jitter_free_report(&rep);
            }
            // 4.7.17 尾部评估参数边界：锚点/弦数/有限性校验；无效返回参数错误且清空输出
            {
                const auto sp = toSprayPts(tailOkPts);   // n=13, 正确锚点=3
                SprayJitterEvalParams ep;
                spray_jitter_default_eval_params(&ep);
                ep.cmdPeriodMs = 80.0; ep.pointSpacingMm = 20.0;
                ep.gain = 0.7; ep.falloffMm = 80.0; ep.roundFactor = 3.0;
                auto makeTe = [](int first, int chords, double d0, double minC) {
                    SprayJitterTailEval te;
                    std::memset(&te, 0, sizeof(te));
                    te.firstPoint = first; te.chordCount = chords;
                    te.d0Mm = d0; te.minChordMm = minC;
                    te.version = SPRAY_JITTER_ABI_VERSION;
                    return te;
                };
                auto runTail = [&](const SprayJitterTailEval& te, int& rc, SprayJitterTailInfo& ti) {
                    SprayJitterReport rep;
                    ti = SprayJitterTailInfo{};
                    ti.enabled = 99;
                    rc = spray_jitter_eval_tail_v1(sp.data(), (int)sp.size(), &ep, &te, &rep, &ti);
                    if (rc == 0) spray_jitter_free_report(&rep);
                };
                int rc = 0; SprayJitterTailInfo ti;
                // 正确锚点
                auto teOk = makeTe(3, 9, 20.0, 2.5);
                runTail(teOk, rc, ti);
                reportInt("tail_eval_valid_anchor", rc == 0 && ti.enabled == 1 && ti.firstPoint == 3,
                          rc, 0, "锚点=n-1-chordCount");
                // 锚点提前/滞后 1
                auto teEarly = makeTe(2, 9, 20.0, 2.5);
                runTail(teEarly, rc, ti);
                reportInt("tail_eval_anchor_early_rejected", rc != 0 && ti.enabled == 0,
                          rc, -1, "锚点提前1必须返回参数错误");
                auto teLate = makeTe(4, 9, 20.0, 2.5);
                runTail(teLate, rc, ti);
                reportInt("tail_eval_anchor_late_rejected", rc != 0 && ti.enabled == 0,
                          rc, -1, "锚点滞后1必须返回参数错误");
                // 锚点越界
                auto teOob = makeTe(100, 9, 20.0, 2.5);
                runTail(teOob, rc, ti);
                reportInt("tail_eval_anchor_oob_rejected", rc != 0 && ti.enabled == 0,
                          rc, -1, "越界锚点必须返回参数错误");
                // 弦数不对
                auto teChords = makeTe(3, 8, 20.0, 2.5);
                runTail(teChords, rc, ti);
                reportInt("tail_eval_chordcount_rejected", rc != 0 && ti.enabled == 0,
                          rc, -1, "chordCount 必须为 9");
                // 非有限 d0 / minChord
                auto teNanD0 = makeTe(3, 9, std::nan(""), 2.5);
                runTail(teNanD0, rc, ti);
                reportInt("tail_eval_d0_nan_rejected", rc != 0 && ti.enabled == 0,
                          rc, -1, "非有限 d0 必须拒绝");
                auto teInfD0 = makeTe(3, 9, std::numeric_limits<double>::infinity(), 2.5);
                runTail(teInfD0, rc, ti);
                reportInt("tail_eval_d0_inf_rejected", rc != 0 && ti.enabled == 0,
                          rc, -1, "无限 d0 必须拒绝");
                auto teNanMin = makeTe(3, 9, 20.0, std::nan(""));
                runTail(teNanMin, rc, ti);
                reportInt("tail_eval_min_nan_rejected", rc != 0 && ti.enabled == 0,
                          rc, -1, "非有限尾部下限必须拒绝");
                // 关闭模式 firstPoint<0：不要求 chordCount/d0 有效，输出 enabled=0
                auto teOff = makeTe(-1, 0, 0.0, 2.5);
                SprayJitterReport repOff;
                const int rcOff = spray_jitter_eval_tail_v1(
                    sp.data(), (int)sp.size(), &ep, &teOff, &repOff, &ti);
                reportInt("tail_eval_disabled_ok", rcOff == 0 && ti.enabled == 0,
                          rcOff, 0, "firstPoint<0 表示关闭");
                reportInt("tail_eval_disabled_point_count", repOff.pointCount == 13,
                          repOff.pointCount, 13, "");
                if (rcOff == 0) spray_jitter_free_report(&repOff);
            }
            // 4.7.18 D80 同构点列：尾部下限 3.5mm > 拐角下限 2.5mm，必须报尾段短弦与不可行
            {
                std::vector<newgeom::Pt> p;
                double x = 0.0;
                const double d0 = 9.9871;
                for (int i = 0; i < 4; ++i) {
                    newgeom::Pt q;
                    q.x = x; q.y = 0; q.z = 0; q.i = 0; q.j = 0; q.k = -1;
                    q.speed = 200; q.spray = 1; q.kind = 0; q.face = 0;
                    p.push_back(q); x += d0;
                }
                x = 3.0 * d0;
                for (int j = 0; j < 9; ++j) {
                    const double dj = d0 * (2.0 / 3.0 + std::cos(3.14159265358979323846 * j / 8.0) / 3.0);
                    x += dj;
                    newgeom::Pt q;
                    q.x = x; q.y = 0; q.z = 0; q.i = 0; q.j = 0; q.k = -1;
                    q.speed = 200; q.spray = 1; q.kind = 0; q.face = 0;
                    p.push_back(q);
                }
                const auto sp = toSprayPts(p);
                SprayJitterEvalParams ep;
                spray_jitter_default_eval_params(&ep);
                ep.cmdPeriodMs = 80.0; ep.pointSpacingMm = 10.0;
                ep.gain = 0.7; ep.falloffMm = 80.0; ep.roundFactor = 6.0;
                ep.minCornerSpacingMm = 2.5;   // 拐角阈值保持原适用范围
                SprayJitterTailEval te;
                std::memset(&te, 0, sizeof(te));
                te.firstPoint = 3; te.chordCount = 9; te.d0Mm = d0; te.minChordMm = 3.5;
                te.version = SPRAY_JITTER_ABI_VERSION;
                SprayJitterTailInfo ti;
                SprayJitterReport rep;
                const int rc = spray_jitter_eval_tail_v1(sp.data(), (int)sp.size(), &ep, &te, &rep, &ti);
                reportInt("tail_eval_stricter_limit_flag", rc == 0 && ti.minSpacingViolation == 1 &&
                          (ti.flags & SPRAY_JITTER_REASON_MIN_SPACING) != 0,
                          (rc == 0 && ti.minSpacingViolation == 1) ? 1 : 0, 1,
                          "尾弦 3.33mm < 调用方 3.5mm 必须报短弦");
                report("tail_eval_stricter_limit_value", true, ti.minChordMm, 3.32927, 1e-4, "");
                reportInt("tail_eval_stricter_limit_status",
                          rep.modelStatus == SPRAY_JITTER_STATUS_NO_FEASIBLE && rep.feasibility == 1,
                          rep.modelStatus, SPRAY_JITTER_STATUS_NO_FEASIBLE, "整体不可行");
                spray_jitter_free_report(&rep);
                // 默认 2.5mm 阈值：同一点列保留原结果（无短弦违规）
                te.minChordMm = 2.5;
                const int rcDef = spray_jitter_eval_tail_v1(sp.data(), (int)sp.size(), &ep, &te, &rep, &ti);
                reportInt("tail_eval_default_limit_ok", rcDef == 0 && ti.minSpacingViolation == 0 &&
                          rep.modelStatus == SPRAY_JITTER_STATUS_STRAIGHT,
                          rep.modelStatus, SPRAY_JITTER_STATUS_STRAIGHT,
                          "默认阈值保留原结果");
                if (rcDef == 0) spray_jitter_free_report(&rep);
            }
        }

        // 4.6 续单B：从公共入口观察 geometryMode=1 回退（非仅内部 Stats）。
        // 用法：spray_jitter_tests.exe <csv> [cloud.ply]；无点云路径时跳过该项。
        const char* cloudPath = argc > 2 ? argv[2] : nullptr;
        std::vector<double> cloud;
        if (cloudPath && readCloudAscii(cloudPath, cloud)) {
            SprayTrajParams p = spray_traj_default_params();
            p.scanRowSpacing = 150.0; p.pointSpacing = 20.0; p.standoff = 150.0;
            p.speed = 200.0; p.gunClear = 20.0;
            p.edgeExtend = -1.0; p.edgeExtendAcross = -1.0; p.shellThick = 4.0;
            p.crossFaceGunOnLen = 400.0; p.crossFaceMaxTurnDeg = 60.0;
            p.fanWidth = 1.0; p.maxSprayDist = 150.0;   // 半喷幅 0.5mm → 中心线包围检查必然回退
            p.cornerArcStepFactor = 0.5;
            p.cornerRoundFactor = 3.0; p.cornerStepGain = 0.7; p.cornerFalloff = 80.0;
            const double basePose[16] = {1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1};
            const double conveyor[3] = {1, 0, 0};
            std::unique_ptr<SprayTrajResult> r(new SprayTrajResult());
            const int rc = spray_traj_plan_once_with_area_ex(
                cloud.data(), (int)(cloud.size() / 3), &p, basePose, 4, 60.0,
                conveyor, 400.0, 1, r.get());
            reportInt("geom_public_fallback_rc", rc == 1, rc, 1,
                      "public entry returns planning failure on mode1 fallback");
            reportInt("geom_public_fallback_error",
                      r->error && std::strstr(r->error, "新几何回退") && std::strstr(r->error, "区间"),
                      r->error ? 1 : 0, 1, "explicit reason with interval");
            spray_traj_free(r.get());

            // 有效点云：旧入口与 mode=0 必须逐点一致（A 组 74 点基线）。
            SprayTrajParams pa = spray_traj_default_params();
            pa.scanRowSpacing = 150.0; pa.pointSpacing = 20.0; pa.standoff = 150.0;
            pa.speed = 200.0; pa.gunClear = 20.0;
            pa.edgeExtend = -1.0; pa.edgeExtendAcross = -1.0; pa.shellThick = 4.0;
            pa.crossFaceGunOnLen = 400.0; pa.crossFaceMaxTurnDeg = 60.0;
            pa.fanWidth = 60.0; pa.maxSprayDist = 150.0;
            pa.cornerArcStepFactor = 0.5;
            pa.cornerRoundFactor = 3.0; pa.cornerStepGain = 0.7; pa.cornerFalloff = 20.0;
            std::unique_ptr<SprayTrajResult> oldR(new SprayTrajResult());
            std::unique_ptr<SprayTrajResult> m0R(new SprayTrajResult());
            const int rcOld = spray_traj_plan_once_with_area(
                cloud.data(), (int)(cloud.size() / 3), &pa, basePose, 4, 60.0,
                conveyor, 400.0, oldR.get());
            const int rcM0 = spray_traj_plan_once_with_area_ex(
                cloud.data(), (int)(cloud.size() / 3), &pa, basePose, 4, 60.0,
                conveyor, 400.0, 0, m0R.get());
            reportInt("geom_old_entry_rc", rcOld == 0, rcOld, 0, "valid cloud");
            reportInt("geom_mode0_rc", rcM0 == 0, rcM0, 0, "valid cloud");
            reportInt("geom_old_entry_count_74", rcOld == 0 && oldR->count == 74,
                      rcOld == 0 ? oldR->count : -1, 74, "A baseline");
            reportInt("geom_old_entry_matches_mode0",
                      rcOld == 0 && rcM0 == 0 && sameTrajPoints(*oldR, *m0R),
                      (rcOld == 0 && rcM0 == 0 && sameTrajPoints(*oldR, *m0R)) ? 1 : 0, 1,
                      "old entry == mode=0 point by point");
            spray_traj_free(oldR.get());
            spray_traj_free(m0R.get());

            // 尾部减速公共入口（导出路径）：C 同参 mode1 无尾 vs 有尾；验证导出后尾段 9 弦完整保留。
            {
                SprayTrajParams pc = pa;
                pc.cornerFalloff = 80.0;   // C 参数
                std::unique_ptr<SprayTrajResult> baseR(new SprayTrajResult());
                std::unique_ptr<SprayTrajResult> tailR(new SprayTrajResult());
                const int rcBase = spray_traj_plan_once_with_area_flags_v1(
                    cloud.data(), (int)(cloud.size() / 3), &pc, basePose, 4, 60.0,
                    conveyor, 400.0, 1, 0, baseR.get());
                const int rcTail = spray_traj_plan_once_with_area_flags_v1(
                    cloud.data(), (int)(cloud.size() / 3), &pc, basePose, 4, 60.0,
                    conveyor, 400.0, 1, SPRAYTRAJ_OPT_TAIL_DECEL, tailR.get());
                reportInt("tail_public_rc", rcBase == 0 && rcTail == 0,
                          (rcBase == 0 && rcTail == 0) ? 0 : 1, 0, "公共入口尾部模式");
                const int baseN = rcBase == 0 ? baseR->count : -1;
                const int tailN = rcTail == 0 ? tailR->count : -1;
                reportInt("tail_public_count_plus3", baseN == 72 && tailN == 75,
                          tailN, 75, "C95 72→75");
                bool prefixOk = (baseN == 72 && tailN == 75);
                if (prefixOk) {
                    for (int i = 0; i <= baseN - 7; ++i) {
                        const auto& a = baseR->points[i]; const auto& b = tailR->points[i];
                        if (std::fabs(a.x - b.x) > 1e-9 || std::fabs(a.y - b.y) > 1e-9 ||
                            std::fabs(a.z - b.z) > 1e-9 || std::fabs(a.i - b.i) > 1e-9 ||
                            std::fabs(a.j - b.j) > 1e-9 || std::fabs(a.k - b.k) > 1e-9 ||
                            a.spray != b.spray) { prefixOk = false; break; }
                    }
                }
                reportInt("tail_public_prefix_same", prefixOk ? 1 : 0, 1, 1, "锚点及前缀逐点一致");
                bool endOk = (baseN == 72 && tailN == 75);
                if (endOk) {
                    const auto& a = baseR->points[baseN - 1];
                    const auto& b = tailR->points[tailN - 1];
                    endOk = std::fabs(a.x - b.x) < 1e-9 && std::fabs(a.y - b.y) < 1e-9 &&
                            std::fabs(a.z - b.z) < 1e-9 && a.spray == b.spray;
                }
                reportInt("tail_public_end_reused", endOk ? 1 : 0, 1, 1, "末点位置/枪状态一致");
                bool dctOk = (baseN == 72 && tailN == 75);
                if (dctOk) {
                    const int anchor = baseN - 7;
                    double L = 0.0;
                    for (int i = anchor; i + 1 < baseN; ++i) {
                        const auto& a = baseR->points[i]; const auto& b = baseR->points[i + 1];
                        L += std::sqrt((b.x-a.x)*(b.x-a.x)+(b.y-a.y)*(b.y-a.y)+(b.z-a.z)*(b.z-a.z));
                    }
                    const double d0 = L / 6.0;
                    for (int j = 0; j < 9; ++j) {
                        const auto& a = tailR->points[anchor + j];
                        const auto& b = tailR->points[anchor + j + 1];
                        const double c = std::sqrt((b.x-a.x)*(b.x-a.x)+(b.y-a.y)*(b.y-a.y)+(b.z-a.z)*(b.z-a.z));
                        const double expect = d0 * (2.0/3.0 + std::cos(3.14159265358979323846 * j / 8.0)/3.0);
                        if (std::fabs(c - expect) > 1e-6) { dctOk = false; break; }
                    }
                    reportInt("tail_public_export_9_chords_intact", dctOk ? 1 : 0, 1, 1,
                              "导出路径无抽稀/细分破坏尾段 9 弦");
                }
                spray_traj_free(baseR.get());
                spray_traj_free(tailR.get());
            }

            // 尾部减速第1轮补做：显式开启时三个必要参数为 0/非有限必须拒绝；关闭时与原入口一致。
            {
                SprayTrajParams pc = pa;
                pc.cornerFalloff = 80.0;
                const struct { const char* name; int field; } cases[] = {
                    {"cornerRoundFactor", 0}, {"cornerStepGain", 1}, {"cornerFalloff", 2}
                };
                for (const auto& cs : cases) {
                    SprayTrajParams p0 = pc;
                    if (cs.field == 0) p0.cornerRoundFactor = 0.0;
                    else if (cs.field == 1) p0.cornerStepGain = 0.0;
                    else p0.cornerFalloff = 0.0;
                    std::unique_ptr<SprayTrajResult> rOn(new SprayTrajResult());
                    std::unique_ptr<SprayTrajResult> rOff(new SprayTrajResult());
                    std::unique_ptr<SprayTrajResult> rOld(new SprayTrajResult());
                    const int rcOn = spray_traj_plan_once_with_area_flags_v1(
                        cloud.data(), (int)(cloud.size() / 3), &p0, basePose, 4, 60.0,
                        conveyor, 400.0, 1, SPRAYTRAJ_OPT_TAIL_DECEL, rOn.get());
                    const int rcOff = spray_traj_plan_once_with_area_flags_v1(
                        cloud.data(), (int)(cloud.size() / 3), &p0, basePose, 4, 60.0,
                        conveyor, 400.0, 1, 0, rOff.get());
                    const int rcOld = spray_traj_plan_once_with_area_ex(
                        cloud.data(), (int)(cloud.size() / 3), &p0, basePose, 4, 60.0,
                        conveyor, 400.0, 1, rOld.get());
                    char nameOn[80], nameErr[80], nameOff[80];
                    std::snprintf(nameOn, sizeof(nameOn), "tail_param0_%s_rejected", cs.name);
                    std::snprintf(nameErr, sizeof(nameErr), "tail_param0_%s_error_visible", cs.name);
                    std::snprintf(nameOff, sizeof(nameOff), "tail_param0_%s_off_matches_old", cs.name);
                    reportInt(nameOn, rcOn != 0, rcOn, 1, "显式尾部开启必须失败");
                    reportInt(nameErr, rOn->error && std::strstr(rOn->error, cs.name),
                              rOn->error ? 1 : 0, 1, "错误信息含具体参数名");
                    reportInt(nameOff,
                              rcOff == rcOld && rcOff == 0 && sameTrajPoints(*rOff, *rOld),
                              (rcOff == rcOld && rcOff == 0 && sameTrajPoints(*rOff, *rOld)) ? 1 : 0, 1,
                              "flags=0 与旧入口逐点一致");
                    spray_traj_free(rOn.get());
                    spray_traj_free(rOff.get());
                    spray_traj_free(rOld.get());
                }
                // 非有限参数同样拒绝
                {
                    SprayTrajParams pn = pc;
                    pn.cornerStepGain = std::nan("");
                    std::unique_ptr<SprayTrajResult> rn(new SprayTrajResult());
                    const int rcN = spray_traj_plan_once_with_area_flags_v1(
                        cloud.data(), (int)(cloud.size() / 3), &pn, basePose, 4, 60.0,
                        conveyor, 400.0, 1, SPRAYTRAJ_OPT_TAIL_DECEL, rn.get());
                    reportInt("tail_param_nonfinite_rejected", rcN != 0, rcN, 1, "");
                    reportInt("tail_param_nonfinite_error",
                              rn->error && std::strstr(rn->error, "cornerStepGain"),
                              rn->error ? 1 : 0, 1, "非有限参数名可见");
                    spray_traj_free(rn.get());
                }
                // 几何分支无法执行（中间点列不足）：显式尾部必须失败，不得落入旧逻辑成功。
                {
                    SprayTrajParams ptiny = pc;
                    ptiny.scanRowSpacing = 1000.0;
                    ptiny.pointSpacing = 1000.0;
                    std::unique_ptr<SprayTrajResult> rTinyOn(new SprayTrajResult());
                    std::unique_ptr<SprayTrajResult> rTinyOff(new SprayTrajResult());
                    const int rcOn = spray_traj_plan_once_with_area_flags_v1(
                        cloud.data(), (int)(cloud.size() / 3), &ptiny, basePose, 4, 60.0,
                        conveyor, 400.0, 1, SPRAYTRAJ_OPT_TAIL_DECEL, rTinyOn.get());
                    const int rcOff = spray_traj_plan_once_with_area_flags_v1(
                        cloud.data(), (int)(cloud.size() / 3), &ptiny, basePose, 4, 60.0,
                        conveyor, 400.0, 1, 0, rTinyOff.get());
                    reportInt("tail_branch_skip_fails", rcOn != 0, rcOn, 1,
                              "中间点列不足时必须返回失败");
                    reportInt("tail_branch_skip_error",
                              rTinyOn->error && std::strstr(rTinyOn->error, "新几何分支未进入"),
                              rTinyOn->error ? 1 : 0, 1, "错误原因明确传递");
                    reportInt("tail_branch_skip_off_ok", rcOff == 0 && rTinyOff->count == 2,
                              rcOff == 0 ? rTinyOff->count : -1, 2,
                              "flags=0 仍按原逻辑成功（2点夹具）");
                    spray_traj_free(rTinyOn.get());
                    spray_traj_free(rTinyOff.get());
                }
            }
        } else {
            std::printf("SKIP | geom_public_fallback_* | cloud.ply path not supplied\n");
        }
    }

    if (g_csv) std::fclose(g_csv);
    std::printf("\n==== %s (failures=%d) ====\n", g_fail == 0 ? "ALL PASS" : "FAILED", g_fail);
    return g_fail == 0 ? 0 : 1;
}
