// jitter_eval.cpp —— 轨迹抖动规律评估实现（接口说明见 jitter_eval.h）
//
// 口径来源：docs/轨迹抖动总规律与传送带测试手册-20261221.md（§2 / §2.7）
//   · 主公式与系数：a_p99 = 17 + 0.150·x1 + 0.1025·x2，a_rms = 6 + 0.040·x1 + 0.0425·x2
//   · 单拐角 cos² 包络：f_eff = min(f, 可用连接段/2)
//   · 重叠平滑合并包络：a_p99 判据 f_eff = 0.70·f；
//       a_rms 诊断 e>=0.8 用 0.85·f，e≈0.55 用 0.70·f；其它 e 标未验证。
//   · 周期上限 130ms；拐角最小点距 2.5mm；工程目标 80，验收线 90。
//
// 评估全部以**最终点序列**为准：
//   · 有效半径 R_eff 由拐角圆弧点云拟合圆（Kasa）得到，失败时回退 弧长/转角；
//   · 有效加密深度 e_eff = gain · wAngle（角度加权）；
//   · 实际最小点距由最终点序列量出，并与包络预期逐段比对（重采样/余段/后续修正）。
#include "jitter_eval.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg = kPi / 180.0;
// 合并 U 弯的保守证据边界：累计转角达到 150° 即标待实测。
// 当前 ABI 没有“合并 U 弯元数据”字段，不能从 report 结构体取；若以后新增元数据，
// 应在 Corner 构造处优先采用元数据，再回退到该累计转角口径。
constexpr double kUTurnUnverifiedDeg = 150.0;

struct V3 { double x, y, z; };
inline V3 sub(const V3& a, const V3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline double dot(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 cross(const V3& a, const V3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double len(const V3& a) { return std::sqrt(dot(a, a)); }
inline V3 norm(const V3& a) {
    const double l = len(a);
    return l > 1e-12 ? V3{a.x / l, a.y / l, a.z / l} : V3{0, 0, 0};
}
inline double clampd(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }

inline V3 posOf(const SprayTrajPoint& p) { return {p.x, p.y, p.z}; }
inline V3 axisOf(const SprayTrajPoint& p) { return norm({p.i, p.j, p.k}); }

inline bool sameProcess(const SprayTrajPoint& a, const SprayTrajPoint& b) {
    return a.spray == b.spray && a.speed == b.speed;
}

// 主公式。R<=0 表示直线：x1=0；e=0 或 f<=0 时纵向项 x2=0。
void predictCore(double R, double e, double f, double d, double T,
                 double& v, double& x1, double& x2, double& p99, double& rms) {
    v = 1000.0 * d / T;
    const double vc = (1.0 - e) * v;
    x1 = R > 1e-12 ? vc * vc / R : 0.0;
    x2 = (f > 1e-12 && e > 0.0) ? v * v * (2.0 * e - e * e) / f : 0.0;
    p99 = 17.0 + 0.150 * x1 + 0.1025 * x2;
    rms = 6.0 + 0.040 * x1 + 0.0425 * x2;
}

double requiredPeriodCore(double R, double e, double f, double d, double targetP99) {
    double A = 0.0;
    if (R > 1e-12) A += 0.150 * (1.0 - e) * (1.0 - e) / R;
    if (f > 1e-12 && e > 0.0) A += 0.1025 * (2.0 * e - e * e) / f;
    if (A <= 1e-15) return 0.0;
    const double thr = targetP99 - 17.0;
    if (thr <= 0.0) return std::numeric_limits<double>::infinity();
    return 1000.0 * d * std::sqrt(A / thr);
}

// 3x3 对称矩阵 Jacobi 特征分解（A 被原地破坏，V 为列特征向量）
void jacobi3(double A[3][3], double V[3][3], double d[3]) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) V[i][j] = (i == j) ? 1.0 : 0.0;
    for (int iter = 0; iter < 60; ++iter) {
        int p = 0, q = 1;
        double maxOff = std::fabs(A[0][1]);
        if (std::fabs(A[0][2]) > maxOff) { maxOff = std::fabs(A[0][2]); p = 0; q = 2; }
        if (std::fabs(A[1][2]) > maxOff) { maxOff = std::fabs(A[1][2]); p = 1; q = 2; }
        if (maxOff < 1e-15) break;
        const double tau = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
        const double t = (tau >= 0.0 ? 1.0 : -1.0) /
                         (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;
        const double app = A[p][p], aqq = A[q][q], apq = A[p][q];
        A[p][p] = app - t * apq;
        A[q][q] = aqq + t * apq;
        A[p][q] = A[q][p] = 0.0;
        for (int k = 0; k < 3; ++k) {
            if (k == p || k == q) continue;
            const double akp = A[k][p], akq = A[k][q];
            A[k][p] = A[p][k] = c * akp - s * akq;
            A[k][q] = A[q][k] = s * akp + c * akq;
        }
        for (int k = 0; k < 3; ++k) {
            const double vkp = V[k][p], vkq = V[k][q];
            V[k][p] = c * vkp - s * vkq;
            V[k][q] = s * vkp + c * vkq;
        }
    }
    d[0] = A[0][0]; d[1] = A[1][1]; d[2] = A[2][2];
}

// 平面圆拟合（Kasa，代数最小二乘）。返回 true 成功。
// 同时输出平面法向与最大离面距离（用于平面性判定）。
bool fitCornerCircle(const std::vector<V3>& pts, int lo, int hi,
                     double& outRadius, double& outPlanarity, double& outTurnDeg) {
    const int m = hi - lo + 1;
    if (m < 3) return false;
    V3 c{0, 0, 0};
    for (int i = lo; i <= hi; ++i) { c.x += pts[i].x; c.y += pts[i].y; c.z += pts[i].z; }
    c.x /= m; c.y /= m; c.z /= m;
    double cov[3][3] = {{0}};
    for (int i = lo; i <= hi; ++i) {
        const V3 q = sub(pts[i], c);
        const double v[3] = {q.x, q.y, q.z};
        for (int r = 0; r < 3; ++r)
            for (int s = 0; s < 3; ++s) cov[r][s] += v[r] * v[s];
    }
    double V[3][3], ev[3];
    jacobi3(cov, V, ev);
    int iMin = 0, iMax = 0;
    for (int i = 1; i < 3; ++i) {
        if (ev[i] < ev[iMin]) iMin = i;
        if (ev[i] > ev[iMax]) iMax = i;
    }
    const V3 n{V[0][iMin], V[1][iMin], V[2][iMin]};
    const V3 u{V[0][iMax], V[1][iMax], V[2][iMax]};
    const V3 v = norm(cross(n, u));
    outPlanarity = 0.0;
    double sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
    double sxxx = 0, syyy = 0, sxy2 = 0, sx2y = 0;
    std::vector<double> xs(m), ys(m);
    for (int i = lo; i <= hi; ++i) {
        const V3 q = sub(pts[i], c);
        outPlanarity = std::max(outPlanarity, std::fabs(dot(q, n)));
        const double x = dot(q, u), y = dot(q, v);
        xs[i - lo] = x; ys[i - lo] = y;
        sx += x; sy += y;
        sxx += x * x; sxy += x * y; syy += y * y;
        const double r2 = x * x + y * y;
        sxxx += x * r2; syyy += y * r2;
        sxy2 += x * y * y; sx2y += x * x * y;
    }
    // Kasa：x^2+y^2 = A·x + B·y + C
    const double M[3][3] = {
        {sxx, sxy, sx},
        {sxy, syy, sy},
        {sx,  sy,  (double)m}};
    const double rhs[3] = {sxxx + sxy2, sx2y + syyy, sxx + syy};
    // Cramer
    auto det3 = [](const double a[3][3]) {
        return a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
             - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
             + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    };
    const double D = det3(M);
    if (std::fabs(D) < 1e-12) return false;
    double MA[3][3], MB[3][3], MC[3][3];
    std::memcpy(MA, M, sizeof(M)); std::memcpy(MB, M, sizeof(M)); std::memcpy(MC, M, sizeof(M));
    for (int r = 0; r < 3; ++r) { MA[r][0] = rhs[r]; MB[r][1] = rhs[r]; MC[r][2] = rhs[r]; }
    const double A = det3(MA) / D, B = det3(MB) / D, C = det3(MC) / D;
    const double r2 = C + A * A / 4.0 + B * B / 4.0;
    if (!(r2 > 0.0) || !std::isfinite(r2)) return false;
    outRadius = std::sqrt(r2);
    (void)xs; (void)ys;
    // 合计转角由调用方另行累加；这里只用几何半径。
    (void)outTurnDeg;
    return std::isfinite(outRadius) && outRadius > 1e-6 && outRadius < 1e6;
}

const char* kStatusText[] = {
    "OK", "MARGIN_LOW", "FAIL", "UNVERIFIED", "STRAIGHT", "NO_FEASIBLE"};

} // namespace

extern "C" {

int spray_jitter_abi_version(void) { return SPRAY_JITTER_ABI_VERSION; }

void spray_jitter_abi_sizes(int* evalParamsSize, int* cornerSize, int* reportSize) {
    if (evalParamsSize) *evalParamsSize = (int)sizeof(SprayJitterEvalParams);
    if (cornerSize)     *cornerSize     = (int)sizeof(SprayJitterCorner);
    if (reportSize)     *reportSize     = (int)sizeof(SprayJitterReport);
}

void spray_jitter_default_eval_params(SprayJitterEvalParams* p) {
    if (!p) return;
    std::memset(p, 0, sizeof(*p));
    p->version = SPRAY_JITTER_ABI_VERSION;
    p->p99Target = 80.0;
    p->p99Accept = 90.0;
    p->maxPeriodMs = 130.0;
    p->minCornerSpacingMm = 2.5;
    p->periodStepMs = 1.0;
    p->axisStepDeg = 3.0;
    p->attitudeTotalDeg = 60.0;
    p->sharpTurnDeg = 30.0;
    p->envelopeTolFrac = 0.15;
}

void spray_jitter_eval_params_from_spray_params(
    const SprayTrajParams* sp, double cmdPeriodMs, SprayJitterEvalParams* p) {
    if (!p) return;
    spray_jitter_default_eval_params(p);
    p->cmdPeriodMs = cmdPeriodMs;
    if (sp) {
        p->pointSpacingMm = sp->pointSpacing;
        p->gain = clampd(sp->cornerStepGain, 0.0, 0.85);
        p->falloffMm = sp->cornerFalloff;
        p->roundFactor = sp->cornerRoundFactor;
    }
}

int spray_jitter_predict(
    double radiusEffectiveMm, double gainEffective, double falloffEffectiveMm,
    double straightSpacingMm, double cmdPeriodMs,
    double* outP99, double* outRms, double* outX1, double* outX2) {
    if (!(straightSpacingMm > 0.0) || !(cmdPeriodMs > 0.0) ||
        !std::isfinite(straightSpacingMm) || !std::isfinite(cmdPeriodMs)) return -1;
    if (!std::isfinite(radiusEffectiveMm) || !std::isfinite(gainEffective) ||
        !std::isfinite(falloffEffectiveMm)) return -1;
    double v, x1, x2, p99, rms;
    predictCore(radiusEffectiveMm, gainEffective, falloffEffectiveMm,
                straightSpacingMm, cmdPeriodMs, v, x1, x2, p99, rms);
    if (outP99) *outP99 = p99;
    if (outRms) *outRms = rms;
    if (outX1)  *outX1 = x1;
    if (outX2)  *outX2 = x2;
    return 0;
}

double spray_jitter_required_period(
    double radiusEffectiveMm, double gainEffective, double falloffEffectiveMm,
    double straightSpacingMm, double targetP99) {
    if (!(straightSpacingMm > 0.0) || !std::isfinite(straightSpacingMm) ||
        !std::isfinite(radiusEffectiveMm) || !std::isfinite(gainEffective) ||
        !std::isfinite(falloffEffectiveMm) || !std::isfinite(targetP99)) return 0.0;
    return requiredPeriodCore(radiusEffectiveMm, gainEffective, falloffEffectiveMm,
                              straightSpacingMm, targetP99);
}

double spray_jitter_round_period(double requiredMs, double periodStepMs) {
    if (!std::isfinite(requiredMs) || requiredMs <= 0.0) return 0.0;
    if (!std::isfinite(periodStepMs) || periodStepMs <= 0.0) periodStepMs = 1.0;
    return std::ceil(requiredMs / periodStepMs - 1e-9) * periodStepMs;
}

// ---------------------------------------------------------------------------
// 评估
// ---------------------------------------------------------------------------
struct TailCfg {
    int firstPoint = -1;
    int chordCount = 0;
    double d0Mm = 0.0;
    double minChordMm = 2.5;
    bool enabled() const { return firstPoint >= 0 && chordCount > 0 && d0Mm > 0.0; }
};

static int eval_impl(const SprayTrajPoint* pts, int n,
                     const SprayJitterEvalParams* epIn,
                     const TailCfg* tailCfg, SprayJitterTailInfo* tailOut,
                     SprayJitterReport* out) {
    if (!out) return -1;
    std::memset(out, 0, sizeof(*out));
    if (tailOut) {
        std::memset(tailOut, 0, sizeof(*tailOut));
        tailOut->version = SPRAY_JITTER_ABI_VERSION;
    }
    out->version = SPRAY_JITTER_ABI_VERSION;
    out->worstCorner = -1;
    out->worstCenterPoint = -1;
    out->conflictCorner = -1;
    if (!pts || n < 2 || !epIn) return -1;
    if (epIn->version != SPRAY_JITTER_ABI_VERSION) return -1;

    SprayJitterEvalParams ep = *epIn;
    if (!(ep.cmdPeriodMs > 0.0) || !(ep.pointSpacingMm > 0.0) ||
        !std::isfinite(ep.cmdPeriodMs) || !std::isfinite(ep.pointSpacingMm)) return -1;
    if (ep.p99Target <= 17.0) ep.p99Target = 80.0;
    if (ep.p99Accept <= 0.0) ep.p99Accept = 90.0;
    if (ep.maxPeriodMs <= 0.0) ep.maxPeriodMs = 130.0;
    if (ep.minCornerSpacingMm <= 0.0) ep.minCornerSpacingMm = 2.5;
    if (ep.periodStepMs <= 0.0) ep.periodStepMs = 1.0;
    if (ep.axisStepDeg <= 0.0) ep.axisStepDeg = 3.0;
    if (ep.attitudeTotalDeg <= 0.0) ep.attitudeTotalDeg = 60.0;
    if (ep.sharpTurnDeg <= 0.0) ep.sharpTurnDeg = 30.0;
    if (ep.envelopeTolFrac <= 0.0) ep.envelopeTolFrac = 0.15;
    ep.gain = clampd(ep.gain, 0.0, 0.85);

    const double T = ep.cmdPeriodMs;
    const double d = ep.pointSpacingMm;
    const double gain = ep.gain;
    const double f = ep.falloffMm > 0.0 ? ep.falloffMm : 0.0;

    // ---- 几何量 ----
    std::vector<double> s((size_t)n, 0.0);
    std::vector<double> seg((size_t)n - 1, 0.0);
    std::vector<double> turn((size_t)n, 0.0);
    std::vector<double> axisStep((size_t)n - 1, 0.0);
    std::vector<V3> P((size_t)n), AX((size_t)n);
    // 数据完整性（最终点序列）：非有限坐标/姿态/速度、零长段、零枪轴。
    int dataIssuePoint = -1;
    double dataIssueArc = 0.0;
    for (int i = 0; i < n; ++i) {
        const SprayTrajPoint& q = pts[i];
        const double rawAxisLen = std::sqrt(q.i * q.i + q.j * q.j + q.k * q.k);
        const bool bad = !std::isfinite(q.x) || !std::isfinite(q.y) || !std::isfinite(q.z) ||
                         !std::isfinite(q.i) || !std::isfinite(q.j) || !std::isfinite(q.k) ||
                         !std::isfinite(q.speed) || !(q.speed > 0.0) ||
                         !std::isfinite(rawAxisLen) || rawAxisLen < 1e-9;
        if (bad && dataIssuePoint < 0) {
            dataIssuePoint = i;
            dataIssueArc = i < n ? s[i] : 0.0;
        }
        P[i] = posOf(q);
        AX[i] = axisOf(q);
    }
    for (int i = 0; i < n - 1; ++i) {
        seg[i] = len(sub(P[i + 1], P[i]));
        if (!std::isfinite(seg[i])) seg[i] = 0.0;
        if (seg[i] < 1e-9 && dataIssuePoint < 0) {
            dataIssuePoint = i;
            dataIssueArc = s[i];
        }
        s[i + 1] = s[i] + seg[i];
        const double c = clampd(dot(AX[i], AX[i + 1]), -1.0, 1.0);
        axisStep[i] = std::acos(c) / kDeg;
        if (!std::isfinite(axisStep[i])) axisStep[i] = 0.0;
    }
    for (int i = 1; i < n - 1; ++i) {
        const V3 u = norm(sub(P[i], P[i - 1]));
        const V3 v = norm(sub(P[i + 1], P[i]));
        if (len(u) < 1e-9 || len(v) < 1e-9) { turn[i] = 0.0; continue; }
        turn[i] = std::acos(clampd(dot(u, v), -1.0, 1.0)) / kDeg;
    }
    const double totalLength = s[n - 1];

    const bool tailOn = tailCfg && tailCfg->enabled();
    const int tailFirstSeg = tailOn ? std::max(0, std::min(n - 1, tailCfg->firstPoint)) : n;
    auto tailTargetSpacing = [&](int segIdx) -> double {
        if (!tailOn) return d;
        const int j = segIdx - tailCfg->firstPoint;
        if (j < 0 || j >= tailCfg->chordCount) return d;
        const double denom = tailCfg->chordCount > 1 ? (double)(tailCfg->chordCount - 1) : 1.0;
        return tailCfg->d0Mm * (2.0 / 3.0 + std::cos(kPi * (double)j / denom) / 3.0);
    };

    // 实测直段点距：取两端转角都很小的同工艺段，取中位。
    // 尾部减速显式启用时，对照组与试验组都排除显式尾段，沿用同一非尾段口径。
    std::vector<double> straightSamples;
    for (int i = 0; i < n - 1; ++i) {
        if (tailOn && i >= tailFirstSeg) continue;
        const bool flatL = (i == 0) || turn[i] < 2.0;
        const bool flatR = (i + 1 >= n - 1) || turn[i + 1] < 2.0;
        if (flatL && flatR && seg[i] > 1e-6 && seg[i] < 5.0 * d) {
            straightSamples.push_back(seg[i]);
        }
    }
    double measuredStraight = 0.0;
    if (!straightSamples.empty()) {
        std::sort(straightSamples.begin(), straightSamples.end());
        measuredStraight = straightSamples[straightSamples.size() / 2];
    } else {
        measuredStraight = d;
    }

    // ---- 尾部减速专项：显式尾段偏差/短弦/重复终点/工艺边界检查 ----
    struct TailCheck {
        bool enabled = false;
        int firstPoint = -1, lastPoint = -1, chordCount = 0;
        bool minSpacingViol = false, mismatch = false;
        bool duplicateEndpoint = false, processBoundary = false;
        double d0 = 0.0;
        double minChord = std::numeric_limits<double>::infinity();
        double lastChord = 0.0;
        double maxDev = 0.0, maxDevArc = 0.0;
    } tc;
    if (tailOn) {
        tc.enabled = true;
        tc.firstPoint = tailCfg->firstPoint;
        tc.lastPoint = n - 1;
        tc.chordCount = tailCfg->chordCount;
        tc.d0 = tailCfg->d0Mm;
        double prevChord = 0.0;
        bool havePrev = false;
        for (int i = tailCfg->firstPoint; i < n - 1; ++i) {
            const double c = seg[i];
            tc.minChord = std::min(tc.minChord, c);
            tc.lastChord = c;
            // 尾部下限：至少 2.5mm，并满足调用方更严的尾部要求；独立拐角阈值仍只用于拐角。
            const double tailMinLimit = std::max(2.5, tailCfg->minChordMm);
            if (c < tailMinLimit - 1e-9)
                tc.minSpacingViol = true;
            if (i == n - 2 && c < 1e-9) tc.duplicateEndpoint = true;
            if (!sameProcess(pts[i], pts[i + 1])) tc.processBoundary = true;
            const double target = tailTargetSpacing(i);
            if (target > 1e-6) {
                const double dev = std::fabs(c - target) / tailCfg->d0Mm;
                if (dev > tc.maxDev) { tc.maxDev = dev; tc.maxDevArc = 0.5 * (s[i] + s[i + 1]); }
                if (dev > ep.envelopeTolFrac + 1e-12) tc.mismatch = true;
            }
            if (havePrev && !(c < prevChord - 1e-12)) tc.mismatch = true;
            prevChord = c;
            havePrev = true;
        }
        if (!std::isfinite(tc.minChord)) tc.minChord = 0.0;
    }
    auto fillTailOut = [&](int tailFlags) {
        if (!tailOut) return;
        tailOut->enabled = tc.enabled ? 1 : 0;
        tailOut->firstPoint = tc.firstPoint;
        tailOut->lastPoint = tc.lastPoint;
        tailOut->chordCount = tc.chordCount;
        tailOut->flags = tailFlags;
        tailOut->minSpacingViolation = tc.minSpacingViol ? 1 : 0;
        tailOut->spacingMismatch = tc.mismatch ? 1 : 0;
        tailOut->duplicateEndpoint = tc.duplicateEndpoint ? 1 : 0;
        tailOut->processBoundary = tc.processBoundary ? 1 : 0;
        tailOut->d0Mm = tc.d0;
        tailOut->minChordMm = tc.minChord;
        tailOut->lastChordMm = tc.lastChord;
        tailOut->maxDeviation = tc.maxDev;
        tailOut->maxDeviationArcMm = tc.maxDevArc;
    };
    auto tailReasonFlags = [&]() {
        int tf = 0;
        if (tc.mismatch) tf |= SPRAY_JITTER_REASON_SPACING_MISMATCH;
        if (tc.minSpacingViol)
            tf |= SPRAY_JITTER_REASON_MIN_SPACING | SPRAY_JITTER_REASON_NO_FEASIBLE;
        if (tc.processBoundary || tc.duplicateEndpoint) tf |= SPRAY_JITTER_REASON_OUT_OF_MODEL;
        return tf;
    };

    // ---- 转角簇识别（与 spray_traj.cpp 圆角后平滑重采样同口径）----
    struct Corner {
        int a = 0, b = 0;
        double sMid = 0.0, halfwidth = 0.0, totalTurn = 0.0, wAngle = 0.0, eEff = 0.0;
        int centerPoint = 0;
        double R_eff = 0.0, planarity = 0.0;
        bool overlap = false;
        double fEffP99 = 0.0, fEffRms = 0.0;
        bool truncated = false, truncatedProcess = false;
        bool sharp = false, attitude = false, outOfModel = false, overlapUnverified = false;
        bool mismatch = false, minSpacingViol = false, noFeasible = false;
        // WB-003 fix1：该转角簇是否跨工艺边界（开关枪/变速/空移）。
        // 这类弯是真实机械臂运动弯，必须复核，不能因工艺分段被跳过、更不能拿直线基线。
        bool processBoundary = false;
        double minSpacing = 0.0, actualGain = 0.0;
        int worstPoint = -1;
        double axisTurn = 0.0, maxAxisStep = 0.0;
        double p99 = 0.0, rms = 0.0, x1 = 0.0, x2 = 0.0, v = 0.0;
        double requiredT = 0.0, recT = 0.0, recP99 = 0.0, recRms = 0.0;
        int reasons = 0, status = SPRAY_JITTER_STATUS_OK;
        double availHalf = 0.0;
        // 模型证据诊断：累计转角用于保守标记；入出方向夹角仅做区分，不替代累计转角。
        double inOutTurnDeg = 0.0;
        bool uTurnUnverified = false;
    };
    std::vector<Corner> corners;

    const double CLUSTER_MIN = 5.0, CLUSTER_NEAR = 2.0;
    for (int k = 1; k < n - 1;) {
        if (turn[k] < CLUSTER_MIN) { ++k; continue; }
        int a = k, b = k;
        while (a > 1 && turn[a - 1] >= CLUSTER_NEAR) --a;
        while (b + 1 < n - 1 && turn[b + 1] >= CLUSTER_NEAR) ++b;
        k = b + 1;

        // WB-003 fix1 —— 运动连续性 与 喷涂工艺属性 分开判定：
        // 拐角簇按**几何转角**识别，与 spray/speed 无关。机械臂在开关枪/变速/空移
        // 边界处一样要走出这个弯，绝不能因为工艺分段把它整簇丢弃（旧代码 ok=false
        // → continue，使 corners 为空 → 错误地返回 STRAIGHT/17）。
        // 这里只标记"是否跨工艺边界"，仍保留该簇并进入逐拐角复核；跨边界弯由于
        // 加密包络被工艺边界截断，模型不适用 → UNVERIFIED + PROCESS_BOUNDARY 原因位，
        // 从而既不取得直线基线，也不会拿到伪造的可信 P99。
        bool processBoundary = false;
        for (int j = a; j <= b; ++j) {
            if (!sameProcess(pts[a - 1], pts[j]) || !sameProcess(pts[a - 1], pts[j + 1])) {
                processBoundary = true; break;
            }
        }
        double totalTurn = 0.0;
        for (int j = a; j <= b; ++j) totalTurn += turn[j];
        const double wAngle = clampd((totalTurn - 20.0) / (90.0 - 20.0), 0.0, 1.0);
        if (wAngle <= 0.0) continue;
        Corner c;
        c.a = a; c.b = b;
        c.processBoundary = processBoundary;
        {
            const V3 uIn = norm(sub(P[a], P[std::max(0, a - 1)]));
            const V3 vOut = norm(sub(P[std::min(n - 1, b + 1)], P[b]));
            c.inOutTurnDeg = std::acos(clampd(dot(uIn, vOut), -1.0, 1.0)) / kDeg;
            // 用累计转角（而非入出方向夹角）保守判定合并 U 弯；当前 ABI 无显式元数据可用。
            c.uTurnUnverified = (totalTurn >= kUTurnUnverifiedDeg);
        }
        c.sMid = 0.5 * (s[a] + s[b]);
        c.halfwidth = 0.5 * (s[b] - s[a]);
        c.totalTurn = totalTurn;
        c.wAngle = wAngle;
        c.eEff = gain * wAngle;
        c.centerPoint = a;
        double bestD = std::fabs(s[a] - c.sMid);
        for (int j = a; j <= b; ++j) {
            const double dd = std::fabs(s[j] - c.sMid);
            if (dd < bestD) { bestD = dd; c.centerPoint = j; }
        }
        corners.push_back(c);
    }

    // ---- 无拐角：直线 / 无加密 ----
    // 不能直接返回 STRAIGHT：仍须检查最终点序列的数据完整性、姿态突变与周期适用性，
    // 并给出出问题的点/区间（worstCenterPoint / worstCenterArcMm）与原因位。
    if (corners.empty()) {
        const double dEff = (measuredStraight > 1e-6) ? measuredStraight : d;
        double minSp = std::numeric_limits<double>::infinity();
        double maxDevStraight = 0.0;
        int spPoint = -1;
        double spArc = 0.0;
        for (int i = 0; i < n - 1; ++i) {
            if (!sameProcess(pts[i], pts[i + 1])) continue;
            if (seg[i] > 1e-9) minSp = std::min(minSp, seg[i]);
            double dev = 0.0;
            if (tailOn && i >= tailFirstSeg) {
                const double expected = tailTargetSpacing(i);
                if (expected <= 1e-6) continue;
                dev = std::fabs(seg[i] - expected) / tailCfg->d0Mm;
            } else {
                dev = std::fabs(seg[i] - d) / d;
            }
            if (std::isfinite(dev)) {
                maxDevStraight = std::max(maxDevStraight, dev);
                if (dev > ep.envelopeTolFrac && spPoint < 0) {
                    spPoint = i + 1;
                    spArc = 0.5 * (s[i] + s[i + 1]);
                }
            }
        }
        if (!std::isfinite(minSp)) minSp = dEff;
        if (dataIssuePoint >= 0) dataIssueArc = s[std::min(dataIssuePoint, n - 1)];
        const bool spacingMismatch = (maxDevStraight > ep.envelopeTolFrac + 1e-12);

        // 姿态：单段枪轴转角超阈值，或长度 ≤ 2f 的窗口内累计枪轴转角超阈值。
        int attPoint = -1;
        double attArc = 0.0;
        double maxStep = 0.0;
        int maxStepSeg = -1;
        for (int i = 0; i < n - 1; ++i) {
            if (axisStep[i] > maxStep) { maxStep = axisStep[i]; maxStepSeg = i; }
        }
        const double winLen = (f > 0.0) ? 2.0 * f : (totalLength + 1.0);
        double bestWinTurn = 0.0;
        int winStart = -1, winEnd = -1;
        for (int i = 0; i < n - 1; ++i) {
            double sum = 0.0;
            int j = i;
            while (j < n - 1 && (s[j + 1] - s[i]) <= winLen + 1e-9) {
                sum += axisStep[j];
                ++j;
            }
            if (sum > bestWinTurn) { bestWinTurn = sum; winStart = i; winEnd = j - 1; }
        }
        const bool attitudeIssue = (maxStep > ep.axisStepDeg + 1e-9) ||
                                   (bestWinTurn > ep.attitudeTotalDeg + 1e-9);
        if (attitudeIssue) {
            if (maxStep > ep.axisStepDeg + 1e-9 && maxStepSeg >= 0) {
                attPoint = maxStepSeg + 1;            // 突变发生的点
                attArc = s[std::min(attPoint, n - 1)];
            } else if (winStart >= 0 && winEnd >= 0) {
                attPoint = winEnd + 1;
                attArc = 0.5 * (s[winStart] + s[std::min(winEnd + 1, n - 1)]);
            }
        }

        const bool periodConflict = (T > ep.maxPeriodMs + 1e-9);
        const bool minSpacingViol = (minSp < ep.minCornerSpacingMm - 1e-9);
        const bool dataIssue = (dataIssuePoint >= 0);
        int reasons = 0;
        if (dataIssue) reasons |= SPRAY_JITTER_REASON_OUT_OF_MODEL;
        if (attitudeIssue) reasons |= SPRAY_JITTER_REASON_ATTITUDE_DOMINATED;
        if (spacingMismatch) reasons |= SPRAY_JITTER_REASON_SPACING_MISMATCH;
        if (periodConflict)
            reasons |= SPRAY_JITTER_REASON_PERIOD_OVER_MAX | SPRAY_JITTER_REASON_OUT_OF_MODEL |
                       SPRAY_JITTER_REASON_NO_FEASIBLE;
        if (minSpacingViol)
            reasons |= SPRAY_JITTER_REASON_MIN_SPACING | SPRAY_JITTER_REASON_NO_FEASIBLE;
        if (tailOn) {
            if (tc.processBoundary || tc.duplicateEndpoint) reasons |= SPRAY_JITTER_REASON_OUT_OF_MODEL;
            if (tc.mismatch) reasons |= SPRAY_JITTER_REASON_SPACING_MISMATCH;
            if (tc.minSpacingViol)
                reasons |= SPRAY_JITTER_REASON_MIN_SPACING | SPRAY_JITTER_REASON_NO_FEASIBLE;
        }
        const bool conflict = periodConflict || minSpacingViol || (tailOn && tc.minSpacingViol);
        int status = SPRAY_JITTER_STATUS_STRAIGHT;
        if (conflict) status = SPRAY_JITTER_STATUS_NO_FEASIBLE;
        else if (dataIssue || attitudeIssue || spacingMismatch ||
                 (tailOn && (tc.mismatch || tc.processBoundary || tc.duplicateEndpoint)))
            status = SPRAY_JITTER_STATUS_UNVERIFIED;
        if (status == SPRAY_JITTER_STATUS_STRAIGHT) reasons |= SPRAY_JITTER_REASON_STRAIGHT;

        int issuePoint = -1;
        double issueArc = 0.0;
        if (dataIssue) { issuePoint = dataIssuePoint; issueArc = dataIssueArc; }
        else if (attitudeIssue) { issuePoint = attPoint; issueArc = attArc; }
        else if (spacingMismatch) { issuePoint = spPoint; issueArc = spArc; }

        out->cornerCount = 0;
        out->corners = nullptr;
        out->cmdPeriodMs = T;
        out->recommendedPeriodMs = T;   // 直线无拐角：抖动模型不给出更高周期；周期适用性见 flags
        out->worstP99 = 17.0;
        out->worstRms = 6.0;
        out->worstX1 = 0.0;
        out->worstX2 = 0.0;
        out->worstCenterArcMm = issueArc;
        out->straightSpacingMm = dEff;
        out->measuredStraightSpacingMm = measuredStraight;
        out->minSpacingMm = minSp;
        out->totalLengthMm = totalLength;
        out->totalTimeMs = (double)n * T;
        out->spanTimeMs = (double)(n - 1) * T;
        out->recommendedTotalTimeMs = out->totalTimeMs;
        out->speedCostRatio = 1.0;
        out->maxEnvelopeDeviation = maxDevStraight;
        out->modelStatus = status;
        out->feasibility = conflict ? 1 : 0;
        out->conflictCorner = -1;
        out->conflictArcMm = conflict ? issueArc : 0.0;
        out->worstCorner = -1;
        out->worstCenterPoint = issuePoint;
        out->pointCount = n;
        out->unverifiedCount = (status == SPRAY_JITTER_STATUS_UNVERIFIED) ? 1 : 0;
        out->overlapCount = 0;
        out->flags = reasons;
        if (tailOut) fillTailOut(tailOn ? (tailReasonFlags() | (reasons & (SPRAY_JITTER_REASON_MIN_SPACING | SPRAY_JITTER_REASON_SPACING_MISMATCH | SPRAY_JITTER_REASON_OUT_OF_MODEL))) : 0);
        return 0;
    }

    const int nc = (int)corners.size();
    // 有效直段点距：以最终点序列实测直段中位为准（无样本回退输入 d）。
    const double dEff = (measuredStraight > 1e-6) ? measuredStraight : d;

    // 同工艺连续段边界（用于截断判断）
    auto runBounds = [&](int idx, int& lo, int& hi) {
        lo = idx; while (lo > 0 && sameProcess(pts[lo - 1], pts[idx])) --lo;
        hi = idx; while (hi + 1 < n && sameProcess(pts[hi + 1], pts[idx])) ++hi;
    };

    // ---- 逐拐角有效几何 ----
    for (int ci = 0; ci < nc; ++ci) {
        Corner& c = corners[ci];
        // 有效半径：对转角簇圆弧点拟合圆；平面性同时得到。
        double fitR = 0.0, planarity = 0.0, dummyTurn = 0.0;
        bool fitOk = false;
        if (c.b - c.a + 1 >= 3)
            fitOk = fitCornerCircle(P, c.a, c.b, fitR, planarity, dummyTurn);
        if (!fitOk) {
            const double arcLen = s[c.b] - s[c.a];
            const double turnRad = c.totalTurn * kDeg;
            fitR = turnRad > 1e-9 ? arcLen / turnRad : 0.0;
            // 回退时平面性用方向叉积近似
            const V3 u = norm(sub(P[c.a], P[std::max(0, c.a - 1)]));
            const V3 v = norm(sub(P[std::min(n - 1, c.b + 1)], P[c.b]));
            const V3 nn = norm(cross(u, v));
            planarity = 0.0;
            for (int j = std::max(0, c.a - 1); j <= std::min(n - 1, c.b + 1); ++j)
                planarity = std::max(planarity, std::fabs(dot(sub(P[j], P[c.a]), nn)));
        }
        // 平面性：以入/出切线叉积为拐角平面法向，统计簇点离面距离。
        // 注意不能用簇点 PCA 最小特征向量：平滑的单峰离面偏移会被拟合平面“倾斜吸收”
        // （实测 2mm 偏移被吸收到 0.45mm），从而漏判非平面拐角。
        {
            const int i0 = std::max(0, c.a - 1);
            const int i1 = std::min(n - 1, c.b + 1);
            const V3 u = norm(sub(P[c.a], P[i0]));
            const V3 v = norm(sub(P[i1], P[c.b]));
            const V3 nn = cross(u, v);
            const double nl = len(nn);
            if (nl > 0.05) {
                double pl = 0.0;
                for (int j = c.a; j <= c.b; ++j)
                    pl = std::max(pl, std::fabs(dot(sub(P[j], P[c.a]), nn)) / nl);
                planarity = pl;
            }
        }
        // 局部曲率半径：对圆弧上每一点 j，R_j = 平均弦长 / (2·sin(turn_j/2))；
        // 取簇内最小值（最密处弦最短、转角最小，离散误差最小）。簇边缘若混入直线点，
        // 其 turn 很小 → R_j 很大，不会被 min 选中，因此比整体圆拟合更抗边界污染。
        double rLocal = std::numeric_limits<double>::infinity();
        for (int j = c.a; j <= c.b; ++j) {
            if (turn[j] < 0.5) continue;
            const double chord = 0.5 * (seg[j - 1] + seg[j]);
            const double den = 2.0 * std::sin(turn[j] * kDeg * 0.5);
            if (den > 1e-9) {
                const double rj = chord / den;
                if (rj > 1e-6 && rj < rLocal) rLocal = rj;
            }
        }
        if (std::isfinite(rLocal)) fitR = rLocal;
        c.R_eff = fitR;
        c.planarity = planarity;

        // 单顶点尖角判定
        double maxSingleTurn = 0.0;
        for (int j = c.a; j <= c.b; ++j) maxSingleTurn = std::max(maxSingleTurn, turn[j]);
        c.sharp = (maxSingleTurn > ep.sharpTurnDeg) || (c.R_eff < 0.5 * d && gain > 0.0);

        // 同工艺段边界
        int lo = 0, hi = n - 1;
        runBounds(c.centerPoint, lo, hi);
        const double distLeft = c.sMid - s[lo];
        const double distRight = s[hi] - c.sMid;

        // 相邻拐角中心（同工艺段内）
        double leftNeighbor = -1.0, rightNeighbor = -1.0;
        for (int cj = 0; cj < nc; ++cj) {
            if (cj == ci) continue;
            if (corners[cj].sMid < c.sMid) leftNeighbor = std::max(leftNeighbor, corners[cj].sMid);
            else rightNeighbor = (rightNeighbor < 0.0) ? corners[cj].sMid
                                                       : std::min(rightNeighbor, corners[cj].sMid);
        }
        double availLeft = distLeft, availRight = distRight;
        if (leftNeighbor >= 0.0) availLeft = std::min(availLeft, 0.5 * (c.sMid - leftNeighbor));
        if (rightNeighbor >= 0.0) availRight = std::min(availRight, 0.5 * (rightNeighbor - c.sMid));
        c.availHalf = std::min(availLeft, availRight);

        // 重叠：与任一其它拐角窗口相交（中心距 < f_i + f_j），且中间无工艺边界。
        c.overlap = false;
        if (f > 0.0) {
            for (int cj = 0; cj < nc; ++cj) {
                if (cj == ci) continue;
                const double dist = std::fabs(corners[cj].sMid - c.sMid);
                if (dist >= 2.0 * f) continue;
                // 中间是否存在工艺边界
                const int i0 = std::min(c.centerPoint, corners[cj].centerPoint);
                const int i1 = std::max(c.centerPoint, corners[cj].centerPoint);
                bool same = true;
                for (int j = i0; j < i1; ++j) {
                    if (!sameProcess(pts[j], pts[i0]) || !sameProcess(pts[j + 1], pts[i0])) {
                        same = false; break;
                    }
                }
                if (same) { c.overlap = true; break; }
            }
        }

        // 有效过渡长度
        if (c.overlap) {
            c.fEffP99 = 0.70 * f;
            if (c.eEff >= 0.8) c.fEffRms = 0.85 * f;
            else if (c.eEff >= 0.50 && c.eEff <= 0.60) c.fEffRms = 0.70 * f;
            else { c.fEffRms = 0.70 * f; c.overlapUnverified = true; }
        } else {
            c.fEffP99 = std::min(f, c.availHalf);
            c.fEffRms = c.fEffP99;
            if (f > c.availHalf + 1e-9) {
                c.truncated = true;
                // 邻拐角中点造成的截断会同时满足 overlap；这里剩下的是工艺边界/端点截断
                c.truncatedProcess = true;
            }
        }
        if (f <= 0.0 && c.eEff > 0.0) c.outOfModel = true;  // e>0 但无过渡长度
        if (c.eEff > 1e-9 && c.fEffP99 <= 1e-9) c.outOfModel = true;
        if (!(c.R_eff > 0.0) || c.R_eff > 20.0 * d + 1e3) c.outOfModel = true;
        if (T > ep.maxPeriodMs + 1e-9) c.outOfModel = true;
        if (c.planarity > 0.75) c.outOfModel = true;  // 非平面拐角，超出模型口径
        if (ep.gain > 0.85 + 1e-9) c.outOfModel = true;

        // 窗口内实际点距 / 姿态
        const double wLo = c.sMid - f, wHi = c.sMid + f;
        c.minSpacing = std::numeric_limits<double>::infinity();
        c.worstPoint = c.centerPoint;
        c.axisTurn = 0.0;
        c.maxAxisStep = 0.0;
        for (int i = 0; i < n - 1; ++i) {
            const double mid = 0.5 * (s[i] + s[i + 1]);
            if (mid < wLo || mid > wHi) continue;
            if (!sameProcess(pts[i], pts[i + 1])) continue;
            if (!sameProcess(pts[i], pts[c.centerPoint])) continue;
            if (seg[i] < c.minSpacing) { c.minSpacing = seg[i]; c.worstPoint = i; }
            c.maxAxisStep = std::max(c.maxAxisStep, axisStep[i]);
            c.axisTurn += axisStep[i];
        }
        if (!std::isfinite(c.minSpacing)) {
            c.minSpacing = measuredStraight;
            c.worstPoint = c.centerPoint;
        }
        c.actualGain = clampd(1.0 - c.minSpacing / dEff, 0.0, 1.0);
        if (c.maxAxisStep > ep.axisStepDeg + 1e-9 || c.axisTurn > ep.attitudeTotalDeg + 1e-9)
            c.attitude = true;
        if (c.minSpacing < ep.minCornerSpacingMm - 1e-9) c.minSpacingViol = true;
        // 有效加密深度：名义角度加权值不超过最终点序列实测达到值（避免实测欠加密时高估深度、低估抖动）
        const double eNominal = c.eEff;
        c.eEff = std::min(eNominal, c.actualGain);
        // 实际点距与预期加密深度明显不符（重采样被净空/边界跳过等）
        if (eNominal > 0.05 && c.actualGain < 0.5 * eNominal) c.mismatch = true;

        // 公式（以最终点序列的有效点距 dEff 与有效加密深度 eEff 计算；RMS 用独立 fEffRms）
        const double R = c.R_eff;
        const double fP = c.fEffP99 > 0.0 ? c.fEffP99 : 0.0;
        double v, x1, x2, p99, rms;
        predictCore(R, c.eEff, fP, dEff, T, v, x1, x2, p99, rms);
        c.v = v; c.x1 = x1; c.x2 = x2; c.p99 = p99;
        {
            double vrms, x1rms, x2rms, p99rms;
            predictCore(R, c.eEff, c.fEffRms, dEff, T, vrms, x1rms, x2rms, p99rms, c.rms);
        }

        // 推荐周期（p99 目标反解）
        c.requiredT = requiredPeriodCore(R, c.eEff, fP, dEff, ep.p99Target);
        double rec = T;
        if (c.requiredT > 0.0 && std::isfinite(c.requiredT))
            rec = std::max(T, spray_jitter_round_period(c.requiredT, ep.periodStepMs));
        c.recT = rec;
        {
            double vr, x1r, x2r, recRmsP99;
            predictCore(R, c.eEff, fP, dEff, rec, vr, x1r, x2r, c.recP99, recRmsP99);
            predictCore(R, c.eEff, c.fEffRms, dEff, rec, vr, x1r, x2r, recRmsP99, c.recRms);
        }
        if (rec > ep.maxPeriodMs + 1e-9) c.noFeasible = true;

        // 原因位
        int reasons = 0;
        // WB-003 fix1：跨工艺边界弯，模型包络在边界处不可信，显式标记；
        // 该位进入 unverMask（见下），状态强制 UNVERIFIED，不得作为达标拐角。
        if (c.processBoundary) {
            reasons |= SPRAY_JITTER_REASON_PROCESS_BOUNDARY | SPRAY_JITTER_REASON_WINDOW_TRUNCATED;
            c.truncated = true;
            c.truncatedProcess = true;
        }
        if (c.eEff <= 1e-9) reasons |= SPRAY_JITTER_REASON_E_ZERO;
        if (c.sharp) reasons |= SPRAY_JITTER_REASON_SHARP_CORNER;
        if (c.truncated) reasons |= SPRAY_JITTER_REASON_WINDOW_TRUNCATED;
        if (c.attitude) reasons |= SPRAY_JITTER_REASON_ATTITUDE_DOMINATED;
        if (c.outOfModel) reasons |= SPRAY_JITTER_REASON_OUT_OF_MODEL;
        if (c.overlapUnverified) reasons |= SPRAY_JITTER_REASON_OVERLAP_UNVERIFIED;
        if (c.minSpacingViol) reasons |= SPRAY_JITTER_REASON_MIN_SPACING;
        if (c.mismatch) reasons |= SPRAY_JITTER_REASON_SPACING_MISMATCH;
        if (c.noFeasible) reasons |= SPRAY_JITTER_REASON_PERIOD_OVER_MAX | SPRAY_JITTER_REASON_NO_FEASIBLE;
        // 累计转角≥150°的合并 U 弯：保留预测值与周期反解，但必须带独立待实测原因位。
        if (c.uTurnUnverified) reasons |= SPRAY_JITTER_REASON_U_TURN_UNVERIFIED;
        c.reasons = reasons;

        const int unverMask = SPRAY_JITTER_REASON_SHARP_CORNER |
                              SPRAY_JITTER_REASON_WINDOW_TRUNCATED |
                              SPRAY_JITTER_REASON_ATTITUDE_DOMINATED |
                              SPRAY_JITTER_REASON_OUT_OF_MODEL |
                              SPRAY_JITTER_REASON_OVERLAP_UNVERIFIED |
                              SPRAY_JITTER_REASON_SPACING_MISMATCH |
                              SPRAY_JITTER_REASON_U_TURN_UNVERIFIED |
                              SPRAY_JITTER_REASON_PROCESS_BOUNDARY;
        if (c.minSpacingViol || c.noFeasible) c.status = SPRAY_JITTER_STATUS_NO_FEASIBLE;
        else if (reasons & unverMask) c.status = SPRAY_JITTER_STATUS_UNVERIFIED;
        else if (p99 > ep.p99Accept + 1e-9) c.status = SPRAY_JITTER_STATUS_FAIL;
        else if (p99 > ep.p99Target + 1e-9) c.status = SPRAY_JITTER_STATUS_MARGIN_LOW;
        else c.status = SPRAY_JITTER_STATUS_OK;
    }

    // ---- 包络预期 vs 实际点距（重采样/端点余段/后续修正）----
    // 逐段与名义包络 d·(1 − gain·(1−Π(1−w_i))) 比对；窗口外按 d 比对，任何偏离都标到最近拐角。
    double maxDev = 0.0;
    double minSpacingGlobal = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n - 1; ++i) {
        if (sameProcess(pts[i], pts[i + 1])) minSpacingGlobal = std::min(minSpacingGlobal, seg[i]);
        const double mid = 0.5 * (s[i] + s[i + 1]);
        double prod = 1.0;
        for (int ci = 0; ci < nc; ++ci) {
            const Corner& c = corners[ci];
            if (f <= 0.0) continue;
            const double dist = std::fabs(mid - c.sMid);
            if (dist >= f) continue;
            if (!sameProcess(pts[i], pts[c.centerPoint]) ||
                !sameProcess(pts[i + 1], pts[c.centerPoint])) continue;
            const double wPos = 0.5 * (1.0 + std::cos(kPi * dist / f));
            prod *= (1.0 - c.wAngle * wPos);
        }
        const double W = 1.0 - prod;
        if (tailOn && i >= tailFirstSeg) {
            // 显式尾段按目标点距检查，避免把计划性减速当作直段/包络失配；
            // 异常短弦与重复终点仍由 tc/全局检查报告，不忽略。
            const double expected = tailTargetSpacing(i);
            if (expected > 1e-6) {
                const double dev = std::fabs(seg[i] - expected) / tailCfg->d0Mm;
                maxDev = std::max(maxDev, dev);
                if (dev > ep.envelopeTolFrac + 1e-12) tc.mismatch = true;
            }
            continue;
        }
        const double expected = d * (1.0 - gain * W);
        if (expected > 1e-6) {
            // 偏差以名义直段点距 d 归一化：拐角中心附近 expected≈d·(1−gain) 很小，
            // 簇中心/角度权在稀疏最终点上的估计误差（约 1–3mm / 0.05）若按 expected 归一化
            // 会被放大到 20%+，造成正确加密被误判偏离；按 d 归一化后该误差 <10%，
            // 而实际未加密（欠加密）仍表现为 ~(1−e)≈0.7 的显著偏离。
            const double dev = std::fabs(seg[i] - expected) / d;
            maxDev = std::max(maxDev, dev);
            if (dev > ep.envelopeTolFrac) {
                // 标到最近的拐角
                int best = 0; double bd = 1e18;
                for (int ci = 0; ci < nc; ++ci) {
                    const double dd = std::fabs(corners[ci].sMid - mid);
                    if (dd < bd) { bd = dd; best = ci; }
                }
                corners[best].mismatch = true;
                corners[best].reasons |= SPRAY_JITTER_REASON_SPACING_MISMATCH;
                if (corners[best].status != SPRAY_JITTER_STATUS_NO_FEASIBLE)
                    corners[best].status = SPRAY_JITTER_STATUS_UNVERIFIED;
            }
        }
    }
    if (!std::isfinite(minSpacingGlobal)) minSpacingGlobal = measuredStraight;

    // ---- 聚合 ----
    int worst = 0;
    for (int ci = 1; ci < nc; ++ci)
        if (corners[ci].p99 > corners[worst].p99) worst = ci;

    int status = SPRAY_JITTER_STATUS_OK;
    int flags = 0;
    int unverifiedCount = 0, overlapCount = 0;
    int conflictCorner = -1;
    double recT = T;
    for (int ci = 0; ci < nc; ++ci) {
        const Corner& c = corners[ci];
        flags |= c.reasons;
        if (c.status == SPRAY_JITTER_STATUS_UNVERIFIED) ++unverifiedCount;
        if (c.overlap) ++overlapCount;
        recT = std::max(recT, c.recT);
        if (c.status == SPRAY_JITTER_STATUS_NO_FEASIBLE && conflictCorner < 0) conflictCorner = ci;
        // 全局状态取严重度最高
        auto sev = [](int st) {
            switch (st) {
                case SPRAY_JITTER_STATUS_NO_FEASIBLE: return 5;
                case SPRAY_JITTER_STATUS_UNVERIFIED:  return 4;
                case SPRAY_JITTER_STATUS_FAIL:        return 3;
                case SPRAY_JITTER_STATUS_MARGIN_LOW:  return 2;
                case SPRAY_JITTER_STATUS_OK:          return 1;
                default: return 0;
            }
        };
        if (sev(c.status) > sev(status)) status = c.status;
    }
    bool feasibility = (conflictCorner >= 0);
    if (feasibility) flags |= SPRAY_JITTER_REASON_NO_FEASIBLE;
    if (dataIssuePoint >= 0) {
        flags |= SPRAY_JITTER_REASON_OUT_OF_MODEL;
        if (status != SPRAY_JITTER_STATUS_NO_FEASIBLE && status != SPRAY_JITTER_STATUS_UNVERIFIED) {
            status = SPRAY_JITTER_STATUS_UNVERIFIED;
            ++unverifiedCount;
        }
    }
    if (tailOn) {
        const int tf = tailReasonFlags();
        flags |= tf;
        if (tc.minSpacingViol) {
            status = SPRAY_JITTER_STATUS_NO_FEASIBLE;
            feasibility = true;
        } else if (tc.mismatch || tc.processBoundary || tc.duplicateEndpoint) {
            if (status == SPRAY_JITTER_STATUS_OK || status == SPRAY_JITTER_STATUS_MARGIN_LOW ||
                status == SPRAY_JITTER_STATUS_STRAIGHT) {
                status = SPRAY_JITTER_STATUS_UNVERIFIED;
                ++unverifiedCount;
            }
        }
        if (tailOut) fillTailOut(tf);
    }

    out->cornerCount = nc;
    out->corners = (SprayJitterCorner*)std::malloc(sizeof(SprayJitterCorner) * (size_t)nc);
    if (!out->corners) return -1;
    for (int ci = 0; ci < nc; ++ci) {
        const Corner& c = corners[ci];
        SprayJitterCorner& o = out->corners[ci];
        std::memset(&o, 0, sizeof(o));
        o.centerArcMm = c.sMid;
        o.totalTurnDeg = c.totalTurn;
        o.angleWeight = c.wAngle;
        o.radiusNominalMm = ep.roundFactor > 0.0 ? ep.roundFactor * d : 0.0;
        o.radiusEffectiveMm = c.R_eff;
        o.gainEffective = c.eEff;
        o.falloffInputMm = f;
        o.falloffEffectiveMm = c.fEffP99;
        o.falloffRmsMm = c.fEffRms;
        o.straightSpacingMm = dEff;
        o.minSpacingMm = c.minSpacing;
        o.actualGain = c.actualGain;
        o.vMmPerS = c.v;
        o.x1 = c.x1;
        o.x2 = c.x2;
        o.p99 = c.p99;
        o.rms = c.rms;
        o.requiredPeriodMs = c.requiredT;
        o.recommendedPeriodMs = c.recT;
        o.recommendedP99 = c.recP99;
        o.recommendedRms = c.recRms;
        o.speedCostRatio = c.recT / T;
        o.axisTurnDeg = c.axisTurn;
        o.maxAxisStepDeg = c.maxAxisStep;
        o.index = ci;
        o.firstPoint = c.a;
        o.lastPoint = c.b;
        o.centerPoint = c.centerPoint;
        o.worstPoint = c.worstPoint;
        o.overlap = c.overlap ? 1 : 0;
        o.status = c.status;
        o.reasons = c.reasons;
    }
    out->cmdPeriodMs = T;
    out->recommendedPeriodMs = recT;
    out->worstP99 = corners[worst].p99;
    out->worstRms = corners[worst].rms;
    out->worstX1 = corners[worst].x1;
    out->worstX2 = corners[worst].x2;
    out->worstCenterArcMm = corners[worst].sMid;
    out->straightSpacingMm = dEff;
    out->measuredStraightSpacingMm = measuredStraight;
    out->minSpacingMm = minSpacingGlobal;
    out->totalLengthMm = totalLength;
    out->totalTimeMs = (double)n * T;
    out->spanTimeMs = (double)(n - 1) * T;
    out->recommendedTotalTimeMs = (double)n * recT;
    out->speedCostRatio = recT / T;
    out->maxEnvelopeDeviation = maxDev;
    out->conflictArcMm = conflictCorner >= 0 ? corners[conflictCorner].sMid : 0.0;
    out->worstCorner = worst;
    out->worstCenterPoint = corners[worst].centerPoint;
    out->modelStatus = status;
    out->feasibility = feasibility ? 1 : 0;
    out->conflictCorner = conflictCorner;
    out->pointCount = n;
    out->unverifiedCount = unverifiedCount;
    out->overlapCount = overlapCount;
    out->flags = flags;
    return 0;
}

int spray_jitter_eval_v1(
    const SprayTrajPoint* pts, int n,
    const SprayJitterEvalParams* epIn,
    SprayJitterReport* out) {
    return eval_impl(pts, n, epIn, nullptr, nullptr, out);
}

int spray_jitter_eval_tail_v1(
    const SprayTrajPoint* pts, int n,
    const SprayJitterEvalParams* epIn,
    const SprayJitterTailEval* tail,
    SprayJitterReport* out,
    SprayJitterTailInfo* tailOut) {
    if (!out) return -1;
    // 无效参数时清空输出，避免调用方误读上一次的已验证尾段结果。
    std::memset(out, 0, sizeof(*out));
    if (tailOut) std::memset(tailOut, 0, sizeof(*tailOut));
    if (!tail || tail->version != SPRAY_JITTER_ABI_VERSION) return -1;
    if (!std::isfinite(tail->d0Mm) || !std::isfinite(tail->minChordMm)) return -1;

    TailCfg cfg;
    if (tail->firstPoint < 0) {
        // 保留 firstPoint<0 表示关闭的约定；关闭时不要求 chordCount/d0 构成有效尾段。
        cfg.firstPoint = -1;
        cfg.chordCount = 0;
        cfg.d0Mm = 0.0;
        cfg.minChordMm = tail->minChordMm > 0.0 ? tail->minChordMm : 2.5;
        return eval_impl(pts, n, epIn, &cfg, tailOut, out);
    }
    if (!pts || n < 2) return -1;
    if (tail->chordCount != 9) return -1;
    if (!(tail->d0Mm > 0.0)) return -1;
    // 先验证锚点 = n-1-chordCount（用 64 位避免索引相加溢出）
    const long long expectedFirst = (long long)n - 1LL - (long long)tail->chordCount;
    if (expectedFirst < 0 || expectedFirst != (long long)tail->firstPoint) return -1;

    cfg.firstPoint = tail->firstPoint;
    cfg.chordCount = tail->chordCount;
    cfg.d0Mm = tail->d0Mm;
    cfg.minChordMm = tail->minChordMm > 0.0 ? tail->minChordMm : 2.5;
    return eval_impl(pts, n, epIn, &cfg, tailOut, out);
}

void spray_jitter_free_report(SprayJitterReport* r) {
    if (!r) return;
    if (r->corners) std::free(r->corners);
    r->corners = nullptr;
    r->cornerCount = 0;
}

// ---------------------------------------------------------------------------
// 工艺范围内重选 d/e/f/R（网格搜索）
// ---------------------------------------------------------------------------
int spray_jitter_solve_v1(const SprayJitterSolveRanges* rIn, SprayJitterSolveResult* out) {
    if (!out) return -1;
    std::memset(out, 0, sizeof(*out));
    out->version = SPRAY_JITTER_ABI_VERSION;
    out->conflictSide = 0;
    if (!rIn || rIn->version != SPRAY_JITTER_ABI_VERSION) return -1;
    SprayJitterSolveRanges r = *rIn;
    if (!(r.dStep > 0.0)) r.dStep = 1.0;
    if (!(r.eStep > 0.0)) r.eStep = 0.05;
    if (!(r.fStep > 0.0)) r.fStep = 1.0;
    if (!(r.radiusStep > 0.0)) r.radiusStep = 1.0;
    if (!(r.periodStep > 0.0)) r.periodStep = 1.0;
    if (!(r.targetP99 > 17.0)) r.targetP99 = 80.0;
    if (!(r.minCornerSpacingMm > 0.0)) r.minCornerSpacingMm = 2.5;
    if (!(r.periodMax > 0.0) || r.periodMax > 130.0) r.periodMax = 130.0;
    if (r.dMax < r.dMin || r.eMax < r.eMin || r.fMax < r.fMin || r.radiusMax < r.radiusMin)
        return -1;
    if (r.periodMin <= 0.0) r.periodMin = 1.0;
    const double wAngle = clampd((r.cornerTurnDeg - 20.0) / 70.0, 0.0, 1.0);
    if (wAngle <= 0.0) return -1;

    double bestScore = std::numeric_limits<double>::infinity();
    bool found = false;
    int lastConflict = 0, lastSide = 0;
    for (double d = r.dMin; d <= r.dMax + 1e-9; d += r.dStep) {
        for (double e = r.eMin; e <= r.eMax + 1e-9; e += r.eStep) {
            const double eEff = e * wAngle;
            if (d * (1.0 - e) < r.minCornerSpacingMm - 1e-9) {
                lastConflict = SPRAY_JITTER_REASON_MIN_SPACING; lastSide = 2; continue;
            }
            for (double f = r.fMin; f <= r.fMax + 1e-9; f += r.fStep) {
                const double fEffP99 = r.overlap > 0.5
                    ? 0.70 * f
                    : (r.connectionHalfMm > 0.0 ? std::min(f, r.connectionHalfMm) : f);
                if (eEff > 0.0 && fEffP99 <= 1e-9) {
                    lastConflict = SPRAY_JITTER_REASON_OUT_OF_MODEL; lastSide = 3; continue;
                }
                const double fEffRms = r.overlap > 0.5
                    ? (r.rmsFalloffFactor > 0.0 ? r.rmsFalloffFactor * f : fEffP99)
                    : fEffP99;
                for (double R = r.radiusMin; R <= r.radiusMax + 1e-9; R += r.radiusStep) {
                    const double req = requiredPeriodCore(R, eEff, fEffP99, d, r.targetP99);
                    if (!(req > 0.0) || !std::isfinite(req)) continue;
                    double T = std::ceil(req / r.periodStep - 1e-9) * r.periodStep;
                    if (T < r.periodMin) T = std::ceil(r.periodMin / r.periodStep - 1e-9) * r.periodStep;
                    if (T > r.periodMax + 1e-9) {
                        lastConflict = SPRAY_JITTER_REASON_PERIOD_OVER_MAX; lastSide = 5; continue;
                    }
                    double v, x1, x2, p99, rms;
                    predictCore(R, eEff, fEffP99, d, T, v, x1, x2, p99, rms);
                    if (p99 > r.targetP99 + 1e-6) {
                        lastConflict = SPRAY_JITTER_REASON_OUT_OF_MODEL; lastSide = 5; continue;
                    }
                    // 代价代理：总时长 ∝ N·T ≈ (L/d)·T，最小化 T/d
                    const double score = T / d;
                    if (!found || score < bestScore - 1e-12) {
                        found = true; bestScore = score;
                        out->d = d; out->e = e; out->f = f;
                        out->roundFactor = R / d;
                        out->radiusEffectiveMm = R;
                        out->periodMs = T;
                        out->p99 = p99;
                        predictCore(R, eEff, fEffRms, d, T, v, x1, x2, p99, rms);
                        out->rms = rms;
                        out->minCornerSpacingMm = d * (1.0 - e);
                        out->cornerArcMm = r.cornerArcMm;
                    }
                }
            }
        }
    }
    if (found) {
        out->feasible = 1;
        out->conflictReason = 0;
        out->conflictSide = 0;
    } else {
        out->feasible = 0;
        out->conflictReason = lastConflict ? lastConflict : SPRAY_JITTER_REASON_NO_FEASIBLE;
        out->conflictSide = lastSide;
        out->cornerArcMm = r.cornerArcMm;
    }
    return 0;
}

// 对求解候选参数重新生成的最终点序列做点级复核：只有通过最终点级检查才可报告可行。
int spray_jitter_verify_candidate_v1(
    const SprayJitterSolveResult* cand,
    const SprayTrajPoint* pts, int n,
    SprayJitterReport* out) {
    if (!cand || cand->version != SPRAY_JITTER_ABI_VERSION) return -1;
    if (!pts || n < 2) return -1;
    if (cand->feasible != 1) {
        if (out) {
            std::memset(out, 0, sizeof(*out));
            out->version = SPRAY_JITTER_ABI_VERSION;
            out->worstCorner = -1;
            out->worstCenterPoint = -1;
            out->conflictCorner = -1;
            out->modelStatus = SPRAY_JITTER_STATUS_NO_FEASIBLE;
            out->feasibility = 1;
        }
        return 0;
    }
    SprayJitterEvalParams ep;
    spray_jitter_default_eval_params(&ep);
    ep.cmdPeriodMs = cand->periodMs;
    ep.pointSpacingMm = cand->d;
    ep.gain = cand->e;
    ep.falloffMm = cand->f;
    ep.roundFactor = cand->roundFactor;

    SprayJitterReport local;
    SprayJitterReport* rep = out ? out : &local;
    const int rc = spray_jitter_eval_v1(pts, n, &ep, rep);
    if (rc != 0) return -1;

    const int badFlags = SPRAY_JITTER_REASON_SHARP_CORNER |
                         SPRAY_JITTER_REASON_WINDOW_TRUNCATED |
                         SPRAY_JITTER_REASON_ATTITUDE_DOMINATED |
                         SPRAY_JITTER_REASON_OUT_OF_MODEL |
                         SPRAY_JITTER_REASON_OVERLAP_UNVERIFIED |
                         SPRAY_JITTER_REASON_PERIOD_OVER_MAX |
                         SPRAY_JITTER_REASON_MIN_SPACING |
                         SPRAY_JITTER_REASON_SPACING_MISMATCH |
                         SPRAY_JITTER_REASON_NO_FEASIBLE |
                         SPRAY_JITTER_REASON_U_TURN_UNVERIFIED |
                         SPRAY_JITTER_REASON_PROCESS_BOUNDARY;
    const bool ok = cand->periodMs > 0.0 && cand->periodMs <= ep.maxPeriodMs + 1e-9 &&
                    rep->feasibility == 0 &&
                    rep->unverifiedCount == 0 &&
                    rep->minSpacingMm >= ep.minCornerSpacingMm - 1e-9 &&
                    rep->worstP99 <= ep.p99Accept + 1e-9 &&
                    (rep->flags & badFlags) == 0 &&
                    (rep->modelStatus == SPRAY_JITTER_STATUS_OK ||
                     rep->modelStatus == SPRAY_JITTER_STATUS_MARGIN_LOW ||
                     rep->modelStatus == SPRAY_JITTER_STATUS_STRAIGHT);
    if (!out) spray_jitter_free_report(&local);
    return ok ? 1 : 0;
}

const char* spray_jitter_status_text(int status) {
    if (status >= 0 && status <= 5) return kStatusText[status];
    return "UNKNOWN";
}

const char* spray_jitter_reason_text(int reasonBit) {
    switch (reasonBit) {
        case SPRAY_JITTER_REASON_STRAIGHT:           return "straight(no corner)";
        case SPRAY_JITTER_REASON_SHARP_CORNER:       return "sharp corner remains";
        case SPRAY_JITTER_REASON_WINDOW_TRUNCATED:   return "envelope window truncated by process boundary/end";
        case SPRAY_JITTER_REASON_ATTITUDE_DOMINATED: return "attitude-dominated abrupt change";
        case SPRAY_JITTER_REASON_OUT_OF_MODEL:       return "out of validated model domain";
        case SPRAY_JITTER_REASON_OVERLAP_UNVERIFIED: return "overlap envelope with unvalidated e";
        case SPRAY_JITTER_REASON_PERIOD_OVER_MAX:    return "required period exceeds 130ms";
        case SPRAY_JITTER_REASON_MIN_SPACING:        return "corner spacing below 2.5mm";
        case SPRAY_JITTER_REASON_SPACING_MISMATCH:   return "actual spacing deviates from envelope";
        case SPRAY_JITTER_REASON_E_ZERO:             return "e=0 (no encryption, x2=0)";
        case SPRAY_JITTER_REASON_NO_FEASIBLE:        return "no feasible solution in process range";
        case SPRAY_JITTER_REASON_U_TURN_UNVERIFIED:  return "merged U-turn (>=150deg cumulative) outside measured model; pending physical validation";
        case SPRAY_JITTER_REASON_PROCESS_BOUNDARY:   return "real motion corner across spray/traverse process boundary; envelope unverified";
        default: return "none";
    }
}

// ---------------------------------------------------------------------------
// 规划 + 评估一步入口
// ---------------------------------------------------------------------------
int spray_traj_plan_once_jitter_v1(
    const double* xyz, int n, const SprayTrajParams* params,
    const double* basePose16, int aimRefMode, double tiltK,
    const double* conveyorDirBase, double minFaceArea,
    const SprayJitterEvalParams* evalParams,
    SprayTrajResult* out, SprayJitterReport* report) {
    if (report) {
        std::memset(report, 0, sizeof(*report));
        report->version = SPRAY_JITTER_ABI_VERSION;
        report->worstCorner = -1;
        report->worstCenterPoint = -1;
        report->conflictCorner = -1;
    }
    const int rc = spray_traj_plan_once_with_area(
        xyz, n, params, basePose16, aimRefMode, tiltK,
        conveyorDirBase, minFaceArea, out);
    if (rc != 0 || !out || !report) return rc;
    if (!evalParams) {
        SprayJitterEvalParams ep;
        spray_jitter_eval_params_from_spray_params(params, 60.0, &ep);
        return spray_jitter_eval_v1(out->points, out->count, &ep, report) == 0 ? rc : -1;
    }
    return spray_jitter_eval_v1(out->points, out->count, evalParams, report) == 0 ? rc : -1;
}

} // extern "C"
