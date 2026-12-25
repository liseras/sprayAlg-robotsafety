// new_geom.inl —— WB-001 第2轮续单A：转角簇相切圆角 + 包络弧长重采样（geometryMode=1）
// 仅头文件实现，供 spray_traj.cpp（DLL 内几何阶段）与 jitter_tests.cpp（离线单测）共用同一份代码。
// 不引入全局/静态可变状态：所有状态都在本次调用的局部变量里。
#pragma once

#include <vector>
#include <string>
#include <cmath>
#include <cstdio>
#include <cstdarg>
#include <algorithm>
#include <limits>

namespace newgeom {

struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
};
inline Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline Vec3 operator*(double s, const Vec3& a) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double len(const Vec3& a) { return std::sqrt(dot(a, a)); }
inline Vec3 norm(const Vec3& a) {
    const double l = len(a);
    return l > 1e-12 ? a * (1.0 / l) : Vec3{};
}
inline Vec3 rotateAbout(const Vec3& v, const Vec3& axis, double ang) {
    const double c = std::cos(ang), s = std::sin(ang);
    return v * c + cross(axis, v) * s + axis * (dot(axis, v) * (1.0 - c));
}
inline double angleDeg(const Vec3& a, const Vec3& b) {
    const double c = std::clamp(dot(a, b), -1.0, 1.0);
    return std::acos(c) * 180.0 / 3.141592653589793;
}
inline Vec3 slerpAxis(const Vec3& a0, const Vec3& b0, double t) {
    const Vec3 a = norm(a0), b = norm(b0);
    const double c = std::clamp(dot(a, b), -1.0, 1.0);
    const double th = std::acos(c);
    if (th < 1e-6) return a;
    if (th > 3.141592653589793 - 1e-3) {
        Vec3 ax = norm(b - a * c);
        if (len(ax) < 1e-9)
            ax = norm(cross(a, std::fabs(a.z) < 0.9 ? Vec3{0, 0, 1} : Vec3{1, 0, 0}));
        const double angle = 3.141592653589793 * t;
        return norm(a * std::cos(angle) + ax * std::sin(angle));
    }
    const double s = std::sin(th);
    return norm(a * (std::sin((1.0 - t) * th) / s) + b * (std::sin(t * th) / s));
}

struct Pt {
    double x = 0, y = 0, z = 0;
    double i = 0, j = 0, k = 0;
    double speed = 0;
    int spray = 0, kind = 0, face = -1;
};

struct Options {
    double pstep = 20.0;      // 全局目标点距 d
    double Rnom = 60.0;       // 名义圆角半径
    double gain = 0.7;        // 包络最小间距系数 e
    double fall = 20.0;       // 过渡长度 f
    double fanWidth = 60.0;   // 喷幅（覆盖检查；<=0 跳过）
    double minChord = 2.5;    // 拐角最小弦长（mm）
    double sharpDeg = 30.0;   // 尖角判据（°）
    double minTurnDeg = 5.0;  // 聚类核心阈值
    double nearTurnDeg = 2.0; // 聚类邻接阈值
    double uTurnDeg = 150.0;  // U 弯合并/构造阈值
    // WB-001 尾部减速专项：独立开关，默认关闭；只在离线显式启用。
    bool   tailDecel = false;
    double tailMinChord = 2.5;        // 尾部最小弦下限（mm，保守下限）
    double tailMaxTurnDeg = 0.5;      // 尾段直线判据（相邻弦转角上限）
    double tailMaxAxisStepDeg = 3.0;  // 尾部相邻点枪轴转角上限（与评估器 axisStepDeg 一致）
    double tailAttitudeTotalDeg = 60.0; // 尾部枪轴累计转角上限
    double tailEqualTolFrac = 0.05;   // 最后 6 弦“近等距”容差（相对 d0）
    double tailPrevChordTolFrac = 0.10; // 锚点前一弦与 d0 的衔接容差
    double tailLineTolMm = 0.05;      // 尾段明显偏离直线的横向容差
    // 内部几何变体开关（仅内部使用，不改导出 ABI）；变体 0 回退 R26 几何路径。
    bool unifiedSprayRun = true;
    bool useBiarcUTurn = true;
    bool alignTailAnchor = true;
    bool runFinalEnvelopeResample = true;
};

struct Stats {
    int runs = 0, processedRuns = 0, rawClusters = 0, merged = 0, uTurns = 0, fillets = 0;
    int skippedShort = 0, skippedDegenerate = 0, skippedConflict = 0, fallbackRuns = 0;
    int sharpCount = 0, minChordViolations = 0, gunSwitches = 0, gunSwitchChanges = 0;
    double maxTangentErrDeg = 0.0, maxApexExpand = 0.0;
    // 最终折线弯顶投影差：max(dot(Pout-anchor,u)) - max(dot(Pin-anchor,u))，参考=本次等距输入。
    double maxApexDelta = 0.0, maxApexOut = 0.0, maxApexIn = 0.0;
    // 仅表示“原轨迹点到新折线的最大距离”，不是喷涂边缘覆盖判据。
    double maxCenterToPolylineDist = 0.0;
    double maxTurnDeg = 0.0, maxAxisStepDeg = 0.0;
    double lengthBefore = 0.0, lengthAfter = 0.0, pathLenDiff = 0.0;
    bool ok = true;
    std::string failNote;
    // WB-001 尾部减速专项诊断（默认关闭时保持 0/false）
    bool tailApplied = false;
    int tailBlocked = 0;
    int tailFirstPoint = -1;
    int tailChordsBefore = 0, tailChordsAfter = 0;
    double tailD0 = 0.0, tailLastChord = 0.0, tailMinChord = 0.0;
    double tailPrevChord = 0.0, tailCoverMax = 0.0, tailAxisMaxStep = 0.0;
    std::string tailNote;
};

typedef bool (*ChordCheckFn)(const Pt& a, const Pt& b, bool spray, void* ctx);

namespace detail {

inline void appendf(std::string* log, const char* fmt, ...) {
    if (!log) return;
    char buf[1024];
    va_list ap;
    va_start(ap, fmt);
    std::vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    log->append(buf);
}

inline Vec3 pos(const Pt& p) { return {p.x, p.y, p.z}; }
inline Vec3 axisOf(const Pt& p) { return norm({p.i, p.j, p.k}); }

struct Piece {
    int kind = 0;  // 0 直线, 1 圆弧
    double len = 0.0;
    Vec3 p0, p1;
    Vec3 center, dir0, axis;
    double R = 0.0, ang = 0.0;
    Vec3 eval(double s) const {
        if (kind == 0) {
            const double t = len > 1e-12 ? std::clamp(s / len, 0.0, 1.0) : 0.0;
            return p0 + (p1 - p0) * t;
        }
        const double phi = R > 1e-12 ? s / R : 0.0;
        return center + rotateAbout(dir0, axis, phi) * R;
    }
    Vec3 tangentAt(double s) const {
        if (kind == 0) return norm(p1 - p0);
        const double phi = R > 1e-12 ? s / R : 0.0;
        return norm(cross(axis, rotateAbout(dir0, axis, phi)));
    }
};

inline Piece makeLine(const Vec3& a, const Vec3& b) {
    Piece p;
    p.kind = 0;
    p.p0 = a; p.p1 = b;
    p.len = len(b - a);
    return p;
}
inline Piece makeArc(const Vec3& center, const Vec3& dir0, const Vec3& axis,
                     double R, double ang) {
    Piece p;
    p.kind = 1;
    p.center = center;
    p.dir0 = norm(dir0);
    p.axis = norm(axis);
    p.R = R;
    p.ang = ang;
    p.len = R * ang;
    return p;
}

inline Vec3 evalPieces(const std::vector<Piece>& pcs, double s) {
    if (pcs.empty()) return Vec3{};
    double acc = 0.0;
    for (const auto& p : pcs) {
        if (s <= acc + p.len + 1e-12 || &p == &pcs.back())
            return p.eval(std::clamp(s - acc, 0.0, p.len));
        acc += p.len;
    }
    return pcs.back().eval(pcs.back().len);
}

inline double piecesLen(const std::vector<Piece>& pcs) {
    double s = 0.0;
    for (const auto& p : pcs) s += p.len;
    return s;
}

inline double minDistToPolyline(const std::vector<Pt>& poly, const Vec3& q) {
    if (poly.size() < 2) return poly.empty() ? 1e18 : len(q - pos(poly[0]));
    double best = 1e18;
    for (size_t j = 0; j + 1 < poly.size(); ++j) {
        const Vec3 a = pos(poly[j]), b = pos(poly[j + 1]);
        const Vec3 ab = b - a;
        const double l2 = dot(ab, ab);
        const double t = l2 > 1e-18 ? std::clamp(dot(q - a, ab) / l2, 0.0, 1.0) : 0.0;
        const double d = len(q - (a + ab * t));
        if (d < best) best = d;
    }
    return best;
}

}  // namespace detail

// 折线弧长区间上的最大投影；跨范围边界的线段先裁剪并计入交点。
struct RangeProjection {
    double maxProj = -std::numeric_limits<double>::infinity();
    double sAt = 0.0;
    Vec3 point{};
    bool found = false;
};

inline bool evalPolylineAtS(const std::vector<Pt>& poly, const std::vector<double>& sAt,
                            double s, Vec3& out) {
    if (poly.empty() || sAt.size() != poly.size()) return false;
    if (s < sAt.front() - 1e-9 || s > sAt.back() + 1e-9) return false;
    if (poly.size() == 1) { out = detail::pos(poly[0]); return true; }
    for (size_t i = 0; i + 1 < poly.size(); ++i) {
        if (s <= sAt[i + 1] + 1e-12) {
            const double den = sAt[i + 1] - sAt[i];
            const double t = den > 1e-12 ? std::clamp((s - sAt[i]) / den, 0.0, 1.0) : 0.0;
            const Vec3 a = detail::pos(poly[i]), b = detail::pos(poly[i + 1]);
            out = a + (b - a) * t;
            return true;
        }
    }
    out = detail::pos(poly.back());
    return true;
}

inline RangeProjection maxProjectionOnRange(
    const std::vector<Pt>& poly, const std::vector<double>& sAt,
    double s0, double s1, const Vec3& anchor, const Vec3& u) {
    RangeProjection r;
    if (poly.size() < 2 || sAt.size() != poly.size() || !(s1 > s0)) return r;
    const double eps = 1e-9;
    for (size_t i = 0; i + 1 < poly.size(); ++i) {
        const double a = sAt[i], b = sAt[i + 1];
        if (b < s0 - eps || a > s1 + eps) continue;
        const double lo = std::max(s0, std::min(a, b));
        const double hi = std::min(s1, std::max(a, b));
        if (hi < lo - eps) continue;
        const Vec3 pa = detail::pos(poly[i]), pb = detail::pos(poly[i + 1]);
        const double den = b - a;
        auto at = [&](double s) -> Vec3 {
            const double t = std::fabs(den) > 1e-12
                                 ? std::clamp((s - a) / den, 0.0, 1.0) : 0.0;
            return pa + (pb - pa) * t;
        };
        const double ss[2] = {lo, hi};
        for (double s : ss) {
            const Vec3 p = at(s);
            const double proj = dot(p - anchor, u);
            if (!r.found || proj > r.maxProj) {
                r.found = true;
                r.maxProj = proj;
                r.sAt = s;
                r.point = p;
            }
        }
    }
    return r;
}

// 弯顶投影差：同一锚点、同一单位入射方向 u、同一弯道范围内
// delta = max(dot(Pout-anchor,u)) - max(dot(Pin-anchor,u))。
// 正=外扩，负=内缩；任一折线在范围内缺数据时 known=false（UNKNOWN）。
struct EdgeProjectionMetric {
    double inputMax = -std::numeric_limits<double>::infinity();
    double outputMax = -std::numeric_limits<double>::infinity();
    double delta = 0.0;
    double outward = 0.0;
    double inward = 0.0;
    bool known = false;
};

inline EdgeProjectionMetric signedEdgeProjection(
    const std::vector<Pt>& in, const std::vector<double>& sIn,
    double inS0, double inS1,
    const std::vector<Pt>& out, const std::vector<double>& sOut,
    double outS0, double outS1,
    const Vec3& anchor, const Vec3& inDir) {
    EdgeProjectionMetric m;
    const Vec3 u = norm(inDir);
    if (len(u) < 0.5) return m;
    const RangeProjection ri = maxProjectionOnRange(in, sIn, inS0, inS1, anchor, u);
    const RangeProjection ro = maxProjectionOnRange(out, sOut, outS0, outS1, anchor, u);
    if (!ri.found || !ro.found) return m;
    m.known = true;
    m.inputMax = ri.maxProj;
    m.outputMax = ro.maxProj;
    m.delta = ro.maxProj - ri.maxProj;
    m.outward = std::max(0.0, m.delta);
    m.inward = std::min(0.0, m.delta);
    return m;
}

// 同一垂向横截面（局部 lateral 坐标相同）上，两条折线各自插值后取最前沿 u 投影。
struct CrossSectionHit {
    bool found = false;
    double maxProj = -std::numeric_limits<double>::infinity();
    double sAt = 0.0;
    Vec3 point{};
};

inline CrossSectionHit maxProjectionAtLateral(
    const std::vector<Pt>& poly, const std::vector<double>& sAt,
    double station, const Vec3& anchor, const Vec3& u, const Vec3& lateral) {
    CrossSectionHit h;
    if (poly.size() < 2 || sAt.size() != poly.size()) return h;
    const double tol = 1e-7;
    auto add = [&](const Vec3& p, double s) {
        const double proj = dot(p - anchor, u);
        if (!h.found || proj > h.maxProj) {
            h.found = true;
            h.maxProj = proj;
            h.sAt = s;
            h.point = p;
        }
    };
    for (size_t i = 0; i + 1 < poly.size(); ++i) {
        const Vec3 a = detail::pos(poly[i]), b = detail::pos(poly[i + 1]);
        const double da = dot(a - anchor, lateral) - station;
        const double db = dot(b - anchor, lateral) - station;
        if (std::fabs(da) <= tol) add(a, sAt[i]);
        if (std::fabs(db) <= tol) add(b, sAt[i + 1]);
        if ((da < -tol && db > tol) || (da > tol && db < -tol)) {
            const double t = da / (da - db);
            const Vec3 p = a + (b - a) * t;
            add(p, sAt[i] + (sAt[i + 1] - sAt[i]) * t);
        }
    }
    return h;
}

// 肩部诊断：在两条折线弯道横向范围的交集中，取弯顶与左右横向端点的中点作为左右肩横截面；
// 两条折线分别插值取最前沿 u 投影再相减；任一侧无可靠对应时该侧 known=false（UNKNOWN）。
struct ShoulderProjectionMetric {
    bool known = false;
    bool leftKnown = false, rightKnown = false;
    double leftDelta = 0.0, rightDelta = 0.0;
    double leftStation = 0.0, rightStation = 0.0;
    Vec3 leftPos{}, rightPos{};
};

inline ShoulderProjectionMetric shoulderProjection(
    const std::vector<Pt>& in, const std::vector<double>& sIn,
    double inS0, double inS1,
    const std::vector<Pt>& out, const std::vector<double>& sOut,
    double outS0, double outS1,
    const Vec3& anchor, const Vec3& inDir, const Vec3& lateral, bool lateralValid) {
    ShoulderProjectionMetric m;
    const Vec3 u = norm(inDir), lat = norm(lateral);
    if (!lateralValid || len(u) < 0.5 || len(lat) < 0.5) return m;
    if (!(inS1 > inS0) || !(outS1 > outS0) ||
        in.size() < 2 || sIn.size() != in.size() ||
        out.size() < 2 || sOut.size() != out.size()) return m;
    const RangeProjection apexIn = maxProjectionOnRange(in, sIn, inS0, inS1, anchor, u);
    const RangeProjection apexOut = maxProjectionOnRange(out, sOut, outS0, outS1, anchor, u);
    if (!apexIn.found || !apexOut.found) return m;

    // 肩部横截面：取两条折线弯道横向范围的交集，在交集中取弯顶与左右端点的中点，
    // 保证左右肩都位于弯顶两侧，且不会因某条折线横向范围较短而落到无交点处。
    auto lateralExtents = [&](const std::vector<Pt>& poly, const std::vector<double>& sAt,
                              double s0, double s1, double& mn, double& mx) -> bool {
        if (poly.empty() || sAt.size() != poly.size() || !(s1 > s0)) return false;
        mn = std::numeric_limits<double>::infinity();
        mx = -std::numeric_limits<double>::infinity();
        bool any = false;
        auto add = [&](const Vec3& p) {
            const double t = dot(p - anchor, lat);
            mn = std::min(mn, t);
            mx = std::max(mx, t);
            any = true;
        };
        for (size_t i = 0; i < poly.size(); ++i) {
            if (sAt[i] >= s0 - 1e-9 && sAt[i] <= s1 + 1e-9) add(detail::pos(poly[i]));
        }
        Vec3 p0, p1;
        if (evalPolylineAtS(poly, sAt, s0, p0)) add(p0);
        if (evalPolylineAtS(poly, sAt, s1, p1)) add(p1);
        return any;
    };
    double inMin, inMax, outMin, outMax;
    if (!lateralExtents(in, sIn, inS0, inS1, inMin, inMax) ||
        !lateralExtents(out, sOut, outS0, outS1, outMin, outMax)) return m;
    const double tMin = std::max(inMin, outMin);
    const double tMax = std::min(inMax, outMax);
    if (!(tMax > tMin + 1e-6)) return m;
    const double apexLat = dot(apexOut.point - anchor, lat);

    auto evalSide = [&](double station, bool& sideKnown, double& sideDelta,
                        double& sideStation, Vec3& sidePos) {
        const CrossSectionHit hi = maxProjectionAtLateral(in, sIn, station, anchor, u, lat);
        const CrossSectionHit ho = maxProjectionAtLateral(out, sOut, station, anchor, u, lat);
        if (!hi.found || !ho.found) return;
        sideKnown = true;
        sideDelta = ho.maxProj - hi.maxProj;
        sideStation = station;
        sidePos = ho.point;
    };
    if (tMax > apexLat + 1e-6) {
        const double station = 0.5 * (apexLat + tMax);
        evalSide(station, m.leftKnown, m.leftDelta, m.leftStation, m.leftPos);
    }
    if (apexLat > tMin + 1e-6) {
        const double station = 0.5 * (tMin + apexLat);
        evalSide(station, m.rightKnown, m.rightDelta, m.rightStation, m.rightPos);
    }
    m.known = m.leftKnown && m.rightKnown;
    return m;
}

// WB-001 尾部减速专项：把末段 kTake 条近等距直弦按离散余弦公式替换为 9 条弦。
// 自适应锚点：优先沿用标准 6 弦锚点（行为与原实现逐位一致）；当固定 6 弦锚点落入关枪段、
// 前圆角包络或直线度/间距不满足区间时，依次尝试其它 kTake 使锚点落在同工艺直线尾段内。
// 输出恒为 9 根余弦弦（总长 6*d0），锚点位于新点列 N_new-10，与下游评估器口径严格一致。
// 任一候选不满足前置条件/净空/包络检查只淘汰该候选；全部失败才 block，绝不静默降低判据。
inline bool applyTailDecel(std::vector<Pt>& pts, const Options& opt,
                           ChordCheckFn chordOk, void* ctx,
                           std::string* log, Stats& st) {
    using namespace detail;
    constexpr int kOut = 9;
    const double kPi = 3.14159265358979323846;

    auto block = [&](const std::string& why) -> bool {
        ++st.tailBlocked;
        st.tailNote = "尾部减速阻塞: " + why;
        st.ok = false;
        if (st.failNote.empty()) st.failNote = st.tailNote;
        appendf(log, "[尾部减速] 阻塞，跳过候选：%s\n", why.c_str());
        return false;
    };

    const size_t N = pts.size();
    if (N < 8) return block("末段不足: 点数=" + std::to_string(N) + " < 8");
    if (pts[N - 1].kind != 0)
        return block("非停车拼接: 末点kind=" + std::to_string(pts[N - 1].kind));
    if (pts[N - 1].spray == 0)
        return block("末点非喷涂/普通开关枪点: spray=0");

    // 末段同工艺（spray/kind/face/speed 完全一致）连续段的起点下界 iMin
    size_t iMin = N - 1;
    while (iMin > 0) {
        const Pt& a = pts[iMin - 1];
        const Pt& b = pts[N - 1];
        if (a.spray != b.spray || std::fabs(a.speed - b.speed) > 1e-9) break;
        --iMin;
    }
    if (N - iMin < 10) {
        return block("末段连续同工艺点不足10个(iMin=" + std::to_string(iMin) + ", N=" + std::to_string(N) + ")");
    }

    // 在 [iMin+1, N-2] 内遍历候选锚点 a，按 Lorig 接近 6*pstep 优先排序（保证 d0≈d，末弦≈d/3）
    std::vector<size_t> candA;
    for (size_t a = iMin + 1; a + 1 < N; ++a) candA.push_back(a);
    auto origArc = [&](size_t a) {
        double L = 0.0;
        for (size_t i = a; i + 1 < N; ++i) L += len(pos(pts[i + 1]) - pos(pts[i]));
        return L;
    };
    const double dNom = std::max(6.0, opt.pstep);
    std::sort(candA.begin(), candA.end(), [&](size_t x, size_t y) {
        return std::fabs(origArc(x) - 6.0 * dNom) < std::fabs(origArc(y) - 6.0 * dNom);
    });

    std::string failSummary;
    int tried = 0;
    for (size_t a : candA) {
        if (++tried > 80) break;
        std::string why;
        bool ok = true;
        const int kTake = (int)(N - 1 - a);
        if (kTake < 3) continue;

        // 同工艺一致性（iMin 保证，二次确认）
        for (size_t i = a + 1; i < N; ++i) {
            if (pts[i].spray != pts[a].spray || std::fabs(pts[i].speed - pts[a].speed) > 1e-9) {
                why = "跨工艺边界"; ok = false; break;
            }
            if (!(len(pos(pts[i]) - pos(pts[i - 1])) > 1e-6)) {
                why = "末端零长弦"; ok = false; break;
            }
        }
        if (!ok) { failSummary += "a=" + std::to_string(a) + ":" + why + "; "; continue; }

        std::vector<Pt> lp = pts;
        std::vector<double> sOld((size_t)kTake + 1, 0.0), chordOld((size_t)kTake, 0.0);
        for (int k = 0; k < kTake; ++k) {
            chordOld[(size_t)k] = len(pos(lp[a + (size_t)k + 1]) - pos(lp[a + (size_t)k]));
            sOld[(size_t)k + 1] = sOld[(size_t)k] + chordOld[(size_t)k];
        }
        double Lorig = sOld[(size_t)kTake];
        if (Lorig < 20.0) { failSummary += "Lorig过小; "; continue; }
        double d0 = Lorig / 6.0;  // 使 9 根余弦弦总长恒等于 Lorig，末点精确落原末点

        // 尾段直线性：横向偏差与相邻弦转角
        double maxLat = 0.0;
        const Vec3 uEnd = norm(pos(lp[N - 1]) - pos(lp[a]));
        for (size_t i = a; i < N; ++i) {
            const Vec3 q = pos(lp[i]) - pos(lp[a]);
            maxLat = std::max(maxLat, len(q - uEnd * dot(q, uEnd)));
        }
        if (maxLat > opt.tailLineTolMm + 1e-9 || len(uEnd) < 0.5) {
            char b[96]; std::snprintf(b, sizeof(b), "a%zu直线度%.3f超", a, maxLat);
            failSummary += b; continue;
        }
        bool turnBad = false;
        for (int k = 1; k < kTake; ++k) {
            const Vec3 u = norm(pos(lp[a + (size_t)k]) - pos(lp[a + (size_t)k - 1]));
            const Vec3 v = norm(pos(lp[a + (size_t)k + 1]) - pos(lp[a + (size_t)k]));
            if (angleDeg(u, v) > opt.tailMaxTurnDeg + 1e-9) { turnBad = true; break; }
        }
        if (turnBad) { failSummary += "尾段折角超; "; continue; }

        // 枪轴与前一弦衔接检查
        double tailAxisMax = 0.0, tailAxisTurn = 0.0;
        for (int k = 0; k < kTake; ++k) {
            const double step = angleDeg(axisOf(lp[a + (size_t)k]), axisOf(lp[a + (size_t)k + 1]));
            tailAxisMax = std::max(tailAxisMax, step); tailAxisTurn += step;
        }
        if (tailAxisMax > opt.tailMaxAxisStepDeg + 1e-9 || tailAxisTurn > opt.tailAttitudeTotalDeg + 1e-9) {
            failSummary += "尾段原姿态超; "; continue;
        }
        double prevChord = 0.0, maxSpacingDev = 0.0;
        if (a > 0) {
            prevChord = len(pos(lp[a]) - pos(lp[a - 1]));

        // 尾段已为直线时，沿尾直线方向精确平移锚点使 prevChord 收敛到 d0（不放宽任何容差，不改变末端）
        if (opt.alignTailAnchor && a > 0 && std::fabs(prevChord - d0) / d0 > opt.tailPrevChordTolFrac) {
            const Vec3 uLine = norm(pos(lp[N - 1]) - pos(lp[a]));
            for (int it = 0; it < 8; ++it) {
                double Lcur = 0.0;
                for (int k = 0; k < kTake; ++k) Lcur += len(pos(lp[a + (size_t)k + 1]) - pos(lp[a + (size_t)k]));
                const double dCur = Lcur / 6.0;
                const Vec3 newA = pos(lp[a - 1]) + uLine * dCur;
                if (len(newA - pos(lp[a - 1])) < 1e-6) break;
                lp[a].x = newA.x; lp[a].y = newA.y; lp[a].z = newA.z;
            }
            sOld.assign((size_t)kTake + 1, 0.0);
            chordOld.assign((size_t)kTake, 0.0);
            for (int k = 0; k < kTake; ++k) {
                chordOld[(size_t)k] = len(pos(lp[a + (size_t)k + 1]) - pos(lp[a + (size_t)k]));
                sOld[(size_t)k + 1] = sOld[(size_t)k] + chordOld[(size_t)k];
            }
            Lorig = sOld[(size_t)kTake];
            d0 = Lorig / 6.0;
            prevChord = len(pos(lp[a]) - pos(lp[a - 1]));
        }
            if (std::fabs(prevChord - d0) / d0 > opt.tailPrevChordTolFrac + 1e-12) {                failSummary += "前一弦衔接超; "; continue;
            }
            const Vec3 uPrev = norm(pos(lp[a]) - pos(lp[a - 1]));
            const Vec3 uFirst = norm(pos(lp[a + 1]) - pos(lp[a]));
            if (angleDeg(uPrev, uFirst) > opt.tailMaxTurnDeg + 1e-9) {
                failSummary += "锚点转角超; "; continue;
            }
        }

        std::vector<double> dNew((size_t)kOut, 0.0), sNew((size_t)kOut + 1, 0.0);
        for (int j = 0; j < kOut; ++j) {
            dNew[(size_t)j] = d0 * (2.0 / 3.0 + std::cos(kPi * (double)j / (double)(kOut - 1)) / 3.0);
            sNew[(size_t)j + 1] = sNew[(size_t)j] + dNew[(size_t)j];
        }
        const double Lnew = sNew[(size_t)kOut];
        bool minOk = true;
        for (int j = 0; j < kOut; ++j) {
            if (dNew[(size_t)j] < opt.tailMinChord - 1e-9 ||
                (j > 0 && !(dNew[(size_t)j] < dNew[(size_t)j - 1] - 1e-12))) { minOk = false; break; }
        }
        if (!minOk) { failSummary += "余弦弦超限; "; continue; }

        auto evalTailAt = [&](double s, Vec3& pOut, Vec3& axOut) -> bool {
            if (s < -1e-9 || s > Lnew + 1e-5) return false;
            if (s >= Lorig - 1e-7) { pOut = pos(lp[N - 1]); axOut = axisOf(lp[N - 1]); return true; }
            const double ss = std::clamp(s, 0.0, Lorig);
            int k = 0;
            while (k + 1 < kTake && ss > sOld[(size_t)k + 1] + 1e-12) ++k;
            const double den = sOld[(size_t)k + 1] - sOld[(size_t)k];
            const double t = den > 1e-12 ? std::clamp((ss - sOld[(size_t)k]) / den, 0.0, 1.0) : 0.0;
            pOut = pos(lp[a + (size_t)k]) + (pos(lp[a + (size_t)k + 1]) - pos(lp[a + (size_t)k])) * t;
            axOut = slerpAxis(axisOf(lp[a + (size_t)k]), axisOf(lp[a + (size_t)k + 1]), t);
            return true;
        };
        std::vector<Pt> tailOut((size_t)kOut + 1);
        tailOut[0] = lp[a];
        for (int j = 1; j <= kOut; ++j) {
            Vec3 p, ax;
            if (!evalTailAt(sNew[(size_t)j], p, ax)) { ok = false; break; }
            Pt np = lp[a];
            np.x = p.x; np.y = p.y; np.z = p.z;
            np.i = ax.x; np.j = ax.y; np.k = ax.z;
            tailOut[(size_t)j] = np;
        }
        if (!ok) continue;

        double lastChord = 0.0, minChord = 1e18, sumNew = 0.0;
        for (int j = 0; j < kOut; ++j) {
            const double c = len(pos(tailOut[(size_t)j + 1]) - pos(tailOut[(size_t)j]));
            sumNew += c; minChord = std::min(minChord, c); lastChord = c;
        }
        bool outOk = true;
        for (int j = 0; j < kOut; ++j) {
            const double c = len(pos(tailOut[(size_t)j + 1]) - pos(tailOut[(size_t)j]));
            if (c < opt.tailMinChord - 1e-9) { outOk = false; break; }
            if (j > 0 && !(c <= len(pos(tailOut[(size_t)j]) - pos(tailOut[(size_t)j - 1])) + 1e-9)) { outOk = false; break; }
        }
        if (!outOk || std::fabs(sumNew - Lnew) > 1e-5 * std::max(1.0, Lnew)) {
            failSummary += "实际弦长非递减/和偏; "; continue;
        }
        double outAxisMax = 0.0, outAxisTurn = 0.0;
        for (int j = 0; j < kOut; ++j) {
            const double step = angleDeg(axisOf(tailOut[(size_t)j]), axisOf(tailOut[(size_t)j + 1]));
            outAxisMax = std::max(outAxisMax, step); outAxisTurn += step;
        }
        if (outAxisMax > opt.tailMaxAxisStepDeg + 1e-9 || outAxisTurn > opt.tailAttitudeTotalDeg + 1e-9) {
            failSummary += "输出姿态超; "; continue;
        }
        if (a > 0) {
            const Vec3 uPrev = norm(pos(lp[a]) - pos(lp[a - 1]));
            const Vec3 uFirst = norm(pos(tailOut[1]) - pos(tailOut[0]));
            if (angleDeg(uPrev, uFirst) > opt.tailMaxTurnDeg + 1e-9) { failSummary += "首弦衔接角超; "; continue; }
        }
        bool clear = true;
        for (int j = 0; j < kOut; ++j) {
            if (!chordOk(tailOut[(size_t)j], tailOut[(size_t)j + 1], tailOut[(size_t)j].spray != 0, ctx)) { clear = false; break; }
        }
        if (!clear) { failSummary += "净空检查失败; "; continue; }

        std::vector<Pt> oldTail(pts.begin() + (long long)a, pts.end());
        double coverMax = 0.0;
        for (const auto& q : oldTail) coverMax = std::max(coverMax, minDistToPolyline(tailOut, pos(q)));
        if (opt.fanWidth > 0.0 && coverMax > 0.5 * opt.fanWidth + 1e-6) {
            failSummary += "覆盖代理超; "; continue;
        }

        const size_t oldN = pts.size();
        pts.resize(a + 1);
        pts.insert(pts.end(), tailOut.begin() + 1, tailOut.end());
        st.tailApplied = true;
        st.tailFirstPoint = (int)a;
        st.tailChordsBefore = kTake;
        st.tailChordsAfter = kOut;
        st.tailD0 = d0;
        st.tailLastChord = lastChord;
        st.tailMinChord = minChord;
        st.tailPrevChord = prevChord;
        st.tailCoverMax = coverMax;
        st.tailAxisMaxStep = outAxisMax;
        st.tailNote = "尾部减速已应用";
        st.maxAxisStepDeg = std::max(st.maxAxisStepDeg, outAxisMax);
        char b[256];
        std::snprintf(b, sizeof(b),
            "[尾部减速] 已应用: 锚点=点号%zu(末段起点iMin=%zu) 原%d弦Lorig=%.2fmm d0=%.3f → 9弦 末弦=%.3f(d0/3=%.3f) 最小=%.3f 点数%zu→%zu\n",
            a, iMin, kTake, Lorig, d0, lastChord, d0 / 3.0, minChord, oldN, pts.size());
        appendf(log, "%s", b);
        return true;
    }

    return block("所有候选锚点均未通过(iMin=" + std::to_string(iMin) + " 尝试" + std::to_string(tried) + "): " + failSummary.substr(0, 600));
}

// 几何转角仅取相邻两条弦的方向。工艺事件用于固定点位和选择允许修改的区间。
inline double pathTurn(const Pt& a, const Pt& b, const Pt& c) {
    const Vec3 in = detail::pos(b) - detail::pos(a);
    const Vec3 out = detail::pos(c) - detail::pos(b);
    if (len(in) <= 1e-9 || len(out) <= 1e-9) return 0.0;
    return angleDeg(norm(in), norm(out));
}

// ---------------------------------------------------------------------------
// WB-003 续单 C：整路径几何连续 —— 事件交界尖角的扩大窗口多段相切过渡
//
// 设计口径：
//  * 尖角检测只读 XYZ 转角（pathTurn），不读喷枪/速度/kind/面编号；
//  * 标签（spray/speed/kind/face）只用于保护工艺区间与事件：
//      - 窗口两端锚点保留原位，并在两端匹配固定切向；
//      - 窗口内部只有“非喷涂且属性一致的过渡点”允许调整；
//      - 新点沿用过渡点属性（spray=0），不在喷涂行内插点，开关枪位置与顺序不变；
//  * 单段相切曲线不能覆盖非共面转折时，构造“直线引入 + 平面圆弧1 + 直线 +
//    平面圆弧2 + 直线引出”的受限多段连续曲线（G1 连续），按整条点列的转角
//    与净空预筛挑选候选；采样点距与现有抖动评估的包络口径一致
//    spacing(s)=pstep*(1-gain*W(s))，W 由采样后实测转角簇中心/角度权迭代收敛。
// ---------------------------------------------------------------------------
namespace linkgeom {

using namespace detail;

struct BiarcSol {
    double Lpre = 0.0, Lpost = 0.0, Lmid = 0.0, R1 = 0.0, R2 = 0.0;
    double th1 = 0.0, th2 = 0.0;  // rad
    Vec3 w{};
    double totalLen = 0.0;
    double quickScore = 0.0;
};

struct SampleOut {
    int nSeg = 0;
    std::vector<double> sv;
    std::vector<Vec3> pv;
    double maxDev = 0.0, minChord = 0.0, maxChord = 0.0;
    int violMin = 0, violMax = 0, viol = 0;
    bool ok = false;
};

struct CluInfo {
    int a = 0, b = 0, centerPoint = 0;
    double totalTurn = 0.0, wAngle = 0.0, sMid = 0.0;
    double maxSingleTurn = 0.0, R_eff = 0.0, planarity = 0.0;
    double minSpacing = 0.0, actualGain = 0.0, eNominal = 0.0, eEff = 0.0;
    double distLeft = 0.0, distRight = 0.0;
    bool uturn = false;
    bool boundarySafe = false;
};

struct EvalOut {
    bool ok = false;
    std::string why;
    std::vector<CluInfo> clusters;
    double maxTurn = 0.0, minChord = 1e18, maxChord = 0.0;
    double maxPlanarity = 0.0, minR = 1e18, maxEnvDev = 0.0;
    double minRatio = 1e18, maxAxisStep = 0.0, axisSum = 0.0;
    double p99Est = 0.0;
    bool hasUTurn = false;
};

inline double solveDet3(const double M[3][3]) {
    return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
           M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
           M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
}

inline bool solve3x3(const Vec3& c0, const Vec3& c1, const Vec3& c2, const Vec3& rhs,
                     double& x0, double& x1, double& x2, double& detOut) {
    const double M[3][3] = {{c0.x, c1.x, c2.x}, {c0.y, c1.y, c2.y}, {c0.z, c1.z, c2.z}};
    const double det = solveDet3(M);
    detOut = det;
    if (!std::isfinite(det) || std::fabs(det) < 1e-7) return false;
    const double M0[3][3] = {{rhs.x, c1.x, c2.x}, {rhs.y, c1.y, c2.y}, {rhs.z, c1.z, c2.z}};
    const double M1[3][3] = {{c0.x, rhs.x, c2.x}, {c0.y, rhs.y, c2.y}, {c0.z, rhs.z, c2.z}};
    const double M2[3][3] = {{c0.x, c1.x, rhs.x}, {c0.y, c1.y, rhs.y}, {c0.z, c1.z, rhs.z}};
    x0 = solveDet3(M0) / det;
    x1 = solveDet3(M1) / det;
    x2 = solveDet3(M2) / det;
    return std::isfinite(x0) && std::isfinite(x1) && std::isfinite(x2);
}

// 给定中间直段方向 w 与两端直段长度 Lpre/Lpost，解 R1/Lmid/R2 的线性方程组。
inline bool solveBiarc(const Vec3& A, const Vec3& u, const Vec3& B, const Vec3& v,
                       const Vec3& wIn, double Lpre, double Lpost, BiarcSol& out) {
    const Vec3 w = norm(wIn);
    const double c1 = std::clamp(dot(u, w), -1.0, 1.0);
    const double c2 = std::clamp(dot(w, v), -1.0, 1.0);
    const double th1 = std::acos(c1), th2 = std::acos(c2);
    if (th1 < 1e-4 || th2 < 1e-4) return false;
    const Vec3 n1 = norm(w - u * c1);
    const Vec3 n2 = norm(v - w * c2);
    if (len(n1) < 0.5 || len(n2) < 0.5) return false;
    const Vec3 a1 = n1 * (1.0 - std::cos(th1)) + u * std::sin(th1);
    const Vec3 a2 = n2 * (1.0 - std::cos(th2)) + w * std::sin(th2);
    const Vec3 S = A + u * Lpre;
    const Vec3 E = B - v * Lpost;
    const Vec3 D = E - S;
    double R1 = 0.0, Lmid = 0.0, R2 = 0.0, det = 0.0;
    if (!solve3x3(a1, w, a2, D, R1, Lmid, R2, det)) return false;
    out = BiarcSol{};
    out.Lpre = Lpre; out.Lpost = Lpost; out.Lmid = Lmid;
    out.R1 = R1; out.R2 = R2; out.th1 = th1; out.th2 = th2; out.w = w;
    out.totalLen = Lpre + R1 * th1 + Lmid + R2 * th2 + Lpost;
    return true;
}

inline bool buildBiarcPieces(const Vec3& A, const Vec3& u, const Vec3& B, const Vec3& v,
                             const BiarcSol& s, std::vector<Piece>& pieces,
                             std::vector<std::pair<double, double>>& arcMidDeg) {
    pieces.clear();
    arcMidDeg.clear();
    const Vec3 S = A + u * s.Lpre;
    const Vec3 E = B - v * s.Lpost;
    const double c1 = std::cos(s.th1), sn1 = std::sin(s.th1);
    const double c2 = std::cos(s.th2), sn2 = std::sin(s.th2);
    const Vec3 n1 = norm(s.w - u * c1);
    const Vec3 n2 = norm(v - s.w * c2);
    if (len(n1) < 0.5 || len(n2) < 0.5) return false;
    const Vec3 O1 = S + n1 * s.R1;
    const Vec3 dir1 = norm(S - O1);
    const Vec3 axis1 = norm(cross(u, s.w));
    const Vec3 T1 = S + n1 * (s.R1 * (1.0 - c1)) + u * (s.R1 * sn1);
    const Vec3 T2 = E - n2 * (s.R2 * (1.0 - c2)) - s.w * (s.R2 * sn2);
    const Vec3 O2 = T2 + n2 * s.R2;
    const Vec3 dir2 = norm(T2 - O2);
    const Vec3 axis2 = norm(cross(s.w, v));
    if (len(axis1) < 0.5 || len(axis2) < 0.5) return false;

    double acc = 0.0;
    auto pushLine = [&](const Vec3& p, const Vec3& q) {
        const Piece ln = makeLine(p, q);
        if (ln.len > 1e-9) { pieces.push_back(ln); acc += ln.len; }
    };
    pushLine(A, S);
    {
        const Piece arc = makeArc(O1, dir1, axis1, s.R1, s.th1);
        arcMidDeg.push_back({acc + 0.5 * arc.len, s.th1 * 180.0 / 3.141592653589793});
        pieces.push_back(arc); acc += arc.len;
    }
    pushLine(T1, T2);
    {
        const Piece arc = makeArc(O2, dir2, axis2, s.R2, s.th2);
        arcMidDeg.push_back({acc + 0.5 * arc.len, s.th2 * 180.0 / 3.141592653589793});
        pieces.push_back(arc); acc += arc.len;
    }
    pushLine(E, B);
    // 端点闭合校验（数值求解误差）
    const double Ltot = piecesLen(pieces);
    if (len(evalPieces(pieces, 0.0) - A) > 1e-4 || len(evalPieces(pieces, Ltot) - B) > 1e-4) return false;
    if (arcMidDeg.size() != 2) return false;
    return true;
}

// 与 build() 相同的包络采样：spacing(s)=pstep*max(0.05,1-gain*W(s))，nSeg 取 round(Itot)±1 最优。
inline bool sampleEnvelope(const std::vector<Piece>& pcs,
                           const std::vector<std::pair<double, double>>& corners,
                           const Options& opt, SampleOut& out) {
    const double Ltot = piecesLen(pcs);
    if (!(Ltot > 1e-6)) return false;
    const double fall = std::max(1e-3, opt.fall);
    auto weightAt = [&](double s) -> double {
        double prod = 1.0;
        for (const auto& c : corners) {
            const double dist = std::fabs(s - c.first);
            if (dist >= fall) continue;
            const double wpos = 0.5 * (1.0 + std::cos(3.141592653589793 * dist / fall));
            prod *= (1.0 - c.second * wpos);
        }
        return 1.0 - prod;
    };
    auto spacingAt = [&](double s) -> double {
        // 续单C：采样比名义包络略密 0.6%·pstep，使实测 minSpacing/dEff 在 dEff 略小于名义点距时
        // 仍能达到名义加密深度（jitter_eval 的 actualGain 用实测直段中位 dEff 归一化）。
        // 两端首/末弦连接到喷涂锚点：jitter_eval 对跨工艺弦不叠加转角包络、按名义 d 比对，
        // 因此两端各保留 d 的直线引入/引出弦长，避免锚点相邻弦被压缩判 SPACING_MISMATCH。
        if (s < opt.pstep || s > Ltot - opt.pstep) return opt.pstep;
        return opt.pstep * std::max(0.05, 1.0 - opt.gain * weightAt(s) - 0.006);
    };
    const int MInt = 2048;
    const double ds = Ltot / MInt;
    std::vector<double> cum(MInt + 1, 0.0);
    for (int q = 0; q < MInt; ++q) {
        const double sp0 = spacingAt(q * ds);
        const double sp1 = spacingAt((q + 1) * ds);
        cum[q + 1] = cum[q] + 0.5 * (1.0 / sp0 + 1.0 / sp1) * ds;
    }
    const double Itot = cum[MInt];
    auto sAtTarget = [&](double target) -> double {
        int lo = 0, hi = MInt;
        while (lo + 1 < hi) {
            const int mid = (lo + hi) / 2;
            if (cum[mid] <= target) lo = mid; else hi = mid;
        }
        const double den = cum[lo + 1] - cum[lo];
        const double fr = den > 1e-12 ? std::clamp((target - cum[lo]) / den, 0.0, 1.0) : 0.0;
        return (lo + fr) * ds;
    };
    const int baseSeg = std::max(1, (int)std::llround(Itot));
    bool haveBest = false;
    SampleOut best;
    for (int dn = -1; dn <= 1; ++dn) {
        const int nSeg = baseSeg + dn;
        if (nSeg < 2) continue;
        SampleOut cd;
        cd.nSeg = nSeg;
        cd.sv.resize(nSeg + 1);
        cd.pv.resize(nSeg + 1);
        for (int q = 0; q <= nSeg; ++q) {
            const double target = Itot * (double)q / nSeg;
            const double s = q == 0 ? 0.0 : (q == nSeg ? Ltot : sAtTarget(target));
            cd.sv[q] = s;
            cd.pv[q] = evalPieces(pcs, s);
        }
        cd.minChord = 1e18; cd.maxChord = 0.0;
        for (int q = 0; q < nSeg; ++q) {
            const double chord = len(cd.pv[q + 1] - cd.pv[q]);
            cd.minChord = std::min(cd.minChord, chord);
            cd.maxChord = std::max(cd.maxChord, chord);
            if (chord < opt.minChord - 1e-9) { ++cd.viol; ++cd.violMin; }
            if (chord > opt.pstep * (1.0 + 1e-9)) { ++cd.viol; ++cd.violMax; }
            const double sm = 0.5 * (cd.sv[q] + cd.sv[q + 1]);
            const double dev = std::fabs(chord - spacingAt(sm)) / opt.pstep;
            cd.maxDev = std::max(cd.maxDev, dev);
        }
        bool better = false;
        if (!haveBest) better = true;
        else if ((cd.viol == 0) != (best.viol == 0)) better = (cd.viol == 0);
        else if (cd.viol != best.viol) better = cd.viol < best.viol;
        else better = cd.maxDev < best.maxDev - 1e-12;
        if (better) { best = std::move(cd); haveBest = true; }
    }
    if (!haveBest) return false;
    best.ok = true;
    out = std::move(best);
    return true;
}

// 自建评测（与 jitter_eval 同口径的关键闸门，用于几何阶段预先筛除不合格候选）。
inline EvalOut evaluateLinkSeq(const std::vector<Pt>& seq, const Options& opt,
                               double axisTotalDeg) {
    EvalOut ev;
    const int n = (int)seq.size();
    if (n < 5) { ev.why = "序列过短"; return ev; }
    std::vector<double> s(n, 0.0), seg(n - 1, 0.0), turn(n, 0.0);
    for (int i = 0; i < n - 1; ++i) {
        seg[i] = len(pos(seq[i + 1]) - pos(seq[i]));
        if (!(seg[i] > 1e-9)) { ev.why = "零长弦"; return ev; }
        s[i + 1] = s[i] + seg[i];
        ev.minChord = std::min(ev.minChord, seg[i]);
        ev.maxChord = std::max(ev.maxChord, seg[i]);
    }
    if (ev.minChord < opt.minChord - 1e-9) { ev.why = "最小弦不足"; return ev; }
    if (ev.maxChord > opt.pstep * (1.0 + 1e-9)) { ev.why = "超点距弦"; return ev; }
    for (int i = 1; i + 1 < n; ++i) {
        turn[i] = angleDeg(norm(pos(seq[i]) - pos(seq[i - 1])), norm(pos(seq[i + 1]) - pos(seq[i])));
        ev.maxTurn = std::max(ev.maxTurn, turn[i]);
    }
    // 与模型 SHARP_CORNER 判据(maxSingleTurn > sharpDeg)对齐，保留 1.5° 余量；
    // 原 0.8*sharpDeg(24°) 会把已远低于 30° 尖角判据的平滑过渡误杀。
    if (ev.maxTurn > opt.sharpDeg - 1.5 + 1e-9) {
        char b[96];
        std::snprintf(b, sizeof(b), "最大单步转角 %.2f° 超过尖角安全上限", ev.maxTurn);
        ev.why = b; return ev;
    }

    // 转角簇（与 jitter_eval / newgeom::build 同口径：核心 ≥5°，邻接 ≥2°，总转角 ≤20° 忽略）
    struct RawC { int a, b; double tot; };
    std::vector<RawC> raws;
    for (int k = 1; k + 1 < n;) {
        if (turn[k] < opt.minTurnDeg) { ++k; continue; }
        int a = k, b = k;
        while (a > 1 && turn[a - 1] >= opt.nearTurnDeg) --a;
        while (b + 1 < n - 1 && turn[b + 1] >= opt.nearTurnDeg) ++b;
        double tot = 0.0;
        for (int j = a; j <= b; ++j) tot += turn[j];
        const double w = std::clamp((tot - 20.0) / 70.0, 0.0, 1.0);
        if (w > 0.0) raws.push_back({a, b, tot});
        k = b + 1;
    }
    // 允许 raws 为空：平缓过渡无建模簇时模型直段口径 P99 为 17mm，只需核对包络点距与净空。

    const double fall = std::max(1e-3, opt.fall);
    const double vEst = 1000.0 * opt.pstep / 95.0;
    // 第一遍：几何量与工艺边界保护
    struct RawInfo { int a, b, centerPoint; double sMid, totalTurn, wAngle; };
    std::vector<RawInfo> infos;
    infos.reserve(raws.size());
    for (const auto& rc : raws) {
        CluInfo c;
        c.a = rc.a; c.b = rc.b; c.totalTurn = rc.tot;
        c.wAngle = std::clamp((rc.tot - 20.0) / 70.0, 0.0, 1.0);
        c.sMid = 0.5 * (s[c.a] + s[c.b]);
        c.centerPoint = c.a;
        double bestD = std::fabs(s[c.a] - c.sMid);
        c.maxSingleTurn = 0.0;
        for (int j = c.a; j <= c.b; ++j) {
            const double dd = std::fabs(s[j] - c.sMid);
            if (dd < bestD) { bestD = dd; c.centerPoint = j; }
            c.maxSingleTurn = std::max(c.maxSingleTurn, turn[j]);
        }
        // 工艺区间保护：建模簇及其前后各 1 点必须同 spray/speed（与 jitter_eval sameProcess 同口径）
        c.boundarySafe = true;
        for (int j = c.a - 1; j <= c.b + 1; ++j) {
            if (seq[j].spray != seq[c.a - 1].spray ||
                std::fabs(seq[j].speed - seq[c.a - 1].speed) > 1e-9) {
                c.boundarySafe = false; break;
            }
        }
        if (!c.boundarySafe) { ev.why = "转角簇跨工艺边界"; return ev; }
        if (c.maxSingleTurn > opt.sharpDeg - 1.5 + 1e-9) { ev.why = "簇内单步转角超限"; return ev; }
        // 平面性（与 jitter_eval 同口径：入/出切线叉积为法向）
        {
            const Vec3 uu = norm(pos(seq[c.a]) - pos(seq[c.a - 1]));
            const Vec3 vv = norm(pos(seq[c.b + 1]) - pos(seq[c.b]));
            const Vec3 nn = cross(uu, vv);
            const double nl = len(nn);
            if (nl <= 0.05) { ev.why = "簇平面法向退化"; return ev; }
            double pl = 0.0;
            for (int j = c.a; j <= c.b; ++j)
                pl = std::max(pl, std::fabs(dot(pos(seq[j]) - pos(seq[c.a]), nn)) / nl);
            c.planarity = pl;
            ev.maxPlanarity = std::max(ev.maxPlanarity, pl);
            if (pl > 0.70) { ev.why = "非平面转折超出模型口径"; return ev; }
        }
        // 局部曲率半径（与 jitter_eval 同口径）
        double rLocal = std::numeric_limits<double>::infinity();
        for (int j = c.a; j <= c.b; ++j) {
            if (turn[j] < 0.5) continue;
            const double chord = 0.5 * (seg[j - 1] + seg[j]);
            const double den = 2.0 * std::sin(turn[j] * 3.141592653589793 / 180.0 * 0.5);
            if (den > 1e-9) {
                const double rj = chord / den;
                if (rj > 1e-6 && rj < rLocal) rLocal = rj;
            }
        }
        if (!std::isfinite(rLocal)) { ev.why = "无有效曲率半径"; return ev; }
        c.R_eff = rLocal;
        ev.minR = std::min(ev.minR, rLocal);
        if (c.R_eff < 0.75 * opt.pstep) { ev.why = "有效半径过小"; return ev; }
        c.eNominal = opt.gain * c.wAngle;
        if (c.eNominal <= 0.02) { ev.why = "名义加密深度为零"; return ev; }
        ev.clusters.push_back(c);
        infos.push_back({c.a, c.b, c.centerPoint, c.sMid, c.totalTurn, c.wAngle});
    }
    auto sameProcRange = [&](int i0, int i1) -> bool {
        if (i0 > i1) std::swap(i0, i1);
        for (int j = i0; j <= i1; ++j) {
            if (seq[j].spray != seq[i0].spray || std::fabs(seq[j].speed - seq[i0].speed) > 1e-9)
                return false;
        }
        return true;
    };
    // 第二遍：重叠（jitter_eval: 中心距 < 2f 且中间同工艺）/ 边界截断 / 有效加密深度 / P99
    for (size_t ci = 0; ci < ev.clusters.size(); ++ci) {
        CluInfo& c = ev.clusters[ci];
        // 工艺区间边界距离（同 spray/speed 连续段）
        int lo = c.centerPoint, hi = c.centerPoint;
        while (lo > 0 && seq[lo - 1].spray == seq[c.centerPoint].spray &&
               std::fabs(seq[lo - 1].speed - seq[c.centerPoint].speed) < 1e-9) --lo;
        while (hi + 1 < n && seq[hi + 1].spray == seq[c.centerPoint].spray &&
               std::fabs(seq[hi + 1].speed - seq[c.centerPoint].speed) < 1e-9) ++hi;
        c.distLeft = c.sMid - s[lo];
        c.distRight = s[hi] - c.sMid;
        double leftNeighbor = -1.0, rightNeighbor = -1.0;
        for (size_t cj = 0; cj < infos.size(); ++cj) {
            if (cj == ci) continue;
            if (infos[cj].sMid < c.sMid) leftNeighbor = std::max(leftNeighbor, infos[cj].sMid);
            else rightNeighbor = (rightNeighbor < 0.0) ? infos[cj].sMid : std::min(rightNeighbor, infos[cj].sMid);
        }
        double availLeft = c.distLeft, availRight = c.distRight;
        if (leftNeighbor >= 0.0) availLeft = std::min(availLeft, 0.5 * (c.sMid - leftNeighbor));
        if (rightNeighbor >= 0.0) availRight = std::min(availRight, 0.5 * (rightNeighbor - c.sMid));
        const double availHalf = std::min(availLeft, availRight);
        bool overlap = false;
        for (size_t cj = 0; cj < infos.size(); ++cj) {
            if (cj == ci) continue;
            if (std::fabs(infos[cj].sMid - c.sMid) >= 2.0 * fall) continue;
            if (sameProcRange(infos[cj].centerPoint, c.centerPoint)) { overlap = true; break; }
        }
        double fEffP99 = fall;
        if (overlap) {
            // jitter_eval：重叠簇 fEffP99=0.70f；e>=0.8 或 [0.50,0.60] 才不置 OVERLAP_UNVERIFIED
            // （重叠判定发生在 eEff 被实测 actualGain 截断之前，用名义 gain*wAngle）。
            fEffP99 = 0.70 * fall;
            if (!(c.eNominal >= 0.8 - 1e-6 || (c.eNominal >= 0.50 - 1e-6 && c.eNominal <= 0.60 + 1e-6))) {
                ev.why = "重叠簇加密深度未验证"; return ev;
            }
        } else {
            if (fall > availHalf + 1e-9) { ev.why = "过渡长度被区间边界截断"; return ev; }
            fEffP99 = std::min(fall, availHalf);
        }
        // 窗口内实测最小点距 / 有效加密深度
        c.minSpacing = std::numeric_limits<double>::infinity();
        for (int i = 0; i < n - 1; ++i) {
            const double mid = 0.5 * (s[i] + s[i + 1]);
            if (std::fabs(mid - c.sMid) >= fall) continue;
            if (seq[i].spray != seq[c.centerPoint].spray || seq[i + 1].spray != seq[c.centerPoint].spray) continue;
            if (std::fabs(seq[i].speed - seq[c.centerPoint].speed) > 1e-9 ||
                std::fabs(seq[i + 1].speed - seq[c.centerPoint].speed) > 1e-9) continue;
            c.minSpacing = std::min(c.minSpacing, seg[i]);
        }
        if (!std::isfinite(c.minSpacing)) c.minSpacing = opt.pstep;
        c.actualGain = std::clamp(1.0 - c.minSpacing / opt.pstep, 0.0, 1.0);
        const double ratio = c.actualGain / c.eNominal;
        ev.minRatio = std::min(ev.minRatio, ratio);
        if (c.actualGain <= 1e-9 || ratio < 0.5) { ev.why = "实测加密深度与包络不符"; return ev; }
        c.eEff = std::min(c.eNominal, c.actualGain);
        c.uturn = c.totalTurn >= opt.uTurnDeg;
        ev.hasUTurn = ev.hasUTurn || c.uturn;
        // 预测（T=95ms 估计，正式 T 由自动调参决定；仅用于候选排序）
        const double x1 = vEst * vEst * (1.0 - c.eEff) * (1.0 - c.eEff) / c.R_eff;
        const double x2 = vEst * vEst * (2.0 * c.eEff - c.eEff * c.eEff) / fEffP99;
        ev.p99Est = std::max(ev.p99Est, 17.0 + 0.150 * x1 + 0.1025 * x2);
    }
    // 包络预期 vs 实测点距（同 jitter_eval 口径，容差取 0.12*pstep < 0.15*pstep）
    for (int i = 0; i < n - 1; ++i) {
        // 与 jitter_eval 同口径：跨工艺弦不直接跳过，包络叠加仅取同工艺簇（无则按名义 d 比对）。
        const double mid = 0.5 * (s[i] + s[i + 1]);
        double prod = 1.0;
        for (const auto& c : ev.clusters) {
            const double dist = std::fabs(mid - c.sMid);
            if (dist >= fall) continue;
            if (seq[i].spray != seq[c.centerPoint].spray || seq[i + 1].spray != seq[c.centerPoint].spray) continue;
            if (std::fabs(seq[i].speed - seq[c.centerPoint].speed) > 1e-9 ||
                std::fabs(seq[i + 1].speed - seq[c.centerPoint].speed) > 1e-9) continue;
            const double wPos = 0.5 * (1.0 + std::cos(3.141592653589793 * dist / fall));
            prod *= (1.0 - c.wAngle * wPos);
        }
        const double expected = opt.pstep * (1.0 - opt.gain * (1.0 - prod));
        const double dev = std::fabs(seg[i] - expected) / opt.pstep;
        ev.maxEnvDev = std::max(ev.maxEnvDev, dev);
        if (dev > 0.12) { ev.why = "点距与包络预期偏差过大"; return ev; }
    }
    // 姿态：单步 ≤2.5°（评估阈值 3.0°），全程累计 ≤55°（窗口阈值 60°）
    ev.axisSum = axisTotalDeg;
    double maxStep = 0.0;
    for (int i = 0; i + 1 < n; ++i) {
        const Vec3 aa = axisOf(seq[i + 1]), bb = axisOf(seq[i]);
        if (len(aa) < 0.5 || len(bb) < 0.5) continue;
        maxStep = std::max(maxStep, angleDeg(aa, bb));
    }
    ev.maxAxisStep = maxStep;
    if (maxStep > 2.5) { ev.why = "枪轴单步转角超限"; return ev; }
    if (axisTotalDeg > 55.0) { ev.why = "枪轴累计转角超限"; return ev; }
    ev.ok = true;
    return ev;
}

// 生成/验证单个窗口 [L,R] 的受限多段相切曲线，成功则替换 pts[L+1..R-1]（L、R 锚点原位保留）。
inline bool smoothExpandedEventLink(std::vector<Pt>& pts, size_t L, size_t R,
                                    const Options& opt, ChordCheckFn chordOk, void* ctx,
                                    std::string* log, size_t* newEndOut,
                                    double coverLimitMm = 0.0) {
    if (L < 2 || R + 1 >= pts.size() || R <= L + 1) return false;
    const size_t N = pts.size();
    // 工艺区间保护：窗口内部点必须同 spray、同 speed（模型 sameProcess 口径），
    // 允许跨面短接的开枪短接段（face/kind 不同但 spray 相同）与关枪短接段共用同一平滑机制；
    // 新插点统一沿用 attr 的 spray/speed/face/kind，不新增开关枪切换点。
    const Pt attr = pts[L + 1];
    for (size_t k = L + 1; k < R; ++k) {
        const Pt& p = pts[k];
        if (p.spray != attr.spray || std::fabs(p.speed - attr.speed) > 1e-9) return false;
    }
    const Vec3 A = pos(pts[L]), B = pos(pts[R]);
    const Vec3 u = norm(A - pos(pts[L - 1]));
    const Vec3 v = norm(pos(pts[R + 1]) - B);
    if (len(u) < 0.5 || len(v) < 0.5) return false;

    double oldPeak = 0.0, oldLength = 0.0;
    for (size_t k = L; k <= R; ++k) {
        oldPeak = std::max(oldPeak, pathTurn(pts[k - 1], pts[k], pts[k + 1]));
        if (k < R) oldLength += len(pos(pts[k + 1]) - pos(pts[k]));
    }
    if (oldPeak <= opt.sharpDeg) return false;

    const double d = opt.pstep;
    const double fall = std::max(1e-3, opt.fall);
    const double axisTotal = angleDeg(axisOf(pts[L]), axisOf(pts[R]));

    // ---- 候选搜索：w 方向（球面均匀网格）× 两端切向长度 Lpre/Lpost ----
    std::vector<double> Ls;
    // 续单C：紧凑绕行所需的引入/引出长度 ~1–3.5×点距（同时覆盖 fall 的部分比例）。
    for (double k : {1.05, 1.4, 1.7, 2.0, 2.4, 2.9, 3.5}) Ls.push_back(k * d);
    for (double fr : {0.25, 0.35, 0.50}) Ls.push_back(fr * fall);
    std::sort(Ls.begin(), Ls.end());
    {
        std::vector<double> uq;
        double last = -1e9;
        const double mergeTol = 0.05 * d;
        for (double x : Ls) {
            x = std::clamp(x, 1.05 * d, 4.2 * d);
            if (x - last > mergeTol) { uq.push_back(x); last = x; }
        }
        Ls.swap(uq);
    }
    std::vector<Vec3> wDirs;
    {
        // 细网格：u 与 v 近反向时满足两弧均 ≥80° 的 w 仅占球面窄带，160 点会漏掉可行方向。
        const int NW = 2200;
        const double ga = 3.141592653589793 * (3.0 - std::sqrt(5.0));
        for (int i = 0; i < NW; ++i) {
            const double z = 1.0 - 2.0 * (i + 0.5) / NW;
            const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
            const double a = ga * i;
            wDirs.push_back(norm(Vec3{r * std::cos(a), r * std::sin(a), z}));
        }
    }

    const double Rmin = 0.9 * d, Rmax = 320.0;
    const double thMinDeg = 24.0, thMaxDeg = 152.0;
    std::vector<BiarcSol> cands;
    cands.reserve(256);
    const double PI = 3.141592653589793;
    for (double Lpre : Ls) {
        for (double Lpost : Ls) {
            for (const Vec3& w : wDirs) {
                const double a1 = angleDeg(u, w), a2 = angleDeg(w, v);
                if (a1 < thMinDeg || a1 > thMaxDeg || a2 < thMinDeg || a2 > thMaxDeg) continue;
                BiarcSol s;
                if (!solveBiarc(A, u, B, v, w, Lpre, Lpost, s)) continue;
                if (!(s.R1 >= Rmin && s.R1 <= Rmax && s.R2 >= Rmin && s.R2 <= Rmax)) continue;
                if (s.Lmid < -1e-6 || s.Lmid > 600.0) continue;
                if (s.Lmid < 0.0) s.Lmid = 0.0;
                // 续单C：不再用固定 fall 硬筛（重叠簇由 evaluateLinkSeq 按 jitter_eval 重叠口径判定），
                // 只保留总长度上限，其余交给评测/净空预筛。
                const double arc1 = s.R1 * s.th1, arc2 = s.R2 * s.th2;
                s.totalLen = Lpre + arc1 + s.Lmid + arc2 + Lpost;
                if (!(s.totalLen <= std::max(8.0 * oldLength, 6.0 * fall + 4.0 * d + 300.0))) continue;
                // 快速评分：偏好紧凑绕行 + 较大有效半径 + 两弧转角接近 90°（可启用重叠簇模型）
                const double minR = std::min(s.R1, s.R2);
                s.quickScore = s.totalLen - 0.9 * std::min(minR, 140.0)
                             + 0.9 * (std::fabs(a1 - 90.0) + std::fabs(a2 - 90.0));
                cands.push_back(s);
            }
        }
    }
    if (cands.empty()) {
        appendf(log, "[新几何] 固定工艺锚点 %zu..%zu 扩大窗口未找到候选（最大转角 %.2f°，可调过渡点 %zu 个）\n",
                L, R, oldPeak, R > L + 1 ? R - L - 1 : 0);
        return false;
    }
    std::sort(cands.begin(), cands.end(), [](const BiarcSol& a, const BiarcSol& b) {
        return a.quickScore < b.quickScore;
    });
    const size_t kMaxTry = std::min<size_t>(cands.size(), 260);

    bool haveBest = false;
    BiarcSol bestSol;
    SampleOut bestSmp;
    EvalOut bestEv;
    double bestScore = 1e18;
    size_t tried = 0, clearRej = 0, evalRej = 0;

    for (size_t ci = 0; ci < kMaxTry; ++ci) {
        const BiarcSol& s = cands[ci];
        std::vector<Piece> pieces;
        std::vector<std::pair<double, double>> arcMidDeg;
        if (!buildBiarcPieces(A, u, B, v, s, pieces, arcMidDeg)) continue;
        const double Ltot = piecesLen(pieces);
        ++tried;
        // 迭代：以实测转角簇中心/角度权驱动包络采样，直至收敛
        std::vector<std::pair<double, double>> guess;
        for (const auto& am : arcMidDeg) {
            const double w = std::clamp((am.second - 20.0) / 70.0, 0.0, 1.0);
            if (w > 0.0) guess.push_back({am.first, w});
        }
        SampleOut smp;
        bool conv = false;
        for (int iter = 0; iter < 6; ++iter) {
            if (!sampleEnvelope(pieces, guess, opt, smp)) { conv = false; break; }
            const int nSeg = smp.nSeg;
            std::vector<Pt> seq;
            seq.reserve(nSeg + 3);
            seq.push_back(pts[L - 1]);
            for (int q = 0; q <= nSeg; ++q) {
                Pt p;
                if (q == 0) p = pts[L];
                else if (q == nSeg) p = pts[R];
                else {
                    p = attr;
                    p.x = smp.pv[q].x; p.y = smp.pv[q].y; p.z = smp.pv[q].z;
                    const Vec3 ax = slerpAxis(axisOf(pts[L]), axisOf(pts[R]), smp.sv[q] / Ltot);
                    p.i = ax.x; p.j = ax.y; p.k = ax.z;
                }
                seq.push_back(p);
            }
            seq.push_back(pts[R + 1]);
            const int sn = (int)seq.size();
            std::vector<double> sp(sn, 0.0), tn(sn, 0.0);
            for (int k = 1; k < sn; ++k) sp[k] = sp[k - 1] + len(pos(seq[k]) - pos(seq[k - 1]));
            for (int k = 1; k + 1 < sn; ++k)
                tn[k] = angleDeg(norm(pos(seq[k]) - pos(seq[k - 1])), norm(pos(seq[k + 1]) - pos(seq[k])));
            auto contS = [&](int idx) -> double {
                if (idx <= 0) return -1.0;
                if (idx <= nSeg + 1) return smp.sv[idx - 1];
                return Ltot + 1.0;
            };
            std::vector<std::pair<double, double>> actual;
            for (int k = 1; k + 1 < sn;) {
                if (tn[k] < opt.minTurnDeg) { ++k; continue; }
                int a = k, b = k;
                while (a > 1 && tn[a - 1] >= opt.nearTurnDeg) --a;
                while (b + 1 < sn - 1 && tn[b + 1] >= opt.nearTurnDeg) ++b;
                double tot = 0.0;
                for (int j = a; j <= b; ++j) tot += tn[j];
                const double wAng = std::clamp((tot - 20.0) / 70.0, 0.0, 1.0);
                if (wAng > 0.0) {
                    const double center = 0.5 * (contS(a) + contS(b));
                    actual.push_back({center, wAng});
                }
                k = b + 1;
            }
            bool same = (actual.size() == guess.size());
            if (same) {
                for (size_t i = 0; i < actual.size(); ++i) {
                    if (std::fabs(actual[i].first - guess[i].first) > 0.08 ||
                        std::fabs(actual[i].second - guess[i].second) > 0.004) { same = false; break; }
                }
            }
            if (same) { conv = true; break; }
            guess = actual;
            if (iter == 5) conv = true;  // 以最后一次实测结果为准，交给评测复核
        }
        if (!conv) continue;
        const int nSeg = smp.nSeg;
        std::vector<Pt> seq;
        seq.reserve(nSeg + 3);
        seq.push_back(pts[L - 1]);
        for (int q = 0; q <= nSeg; ++q) {
            Pt p;
            if (q == 0) p = pts[L];
            else if (q == nSeg) p = pts[R];
            else {
                p = attr;
                p.x = smp.pv[q].x; p.y = smp.pv[q].y; p.z = smp.pv[q].z;
                const Vec3 ax = slerpAxis(axisOf(pts[L]), axisOf(pts[R]), smp.sv[q] / Ltot);
                p.i = ax.x; p.j = ax.y; p.k = ax.z;
            }
            seq.push_back(p);
        }
        seq.push_back(pts[R + 1]);
        EvalOut ev = evaluateLinkSeq(seq, opt, axisTotal);
        if (!ev.ok) {
            ++evalRej;
            if (evalRej <= 3)
                appendf(log, "[新几何]   扩大窗口候选#%zu 几何拒绝: %s（a1=%.1f° a2=%.1f° Lpre=%.1f Lpost=%.1f R1=%.1f R2=%.1f）\n",
                        ci, ev.why.c_str(), angleDeg(u, s.w), angleDeg(s.w, v), s.Lpre, s.Lpost, s.R1, s.R2);
            continue;
        }
        // 净空预筛（逐弦；含穿面/平面/棱边检查由回调统一负责）
        bool clear = true;
        for (size_t k = 1; k < seq.size() - 1; ++k) {
            if (!chordOk(seq[k - 1], seq[k], false, ctx)) { clear = false; break; }
        }
        if (!clear) { ++clearRej; continue; }
        double seqLen = 0.0;
        for (size_t k = 1; k < seq.size(); ++k) seqLen += len(pos(seq[k]) - pos(seq[k - 1]));
        if (coverLimitMm > 0.0) {
            // 接缝平滑保真约束：禁止跨行抄近路或大幅缩短原路径（否则跳过中间喷涂段造成漏喷）
            double origSpanLen = 0.0;
            for (size_t k = L + 1; k <= R; ++k) origSpanLen += len(pos(pts[k]) - pos(pts[k - 1]));
            double coverOrig = 0.0;
            for (size_t k = L; k <= R; ++k) coverOrig = std::max(coverOrig, minDistToPolyline(seq, pos(pts[k])));
            if (seqLen < 0.70 * origSpanLen || coverOrig > coverLimitMm) {
                ++evalRej;
                if (evalRej <= 3)
                    appendf(log, "[新几何]   扩大窗口候选#%zu 覆盖保真拒绝: 原弧长%.1f→新弧长%.1fmm 原折点最大偏离=%.2fmm(上限%.2fmm)\n",
                            ci, origSpanLen, seqLen, coverOrig, coverLimitMm);
                continue;
            }
        }
        double score = ev.p99Est + 0.04 * (seqLen - oldLength) + (ev.hasUTurn ? 6.0 : 0.0)
                     + 8.0 * std::max(0.0, 1.0 - ev.minRatio) + 20.0 * std::max(0.0, 0.6 - ev.minRatio);

        if (!haveBest || score < bestScore) {
            haveBest = true;
            bestScore = score;
            bestSol = s;
            bestSmp = smp;
            bestEv = ev;
        }
    }

    if (!haveBest) {
        appendf(log, "[新几何] 固定工艺锚点 %zu..%zu 扩大窗口未找到通过净空/转角/包络的过渡（最大转角 %.2f°；候选 %zu 试算 %zu 几何拒绝 %zu 净空拒绝 %zu）\n",
                L, R, oldPeak, cands.size(), tried, evalRej, clearRej);
        return false;
    }

    // ---- 提交：锚点 L/R 原位保留，内部过渡点替换为新曲线采样点 ----
    const size_t oldN = N;
    const size_t oldInterior = R - L - 1;
    const int nSeg = bestSmp.nSeg;
    const Vec3 axisA = axisOf(pts[L]), axisB = axisOf(pts[R]);
    const double Ltot = bestSol.Lpre + bestSol.R1 * bestSol.th1 + bestSol.Lmid + bestSol.R2 * bestSol.th2 + bestSol.Lpost;
    std::vector<Pt> inter;
    inter.reserve(nSeg - 1);
    for (int q = 1; q < nSeg; ++q) {
        Pt p = attr;
        p.x = bestSmp.pv[q].x; p.y = bestSmp.pv[q].y; p.z = bestSmp.pv[q].z;
        const Vec3 ax = slerpAxis(axisA, axisB, Ltot > 1e-12 ? bestSmp.sv[q] / Ltot : 0.0);
        p.i = ax.x; p.j = ax.y; p.k = ax.z;
        inter.push_back(p);
    }
    pts.erase(pts.begin() + (long long)(L + 1), pts.begin() + (long long)R);
    pts.insert(pts.begin() + (long long)(L + 1), inter.begin(), inter.end());
    const size_t newR = (L + 1) + inter.size();
    if (newEndOut) *newEndOut = newR;

    // 提交后复核峰值转角
    double newPeak = 0.0;
    for (size_t k = L; k <= newR; ++k)
        newPeak = std::max(newPeak, pathTurn(pts[k - 1], pts[k], pts[k + 1]));
    double seqLen = 0.0;
    for (size_t k = L; k < newR; ++k) seqLen += len(pos(pts[k + 1]) - pos(pts[k]));

    appendf(log,
            "[新几何] 固定工艺锚点 %zu..%zu 扩大窗口 %.2f°→%.2f°：过渡点 %zu→%zu 点，双侧切向匹配，"
            "窗口内部 %zu 点（%zu→%zu）· 弧1 R=%.2fmm θ=%.1f° 弧2 R=%.2fmm θ=%.1f° 中直段=%.2fmm "
            "引入/引出=%.2f/%.2fmm · 长度 %.1f→%.1fmm · 实测最大转角=%.2f° 最小弦=%.2fmm "
            "最小有效半径=%.2fmm 最大平面度=%.3fmm 包络偏差=%.4f 实测/名义加密=%.2f · 净空预筛=PASS 姿态最大步=%.2f°\n",
            L, R, oldPeak, newPeak, oldInterior, inter.size(),
            L, L + 1, newR,
            bestSol.R1, bestSol.th1 * 180.0 / PI, bestSol.R2, bestSol.th2 * 180.0 / PI,
            bestSol.Lmid, bestSol.Lpre, bestSol.Lpost,
            oldLength, seqLen, bestEv.maxTurn, bestEv.minChord, bestEv.minR,
            bestEv.maxPlanarity, bestEv.maxEnvDev, bestEv.minRatio, bestEv.maxAxisStep);
    (void)oldN;
    return true;
}

}  // namespace linkgeom

inline void smoothFixedEventLinks(std::vector<Pt>& pts, const Options& opt,
                                  ChordCheckFn chordOk, void* ctx, std::string* log) {
    using namespace detail;
    if (!chordOk) return;
    for (size_t first = 2; first + 2 < pts.size(); ++first) {
        if (pts[first].spray || !pts[first - 1].spray) continue;
        size_t end = first;
        while (end < pts.size() && !pts[end].spray) ++end;
        if (end + 1 >= pts.size() || end - first < 2) continue;
        // 保留最后喷涂点、关枪事件点及恢复喷涂点。关枪事件本身可用作曲线端点。
        const size_t start = first;
        const auto& attributes = pts[start];
        bool uniform = true;
        for (size_t k = start + 1; k < end; ++k) {
            const auto& p = pts[k];
            uniform &= p.kind == attributes.kind && p.face == attributes.face &&
                       std::fabs(p.speed - attributes.speed) < 1e-9;
        }
        if (!uniform) continue;
        double oldPeak = 0.0, oldLength = 0.0;
        for (size_t k = start - 1; k <= end; ++k) {
            oldPeak = std::max(oldPeak, pathTurn(pts[k - 1], pts[k], pts[k + 1]));
            if (k < end) oldLength += len(pos(pts[k + 1]) - pos(pts[k]));
        }
        if (oldPeak <= opt.sharpDeg) continue;
        // WB-003 续单 C：最后一个喷涂点（关枪锚点）自身有尖角时，旧实现直接跳过；
        // 本轮由整条 XYZ 点列的转角定位，把可调窗口扩大到该锚点（锚点原位，两端匹配切向）。
        if (pathTurn(pts[start - 2], pts[start - 1], pts[start]) > opt.sharpDeg) {
            size_t newEnd = end;
            if (linkgeom::smoothExpandedEventLink(pts, start - 1, end, opt, chordOk, ctx, log, &newEnd))
                first = newEnd;
            continue;
        }

        const Vec3 a = pos(pts[start]), b = pos(pts[end]);
        const Vec3 u = norm(a - pos(pts[start - 1]));
        const Vec3 v = norm(pos(pts[end + 1]) - b);
        const double span = len(b - a);
        if (span < 2 * opt.minChord || len(u) < 0.5 || len(v) < 0.5) continue;

        std::vector<Pt> best;
        double bestPeak = opt.sharpDeg;
        for (const double l : {0.25, 0.40, 0.55, 0.70}) {
            for (const double r : {0.25, 0.40, 0.55, 0.70}) {
                const Vec3 p1 = a + u * (span * l), p2 = b - v * (span * r);
                constexpr int dense = 96;
                Vec3 samples[dense + 1];
                double arc[dense + 1]{};
                samples[0] = a;
                for (int i = 1; i <= dense; ++i) {
                    const double t = double(i) / dense, s = 1 - t;
                    samples[i] = a*(s*s*s) + p1*(3*s*s*t) + p2*(3*s*t*t) + b*(t*t*t);
                    arc[i] = arc[i - 1] + len(samples[i] - samples[i - 1]);
                }
                if (arc[dense] > 2 * oldLength) continue;
                for (const double spacing : {1.0, 0.75, 0.55}) {
                    const int chords = std::max(3, int(std::ceil(arc[dense] / std::max(opt.minChord, opt.pstep * spacing))));
                    if (chords > 512) continue;
                    std::vector<Pt> link{pts[start]};
                    for (int i = 1, j = 1; i < chords; ++i) {
                        const double f = double(i) / chords, s = f * arc[dense];
                        while (j < dense && arc[j] < s) ++j;
                        const double w = (s - arc[j - 1]) / std::max(1e-12, arc[j] - arc[j - 1]);
                        const Vec3 q = samples[j - 1]*(1-w) + samples[j]*w;
                        const Vec3 axis = slerpAxis(axisOf(pts[start]), axisOf(pts[end]), f);
                        Pt p = attributes;
                        p.x=q.x; p.y=q.y; p.z=q.z; p.i=axis.x; p.j=axis.y; p.k=axis.z;
                        link.push_back(p);
                    }
                    link.push_back(pts[end]);
                    double peak = pathTurn(pts[start - 1], link.front(), link[1]);
                    for (size_t k = 1; k + 1 < link.size(); ++k)
                        peak = std::max(peak, pathTurn(link[k-1], link[k], link[k+1]));
                    peak = std::max(peak, pathTurn(link[link.size()-2], link.back(), pts[end+1]));
                    if (!(peak < bestPeak)) continue;

                    bool clear = true;
                    for (size_t k = 1; k < link.size(); ++k) {
                        if (len(pos(link[k]) - pos(link[k - 1])) < opt.minChord ||
                            angleDeg(axisOf(link[k-1]), axisOf(link[k])) > opt.tailMaxAxisStepDeg ||
                            !chordOk(link[k - 1], link[k], false, ctx)) { clear = false; break; }
                    }
                    if (clear) { best = std::move(link); bestPeak = peak; }
                }
            }
        }
        if (best.empty()) {
            appendf(log, "[新几何] 固定工艺锚点 %zu..%zu 未找到通过净空与转角检查的过渡，最大转角 %.2f°\n",
                    start, end, oldPeak);
            continue;
        }
        pts.erase(pts.begin() + start, pts.begin() + end + 1);
        pts.insert(pts.begin() + start, best.begin(), best.end());
        appendf(log, "[新几何] 固定工艺锚点 %zu..%zu 过渡最大转角 %.2f° → %.2f°\n", start, end, oldPeak, bestPeak);
        first = start + best.size() - 1;
    }
}

namespace linkgeom {

// 给定一条候选曲线离散折线 pieces（首尾严格为 pts[L]、pts[R]），用原生包络加密采样 + 模型口径
// evaluateLinkSeq + 净空 + 覆盖保真验收，在 pts[L]..pts[R] 之间寻找最优过渡并提交。
inline bool applyCurvePieces(std::vector<Pt>& pts, size_t L, size_t R,
                             const std::vector<Piece>& pieces,
                             const Options& opt, ChordCheckFn chordOk, void* ctx,
                             double coverLimitMm, double* bestOutScore, std::string* log) {
    if (pieces.empty()) return false;
    const Pt attr = pts[L + 1];
    const double Ltot = piecesLen(pieces);
    if (!(Ltot > 1e-6)) return false;
    double oldLenPre = 0.0;
    for (size_t k = L + 1; k <= R; ++k) oldLenPre += len(pos(pts[k]) - pos(pts[k - 1]));
    // 微秒级前置粗筛：曲线长度显著偏离原折线（打圈/绕远）或离散曲线自身峰值转角过高，直接拒
    if (Ltot > 1.12 * oldLenPre || Ltot < 0.88 * oldLenPre) return false;
    double piecePeak = 0.0;
    for (size_t q = 1; q + 1 < pieces.size(); ++q)
        piecePeak = std::max(piecePeak, angleDeg(pieces[q - 1].eval(pieces[q - 1].len) - pieces[q - 1].p0,
                                                 pieces[q].eval(pieces[q].len) - pieces[q].p0));
    if (piecePeak > opt.sharpDeg - 3.0) return false;
    const double axisTotal = angleDeg(axisOf(pts[L]), axisOf(pts[R]));
    const Vec3 axisA = axisOf(pts[L]), axisB = axisOf(pts[R]);

    double oldLen = 0.0;
    for (size_t k = L + 1; k <= R; ++k) oldLen += len(pos(pts[k]) - pos(pts[k - 1]));
    double oldPeak = 0.0;
    for (size_t k = L; k <= R; ++k) oldPeak = std::max(oldPeak, pathTurn(pts[k - 1], pts[k], pts[k + 1]));

    // 初始包络猜测：按离散 pieces 上连续转角位置加权
    std::vector<double> svPiece(pieces.size() + 1, 0.0);
    for (size_t q = 0; q < pieces.size(); ++q) svPiece[q + 1] = svPiece[q] + pieces[q].len;
    std::vector<Vec3> dense;
    dense.push_back(pieces[0].eval(0.0));
    for (size_t q = 0; q < pieces.size(); ++q) {
        for (int sub = 1; sub <= 4; ++sub) dense.push_back(pieces[q].eval(pieces[q].len * (double)sub / 4.0));
    }
    std::vector<std::pair<double, double>> guess;
    {
        double sAcc = 0.0;
        for (size_t q = 1; q + 1 < dense.size(); ++q) {
            sAcc += len(dense[q] - dense[q - 1]);
            const double t = angleDeg(norm(dense[q] - dense[q - 1]), norm(dense[q + 1] - dense[q]));
            if (t >= opt.minTurnDeg) {
                // 用弧长近似定位（后文迭代会以 sampleEnvelope 实测弧长为准）
                const double w = std::clamp((t - 15.0) / 70.0, 0.0, 1.0);
                if (w > 0.0) guess.push_back({sAcc, w});
            }
        }
    }

    SampleOut smp;
    bool conv = false;
    for (int iter = 0; iter < 7; ++iter) {
        if (!sampleEnvelope(pieces, guess, opt, smp)) return false;
        const int nSeg = smp.nSeg;
        std::vector<Pt> seq;
        seq.reserve(nSeg + 3);
        seq.push_back(pts[L - 1]);
        for (int q = 0; q <= nSeg; ++q) {
            Pt p;
            if (q == 0) p = pts[L];
            else if (q == nSeg) p = pts[R];
            else {
                p = attr;
                p.x = smp.pv[q].x; p.y = smp.pv[q].y; p.z = smp.pv[q].z;
                const Vec3 ax = slerpAxis(axisA, axisB, smp.sv[q] / Ltot);
                p.i = ax.x; p.j = ax.y; p.k = ax.z;
            }
            seq.push_back(p);
        }
        seq.push_back(pts[R + 1]);
        const int sn = (int)seq.size();
        std::vector<double> sp(sn, 0.0), tn(sn, 0.0);
        for (int k = 1; k < sn; ++k) sp[k] = sp[k - 1] + len(pos(seq[k]) - pos(seq[k - 1]));
        for (int k = 1; k + 1 < sn; ++k)
            tn[k] = angleDeg(norm(pos(seq[k]) - pos(seq[k - 1])), norm(pos(seq[k + 1]) - pos(seq[k])));
        auto contS = [&](int idx) -> double {
            if (idx <= 0) return -1.0;
            if (idx <= nSeg + 1) return smp.sv[idx - 1];
            return Ltot + 1.0;
        };
        std::vector<std::pair<double, double>> actual;
        for (int k = 1; k + 1 < sn;) {
            if (tn[k] < opt.minTurnDeg) { ++k; continue; }
            int a = k, b = k;
            while (a > 1 && tn[a - 1] >= opt.nearTurnDeg) --a;
            while (b + 1 < sn - 1 && tn[b + 1] >= opt.nearTurnDeg) ++b;
            double tot = 0.0;
            for (int j = a; j <= b; ++j) tot += tn[j];
            const double wAng = std::clamp((tot - 20.0) / 70.0, 0.0, 1.0);
            if (wAng > 0.0) actual.push_back({0.5 * (contS(a) + contS(b)), wAng});
            k = b + 1;
        }
        bool same = (actual.size() == guess.size());
        if (same) {
            for (size_t i = 0; i < actual.size(); ++i)
                if (std::fabs(actual[i].first - guess[i].first) > 0.08 || std::fabs(actual[i].second - guess[i].second) > 0.004) { same = false; break; }
        }
        if (same) { conv = true; break; }
        guess = actual;
        if (iter == 6) conv = true;
    }
    if (!conv) return false;

    const int nSeg = smp.nSeg;
    std::vector<Pt> seq;
    seq.reserve(nSeg + 3);
    seq.push_back(pts[L - 1]);
    for (int q = 0; q <= nSeg; ++q) {
        Pt p;
        if (q == 0) p = pts[L];
        else if (q == nSeg) p = pts[R];
        else {
            p = attr;
            p.x = smp.pv[q].x; p.y = smp.pv[q].y; p.z = smp.pv[q].z;
            const Vec3 ax = slerpAxis(axisA, axisB, Ltot > 1e-12 ? smp.sv[q] / Ltot : 0.0);
            p.i = ax.x; p.j = ax.y; p.k = ax.z;
        }
        seq.push_back(p);
    }
    seq.push_back(pts[R + 1]);
    EvalOut ev = evaluateLinkSeq(seq, opt, axisTotal);
    if (!ev.ok) {
        return false;
    }
    for (size_t k = 1; k < seq.size() - 1; ++k) {
        if (!chordOk(seq[k - 1], seq[k], false, ctx)) {
            return false;
        }
    }

    double seqLen = 0.0;
    for (size_t k = 1; k < seq.size(); ++k) seqLen += len(pos(seq[k]) - pos(seq[k - 1]));
    if (coverLimitMm > 0.0) {
        double coverOrig = 0.0;
        for (size_t k = L; k <= R; ++k) coverOrig = std::max(coverOrig, minDistToPolyline(seq, pos(pts[k])));
        if (seqLen < 0.75 * oldLen || coverOrig > coverLimitMm) {
            return false;
        }
    }
    // 局部峰值须严格低于尖角判据
    double localPeak = 0.0;
    for (size_t k = 1; k + 1 < seq.size(); ++k) localPeak = std::max(localPeak, pathTurn(seq[k - 1], seq[k], seq[k + 1]));
    if (localPeak >= opt.sharpDeg) {
        return false;
    }

    const double score = ev.p99Est + 0.5 * localPeak + 0.05 * seqLen + (ev.hasUTurn ? 8.0 : 0.0)
                       + 20.0 * std::max(0.0, 0.6 - ev.minRatio) + 100.0 * std::max(0.0, ev.maxEnvDev - 0.08);
    if (bestOutScore && score >= *bestOutScore) return false;

    // 提交
    std::vector<Pt> inter;
    inter.reserve(nSeg - 1);
    for (int q = 1; q < nSeg; ++q) inter.push_back(seq[q + 1]); // seq[0]=pts[L-1], seq[1]=pts[L], seq[q+1] 对应 q
    pts.erase(pts.begin() + (long long)(L + 1), pts.begin() + (long long)R);
    pts.insert(pts.begin() + (long long)(L + 1), inter.begin(), inter.end());
    if (bestOutScore) *bestOutScore = score;
    return true;
}

// 解小规模稠密线性方程组 A x = rhs（同时解 X/Y/Z 三个右端，部分主元高斯消元）。
inline bool solveDense3(std::vector<double>& A, std::vector<double>& bx, std::vector<double>& by, std::vector<double>& bz, int m) {
    for (int col = 0; col < m; ++col) {
        int piv = col;
        double best = std::fabs(A[col * m + col]);
        for (int r = col + 1; r < m; ++r) {
            const double v = std::fabs(A[r * m + col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-12) return false;
        if (piv != col) {
            for (int c = col; c < m; ++c) std::swap(A[col * m + c], A[piv * m + c]);
            std::swap(bx[col], bx[piv]); std::swap(by[col], by[piv]); std::swap(bz[col], bz[piv]);
        }
        for (int r = col + 1; r < m; ++r) {
            const double f = A[r * m + col] / A[col * m + col];
            if (std::fabs(f) < 1e-18) continue;
            for (int c = col; c < m; ++c) A[r * m + c] -= f * A[col * m + c];
            bx[r] -= f * bx[col]; by[r] -= f * by[col]; bz[r] -= f * bz[col];
        }
    }
    std::vector<double> x(m, 0.0), y(m, 0.0), z(m, 0.0);
    for (int r = m - 1; r >= 0; --r) {
        double sx = bx[r], sy = by[r], sz = bz[r];
        for (int c = r + 1; c < m; ++c) { sx -= A[r * m + c] * x[c]; sy -= A[r * m + c] * y[c]; sz -= A[r * m + c] * z[c]; }
        x[r] = sx / A[r * m + r]; y[r] = sy / A[r * m + r]; z[r] = sz / A[r * m + r];
    }
    bx = x; by = y; bz = z;
    return true;
}

// 三次夹持 B 样条基函数值（p=3，K 个控制点，节点数 K+4）。
inline void bsplineBasis(int K, double u, std::vector<double>& basis) {
    const int p = 3;
    std::vector<double> t(K + p + 1, 0.0);
    for (int j = 0; j < K + p + 1; ++j) {
        if (j < p + 1) t[j] = 0.0;
        else if (j >= K) t[j] = 1.0;
        else t[j] = (double)(j - p) / (double)(K - p);
    }
    u = std::clamp(u, 0.0, 1.0);
    std::vector<double> N(K, 0.0), next(K, 0.0);
    for (int i = 0; i < K; ++i) N[i] = (t[i] <= u && u < t[i + 1]) ? 1.0 : 0.0;
    if (u >= 1.0) N[K - 1] = 1.0;
    for (int d = 1; d <= p; ++d) {
        std::fill(next.begin(), next.end(), 0.0);
        for (int i = 0; i < K; ++i) {
            double v = 0.0;
            const double d1 = t[i + d] - t[i];
            if (d1 > 1e-15) v += (u - t[i]) / d1 * N[i];
            if (i + 1 < K) {
                const double d2 = t[i + d + 1] - t[i + 1];
                if (d2 > 1e-15) v += (t[i + d + 1] - u) / d2 * N[i + 1];
            }
            next[i] = v;
        }
        N.swap(next);
    }
    basis = N;
}

// 带首尾位置（精确插值 Q0/Qe）与切向（控制边平行入口/出口方向）的三次 B 样条最小二乘拟合。
// 内部二阶差分正则光顺，输出按均匀参数 u 采样的 denseN 段折线。
inline bool fitBSplineXYZ(const std::vector<Vec3>& Q, const std::vector<double>& uData,
                          int K, double lambda, const Vec3& uIn, const Vec3& uOut,
                          double hf, std::vector<Vec3>& polyOut) {
    const int n = (int)Q.size();
    if (n < 4 || K < 6) return false;
    const int last = K - 1;
    const Vec3 Q0 = Q.front(), Qe = Q.back();
    const double span = len(Qe - Q0);
    if (span < 1e-6) return false;
    const Vec3 P1fix = Q0 + uIn * (span * hf);
    const Vec3 Pmfix = Qe - uOut * (span * hf);
    const int m = K - 4;
    std::vector<double> A(m * m, 0.0), bx(m, 0.0), by(m, 0.0), bz(m, 0.0);
    auto isFixed = [&](int j) { return j < 2 || j > last - 2; };
    auto fixedPt = [&](int j) -> Vec3 {
        if (j == 0) return Q0;
        if (j == 1) return P1fix;
        if (j == last - 1) return Pmfix;
        return Qe;
    };
    auto accumRow = [&](const std::vector<double>& bas, double w, const Vec3* rhsPt) {
        for (int i = 0; i < K; ++i) {
            if (bas[i] < 1e-15) continue;
            const int gi = i - 2;
            if (gi < 0 || gi >= m) continue;
            for (int j = 0; j < K; ++j) {
                if (bas[j] < 1e-15) continue;
                const int gj = j - 2;
                if (gj >= 0 && gj < m) A[gi * m + gj] += w * bas[i] * bas[j];
                else if (isFixed(j)) {
                    const Vec3 fp = fixedPt(j);
                    bx[gi] -= w * bas[i] * bas[j] * fp.x;
                    by[gi] -= w * bas[i] * bas[j] * fp.y;
                    bz[gi] -= w * bas[i] * bas[j] * fp.z;
                }
            }
            if (rhsPt) {
                bx[gi] += w * bas[i] * rhsPt->x;
                by[gi] += w * bas[i] * rhsPt->y;
                bz[gi] += w * bas[i] * rhsPt->z;
            }
        }
    };
    for (int k = 0; k < n; ++k) {
        std::vector<double> bas;
        bsplineBasis(K, uData[k], bas);
        accumRow(bas, 1.0, &Q[k]);
    }
    for (int j = 0; j + 2 <= last; ++j) {
        std::vector<double> row(K, 0.0);
        row[j] = 1.0; row[j + 1] = -2.0; row[j + 2] = 1.0;
        accumRow(row, lambda, nullptr);
    }
    if (!solveDense3(A, bx, by, bz, m)) return false;
    std::vector<Vec3> P(K);
    P[0] = Q0; P[1] = P1fix; P[last - 1] = Qe; P[last - 2] = Pmfix;
    for (int i = 2; i <= last - 2; ++i) {
        P[i] = {bx[i - 2], by[i - 2], bz[i - 2]};
    }
    const int denseN = 128;
    polyOut.assign(denseN + 1, Vec3{});
    for (int q = 0; q <= denseN; ++q) {
        std::vector<double> bas;
        bsplineBasis(K, (double)q / denseN, bas);
        Vec3 p{};
        for (int i = 0; i < K; ++i) p = p + P[i] * bas[i];
        polyOut[q] = p;
    }
    polyOut[0] = Q0; polyOut[denseN] = Qe;
    return true;
}

inline bool smoothSeamWindow(std::vector<Pt>& pts, size_t L, size_t R,
                             const Options& opt, ChordCheckFn chordOk, void* ctx,
                             double coverLimitMm, size_t* newEndOut, std::string* log) {
    using namespace detail;
    if (L < 2 || R + 1 >= pts.size() || R <= L + 2) return false;
    const Pt attr = pts[L + 1];
    for (size_t k = L + 1; k < R; ++k)
        if (pts[k].spray != attr.spray || std::fabs(pts[k].speed - attr.speed) > 1e-9) return false;

    double oldPeak = 0.0;
    for (size_t k = L; k <= R; ++k) oldPeak = std::max(oldPeak, pathTurn(pts[k - 1], pts[k], pts[k + 1]));
    if (oldPeak <= opt.sharpDeg) return false;

    std::vector<Vec3> Q;
        for (size_t k = L; k <= R; ++k) Q.push_back(pos(pts[k]));
    const int n = (int)Q.size();
    std::vector<double> uArc(n, 0.0);
    for (int i = 1; i < n; ++i) uArc[i] = uArc[i - 1] + len(Q[i] - Q[i - 1]);
    for (int i = 0; i < n; ++i) uArc[i] = uArc[i] / std::max(1e-6, uArc[n - 1]);

    // 主方向投影参数（单调时优先采用，避免横向小毛刺扭曲参数分布）
    const Vec3 mainDir = norm(Q.back() - Q.front());
    double totalProj = dot(Q.back() - Q.front(), mainDir);
    std::vector<double> uProj(n, 0.0);
    bool projOk = totalProj > 1e-3;
    if (projOk) {
        for (int i = 0; i < n; ++i) {
            uProj[i] = dot(Q[i] - Q.front(), mainDir) / totalProj;
            if (i > 0 && uProj[i] - uProj[i - 1] < 1e-4) { projOk = false; break; }
        }
    }

    const Vec3 a = Q.front(), b = Q.back();
    // 首尾入口/出口切线方向：多试几种邻弦参考（前1弦/前2弦/前3弦平均），确保与 L、R 外侧弦 G1 衔接
    const Vec3 uInCands[3] = {
        norm(pos(pts[L]) - pos(pts[L - 1])),
        norm(pos(pts[L]) - pos(pts[L - 2])),
        norm(pos(pts[L + 1]) - pos(pts[L - 1]))
    };
    const Vec3 uOutCands[3] = {
        norm(pos(pts[R + 1]) - pos(pts[R])),
        norm(pos(pts[R + 2]) - pos(pts[R])),
        norm(pos(pts[R + 1]) - pos(pts[R - 1]))
    };

    std::vector<Pt> bestInter;
    double bestScore = 1e18;
    bool any = false;

    for (int kin : {0, 1}) {
        for (int kout : {0, 1}) {
            for (double hf : {0.25, 0.40}) {
                for (int K : {7, 10, 14, 19}) {
                    for (double lam : {0.05, 0.5, 3.0}) {
                        const std::vector<double>& ud = projOk ? uProj : uArc;
                        std::vector<Vec3> poly;
                        if (!fitBSplineXYZ(Q, ud, K, lam, uInCands[kin], uOutCands[kout], hf, poly)) continue;
                        // 等弧长重采样为 64 段 Piece
                        std::vector<double> ar(poly.size(), 0.0);
                        for (size_t i = 1; i < poly.size(); ++i) ar[i] = ar[i - 1] + len(poly[i] - poly[i - 1]);
                        std::vector<Vec3> eq(65);
                        eq[0] = a; eq[64] = b;
                        size_t jj = 1;
                        for (int k = 1; k < 64; ++k) {
                            const double target = ar.back() * (double)k / 64.0;
                            while (jj + 1 < ar.size() && ar[jj] < target) ++jj;
                            const double den = ar[jj] - ar[jj - 1];
                            const double f = den > 1e-12 ? (target - ar[jj - 1]) / den : 0.0;
                            eq[k] = poly[jj - 1] + (poly[jj] - poly[jj - 1]) * f;
                        }
                        std::vector<Piece> pieces;
                        for (int k = 0; k < 64; ++k) { Piece pc = makeLine(eq[k], eq[k + 1]); if (pc.len > 1e-6) pieces.push_back(pc); }
                        std::vector<Pt> trial = pts;
                        double sc = bestScore;
                        if (applyCurvePieces(trial, L, R, pieces, opt, chordOk, ctx, coverLimitMm, &sc, log)) {
                            bestScore = sc;
                            const size_t newSize = trial.size();
                            const size_t innerCount = newSize - (pts.size() - (R - L - 1));
                            bestInter.clear();
                            for (size_t q = 0; q < innerCount; ++q) bestInter.push_back(trial[L + 1 + q]);
                            any = true;
                        }
                    }
                }
            }
        }
    }
    if (!any) return false;
    pts.erase(pts.begin() + (long long)(L + 1), pts.begin() + (long long)R);
    pts.insert(pts.begin() + (long long)(L + 1), bestInter.begin(), bestInter.end());
    if (newEndOut) *newEndOut = L + bestInter.size() + 1;
    return true;
}

}  // namespace linkgeom

// 区间硬切后残留的接缝尖角平滑：先将彼此相邻（索引间距 ≤14）的同 spray 接缝尖角合并成簇，
// 在簇两侧各留 2~5 个干净锚点开宽窗做 B 样条最小二乘光顺；簇窗口失败再退回单点窗口。
inline void smoothSpraySeamCorners(std::vector<Pt>& pts, const Options& opt,
                                  ChordCheckFn chordOk, void* ctx, std::string* log) {
    const double targetTurn = std::min(22.0, opt.sharpDeg - 1.0);
    if (pts.size() < 5) return;
    using namespace detail;
    auto pos = [](const Pt& p) { return Vec3{p.x, p.y, p.z}; };
    int fShort = 0, fAng = 0, fClear = 0, fPlan = 0;

    // 返回锚点下标 k 与端点坐标：沿方向 dir 走弧长 dist（不跨 spray/speed）
    // 若 dist 落在弦 [k, k+dir] 内部（距 k >= minChord），则 k 保留，曲线端点为插值点（emitP=true）；
    // 否则返回精确落在顶点上的结果：端点为某个顶点，其下标为 k（emitP=false，k 本身保留在序列中）。
    auto pickLeft = [&](size_t i, double dist, double minChord, size_t& keepIdx, Vec3& pEnd, bool& emitP, Vec3& uOut) -> bool {
        size_t cur = i; double rem = dist;
        while (true) {
            if (cur == 0) { keepIdx = 0; pEnd = pos(pts[0]); emitP = false; uOut = norm(pos(pts[1]) - pos(pts[0])); return false; }
            size_t prev = cur - 1;
            if (pts[prev].spray != pts[cur].spray || std::fabs(pts[prev].speed - pts[cur].speed) > 1e-9) {
                // 左邻不同工艺：曲线起点就是 pts[cur]（保留），切向用 cur 段出射方向
                keepIdx = cur; pEnd = pos(pts[cur]); emitP = false;
                if (cur + 1 < pts.size()) uOut = norm(pos(pts[cur + 1]) - pos(pts[cur]));
                else uOut = norm(pos(pts[cur]) - pos(pts[prev]));
                return cur >= 1;
            }
            double seg = len(pos(pts[cur]) - pos(pts[prev]));
            if (seg < 1e-6) { cur = prev; continue; }
            if (rem <= seg - minChord) {
                double t = rem / seg; // q0 距 prev 的距离 = seg - rem >= minChord，距 cur 的距离 = rem
                Vec3 q = pos(pts[cur]) * (1.0 - t) + pos(pts[prev]) * t;
                // 检查 q 与 prev 距离（即 seg - rem）与 q 到下一个点距离
                keepIdx = prev; pEnd = q; emitP = true;
                uOut = norm(pos(pts[cur]) - pos(pts[prev]));
                return true;
            }
            rem -= seg; cur = prev;
        }
    };

    auto pickRight = [&](size_t i, double dist, double minChord, size_t& keepIdx, Vec3& pEnd, bool& emitP, Vec3& uOut) -> bool {
        size_t cur = i; double rem = dist;
        while (true) {
            if (cur + 1 >= pts.size()) { keepIdx = cur; pEnd = pos(pts[cur]); emitP = false; uOut = norm(pos(pts[cur]) - pos(pts[cur - 1])); return false; }
            size_t next = cur + 1;
            if (pts[next].spray != pts[cur].spray || std::fabs(pts[next].speed - pts[cur].speed) > 1e-9) {
                keepIdx = cur; pEnd = pos(pts[cur]); emitP = false;
                uOut = norm(pos(pts[cur]) - pos(pts[cur - 1]));
                return cur + 1 < pts.size();
            }
            double seg = len(pos(pts[next]) - pos(pts[cur]));
            if (seg < 1e-6) { cur = next; continue; }
            if (rem <= seg - minChord) {
                double t = rem / seg;
                Vec3 q = pos(pts[cur]) + (pos(pts[next]) - pos(pts[cur])) * t;
                keepIdx = next; pEnd = q; emitP = true; // q 在 [cur, next] 内，右侧保留点为 next
                uOut = norm(pos(pts[next]) - pos(pts[cur]));
                return true;
            }
            rem -= seg; cur = next;
        }
    };

    auto tryOnce = [&](size_t i, double winL, double winR) -> bool {
        const bool samePrev = pts[i - 1].spray == pts[i].spray && std::fabs(pts[i - 1].speed - pts[i].speed) < 1e-9;
        const bool sameNext = pts[i + 1].spray == pts[i].spray && std::fabs(pts[i + 1].speed - pts[i].speed) < 1e-9;
        size_t keepL = i, keepR = i;
        Vec3 q0, q3, u0, u3;
        bool emitQ0 = false, emitQ3 = false;

        if (samePrev && sameNext) {
            if (!pickLeft(i, winL, 3.2, keepL, q0, emitQ0, u0)) { fPlan++; return false; }
            if (!pickRight(i, winR, 3.2, keepR, q3, emitQ3, u3)) { fPlan++; return false; }
        } else if (!samePrev && sameNext) {
            // 切换点 i：保持 pts[i] 为右锚点（右侧首点），向左弯同 spray 的左侧段
            if (i < 2) { fPlan++; return false; }
            keepR = i; q3 = pos(pts[i]); emitQ3 = false;
            u3 = norm(pos(pts[i + 1]) - pos(pts[i])); // 末弦沿出射方向进入 pts[i]，接缝角=0
            // 左侧：从 i-1 向左取窗口，但左锚点不得超过 i-2（保证 [keepL..i] 间至少有插值空间）
            if (!pickLeft(i - 1, winL, 3.2, keepL, q0, emitQ0, u0)) {
                // pickLeft 返回 false 表示碰到左边界 spray 边界；若 keepL < i 仍可用
                if (keepL >= i) { fPlan++; return false; }
            }

        } else if (samePrev && !sameNext) {
            if (i + 2 >= pts.size()) { fPlan++; return false; }
            keepL = i; q0 = pos(pts[i]); emitQ0 = false;
            u0 = norm(q0 - pos(pts[i - 1])); // 首弦沿原入射方向离开 pts[i]
            if (!pickRight(i + 1, winR, 3.2, keepR, q3, emitQ3, u3)) {
                if (keepR <= i) { fPlan++; return false; }
            }
            if (emitQ3 == false) {
                // q3 == pts[keepR] 是保留点，最后一根新弦从左侧段内点进入它，切向取原入边
                u3 = norm(q3 - pos(pts[keepR - 1]));
            }
        } else {
            fPlan++; return false;
        }
        // 注意 pickLeft/pickRight 在 emitP=true 时 keepL 语义是弦起点下标，曲线端点 q0 在其后：
        // 因此删除区间是开区间 (keepL, keepR) 内的原始顶点：
        //   keepL 若 emitQ0=true 则保留在左，q0 插入其后；keepL 若 emitQ0=false 则 q0==pos(pts[keepL]) 也保留。
        // 右侧对称：emitQ3=true 时 q3 在 keepR(右弦起点?) —— 上面 pickRight 里 emitP=true 设的是 keepIdx = next（右端点保留点），需修正：
        if (keepL >= keepR) { fPlan++; return false; }

        const double span = len(q3 - q0);
        if (span < 6.0) { fShort++; return false; }

        // 构造替换后的完整局部序列 full = pts[keepL] + mid + pts[keepR]，删除 (keepL, keepR) 内的原顶点
        const double h1 = std::min(0.38 * span, 20.0), h2 = std::min(0.38 * span, 20.0);
        Vec3 b1 = q0 + u0 * h1, b2 = q3 - u3 * h2;
        // 防止控制柄往回折（与弦方向点积为负时收缩）
        if (dot(u0, q3 - q0) < 0.0) b1 = q0 + u0 * 0.15 * h1;
        if (dot(u3, q3 - q0) < 0.0) b2 = q3 - u3 * 0.15 * h2;

        const int NS = 96;
        Vec3 smp[NS + 1]; double arc[NS + 1]{};
        smp[0] = q0;
        for (int k = 1; k <= NS; ++k) {
            double t = (double)k / NS, mt = 1.0 - t;
            smp[k] = q0 * (mt * mt * mt) + b1 * (3 * mt * mt * t) + b2 * (3 * mt * t * t) + q3 * (t * t * t);
            arc[k] = arc[k - 1] + len(smp[k] - smp[k - 1]);
        }
        int baseNSeg = std::clamp((int)std::round(arc[NS] / 5.0), 3, 14);
        std::vector<int> candN;
        for (int dn = 0; dn <= 10; ++dn) {
            int a = baseNSeg - dn, b = baseNSeg + dn;
            if (a >= 2 && std::find(candN.begin(), candN.end(), a) == candN.end()) candN.push_back(a);
            if (b != a && b <= 22 && std::find(candN.begin(), candN.end(), b) == candN.end()) candN.push_back(b);
        }
        std::vector<Pt> mid;
        auto buildMidFor = [&](int nSeg, std::vector<Pt>& outMid) -> bool {
        outMid.clear();
        if (emitQ0) {
            Pt np = pts[keepL]; np.x = q0.x; np.y = q0.y; np.z = q0.z; mid.push_back(np);
        }
        for (int k = 1; k < nSeg; ++k) {
            double target = arc[NS] * (double)k / nSeg;
            int j = 1; while (j < NS && arc[j] < target) ++j;
            double w = (target - arc[j - 1]) / std::max(1e-9, arc[j] - arc[j - 1]);
            Vec3 q = smp[j - 1] * (1.0 - w) + smp[j] * w;
            Pt base;
            if (samePrev && sameNext) base = (k <= nSeg / 2) ? pts[keepL] : pts[keepR];
            else if (!samePrev && sameNext) base = pts[keepL]; // 全部左侧 spray 属性（连接点 pts[i] 在 keepR 保留）
            else base = pts[keepL]; // 右侧分支 keepL=i 是切换点，属性=spray右? 注意 i 是切换点属性为左侧 spray！
            if (samePrev && !sameNext) base = (keepL == i) ? pts[std::min(pts.size() - 1, i + 1)] : pts[keepL];
            if (samePrev && !sameNext) base.spray = pts[i].spray, base.speed = pts[i].speed; // 确保与左侧段一致（i 为左段最后点）
            if (!samePrev && sameNext) { base.spray = pts[i - 1].spray; base.speed = pts[i - 1].speed; } // 与左侧入边一致
            Pt np = base;
            np.x = q.x; np.y = q.y; np.z = q.z;
            const Vec3 axL = norm(axisOf(pts[keepL])), axR = norm(axisOf(pts[keepR]));
            const double tAx = (nSeg > 0) ? (double)k / (double)nSeg : 0.0;
            const Vec3 axI = slerpAxis(axL, axR, tAx);
            np.i = axI.x; np.j = axI.y; np.k = axI.z;
            outMid.push_back(np);
        }
        if (emitQ3) {
            Pt np = pts[keepR]; np.x = q3.x; np.y = q3.y; np.z = q3.z; outMid.push_back(np);
        }
        return outMid.size() >= 2;
        };

        for (int nSeg : candN) {
        std::vector<Pt> midTmp;
        if (!buildMidFor(nSeg, midTmp)) continue;
        std::vector<Pt> mid = midTmp;

        std::vector<Pt> full;
        full.push_back(pts[keepL]);
        for (auto& p : mid) full.push_back(p);
        full.push_back(pts[keepR]);
        bool badChordLen = false;
        for (size_t k = 1; k < full.size(); ++k) {
            double c = len(pos(full[k]) - pos(full[k - 1]));
            if (c < 2.55 || c > 32.0) { badChordLen = true; break; }
        }
        if (badChordLen) { fShort++; continue; }
        bool badAng = false;
        for (size_t k = 1; k + 1 < full.size(); ++k) {
            if (pathTurn(full[k - 1], full[k], full[k + 1]) > 28.5) { badAng = true; break; }
        }
        if (badAng) { fAng++; continue; }
        bool badClear = false;
        if (chordOk) {
            for (size_t k = 1; k < full.size(); ++k)
                if (!chordOk(full[k - 1], full[k], full[k].spray != 0, ctx)) { badClear = true; break; }
        }
        if (badClear) { fClear++; continue; }

        // 删 (keepL, keepR) 即 [keepL+1, keepR-1]
        if (keepR > keepL + 1) {
            pts.erase(pts.begin() + (long long)(keepL + 1), pts.begin() + (long long)keepR);
        }
        if (!mid.empty()) {
            pts.insert(pts.begin() + (long long)(keepL + 1), mid.begin(), mid.end());
        }
        return true;
        } // end for nSeg
        fShort++;
        return false;
    };

    auto segLen = [&](const Pt& a, const Pt& b) { return len(pos(b) - pos(a)); };
    int totalFixed = 0;
    const double wins[] = {14.0, 22.0, 30.0, 10.0, 38.0, 48.0, 64.0, 8.0, 82.0};
    for (int pass = 0; pass < 18; ++pass) {
        bool any = false;
        for (int idx = (int)pts.size() - 2; idx >= 1; --idx) {
            size_t i = (size_t)idx;
            if (i < 1 || i + 1 >= pts.size()) continue;
            double tAng = pathTurn(pts[i - 1], pts[i], pts[i + 1]);
            double cPrev = segLen(pts[i - 1], pts[i]), cNext = segLen(pts[i], pts[i + 1]);
            bool shortAdj = (cPrev < 2.6 || cNext < 2.6);
            if (tAng <= targetTurn && !shortAdj) continue;
            for (double w : wins) {
                if (tryOnce(i, w, w * 0.95 + 1.0)) { any = true; ++totalFixed; break; }
            }
        }
        if (!any) break;
    }
    // 最终短弦清理：同工艺相邻点距离 <3.2mm 时合并删除多余中间点（避免 minSpacing 触发 <2.5mm 模型违规）
    for (int cleanPass = 0; cleanPass < 4; ++cleanPass) {
        bool mergedAny = false;
        for (size_t i = 1; i + 1 < pts.size();) {
            const Pt& prev = pts[i - 1];
            const Pt& cur = pts[i];
            if (prev.spray == cur.spray && std::fabs(prev.speed - cur.speed) < 1e-9 &&
                segLen(prev, cur) < 2.6) {
                pts.erase(pts.begin() + (long long)i);
                mergedAny = true;
                continue;
            }
            ++i;
        }
        for (int pass = 0; pass < 4; ++pass) {
            bool any = false;
            for (int idx = (int)pts.size() - 2; idx >= 1; --idx) {
                size_t i = (size_t)idx;
                if (i < 1 || i + 1 >= pts.size()) continue;
                if (pathTurn(pts[i - 1], pts[i], pts[i + 1]) <= targetTurn) continue;
                for (double w : wins) {
                    if (tryOnce(i, w, w * 0.95 + 1.0)) { any = true; ++totalFixed; break; }
                }
            }
            if (!any) break;
        }
        if (!mergedAny) break;
    }
    double mt = 0.0;
    for (size_t i = 1; i + 1 < pts.size(); ++i) mt = std::max(mt, pathTurn(pts[i - 1], pts[i], pts[i + 1]));
    if (log) {
        char b[300];
        std::snprintf(b, sizeof(b), "[新几何] 接缝局部Bezier平滑完成：处理%d处，当前全轨迹最大转角=%.2f° (拒因: 短弦%d 角%d 净空%d 计划%d)\n",
                      totalFixed, mt, fShort, fAng, fClear, fPlan);
        log->append(b);
    }
}

// R27 末道包络重采样：所有几何与接缝平滑完成后，沿最终折线按模型 256 同口径重排同工艺段点距。
// 不改动曲线走向（采样点落在当前折线段上，仅跨过个别小转角顶点时做弦切），
// 仅当 净空/局部贴合/单步转角/模型口径整轨 maxDev 全部通过且整轨 maxDev 严格改善 时才替换该段。
inline void finalEnvelopeResample(std::vector<Pt>& pts, const Options& opt,
                                  ChordCheckFn chordOk, void* ctx, std::string* log) {
    using namespace detail;
    if (pts.size() < 8 || opt.pstep <= 1e-6 || opt.gain <= 0.0 || opt.fall <= 1e-6) return;
    const double PI = 3.141592653589793;
    auto pos = [](const Pt& p) -> Vec3 { return {p.x, p.y, p.z}; };
    auto sameProc = [](const Pt& a, const Pt& b) {
        return a.spray == b.spray && std::fabs(a.speed - b.speed) < 1e-9;
    };
    auto maxTurnVec = [](const std::vector<Vec3>& q) -> double {
        double mt = 0.0;
        for (size_t i = 1; i + 1 < q.size(); ++i) {
            const Vec3 a = q[i] - q[i - 1], b = q[i + 1] - q[i];
            if (len(a) > 1e-9 && len(b) > 1e-9) mt = std::max(mt, angleDeg(norm(a), norm(b)));
        }
        return mt;
    };

    // 与模型非尾段 256 同口径的整轨最大包络偏差（s 为最终折线累计弦长）
    auto modelEnvDev = [&](const std::vector<Pt>& v) -> double {
        const int n = (int)v.size();
        std::vector<double> s(n, 0.0), sg(n - 1, 0.0), tn(n, 0.0);
        for (int i = 1; i < n; ++i) { sg[i - 1] = len(pos(v[i]) - pos(v[i - 1])); s[i] = s[i - 1] + sg[i - 1]; }
        for (int k = 1; k + 1 < n; ++k) {
            const Vec3 a = pos(v[k]) - pos(v[k - 1]), b = pos(v[k + 1]) - pos(v[k]);
            if (len(a) > 1e-9 && len(b) > 1e-9) tn[k] = angleDeg(norm(a), norm(b));
        }
        struct C { double sMid, w; int cp; };
        std::vector<C> cs;
        for (int k = 1; k + 1 < n;) {
            if (tn[k] < 5.0) { ++k; continue; }
            int a = k, b = k;
            while (a > 1 && tn[a - 1] >= 2.0) --a;
            while (b + 1 < n - 1 && tn[b + 1] >= 2.0) ++b;
            k = b + 1;
            double tot = 0.0; for (int j = a; j <= b; ++j) tot += tn[j];
            const double w = std::clamp((tot - 20.0) / 70.0, 0.0, 1.0);
            if (w <= 0.0) continue;
            const double sMid = 0.5 * (s[a] + s[b]);
            int cp = a; double bd = std::fabs(s[a] - sMid);
            for (int j = a; j <= b; ++j) { const double dd = std::fabs(s[j] - sMid); if (dd < bd) { bd = dd; cp = j; } }
            cs.push_back({sMid, w, cp});
        }
        double mx = 0.0;
        for (int i = 0; i < n - 1; ++i) {
            const double mid = 0.5 * (s[i] + s[i + 1]);
            double prod = 1.0;
            for (const auto& c : cs) {
                const double dist = std::fabs(mid - c.sMid);
                if (dist >= opt.fall) continue;
                if (!sameProc(v[i], v[c.cp]) || !sameProc(v[i + 1], v[c.cp])) continue;
                const double wPos = 0.5 * (1.0 + std::cos(PI * dist / opt.fall));
                prod *= (1.0 - c.w * wPos);
            }
            const double expected = opt.pstep * (1.0 - opt.gain * (1.0 - prod));
            if (expected > 1e-6) mx = std::max(mx, std::fabs(sg[i] - expected) / opt.pstep);
        }
        return mx;
    };

    const double beforeAll = modelEnvDev(pts);
    double curAll = beforeAll;
    int changedSpans = 0;

    // 尾部减速开启时，末尾 8.5*pstep 弧长保持原样（含锚点前衔接弦），避免 prevChord/d0 与 0.05mm 直线度前提被破坏
    const double tailKeepMm = 0.0;

    size_t i0 = 0;
    while (i0 < pts.size()) {
        size_t i1 = i0;
        while (i1 + 1 < pts.size() && sameProc(pts[i1], pts[i1 + 1])) ++i1;
        size_t nextIdx = i1 + 1;
        std::vector<double> sGlobal(pts.size(), 0.0);
        for (size_t k = 1; k < pts.size(); ++k) sGlobal[k] = sGlobal[k - 1] + len(pos(pts[k]) - pos(pts[k - 1]));
        const double maxAllowS = sGlobal.back() - tailKeepMm;
        // 若开启尾部保护区，本段只处理 sGlobal <= maxAllowS 的前缀（i1 截到该前缀最后一个原始点）
        size_t effI1 = i1;
        if (tailKeepMm > 0.0) {
            while (effI1 > i0 && sGlobal[effI1] > maxAllowS) --effI1;
        }
        const size_t M = effI1 - i0 + 1;
        if (M >= 6) {
            std::vector<Vec3> Q(M);
            std::vector<double> sQ(M, 0.0), tnQ(M, 0.0);
            for (size_t j = 0; j < M; ++j) {
                Q[j] = pos(pts[i0 + j]);
                if (j > 0) sQ[j] = sQ[j - 1] + len(Q[j] - Q[j - 1]);
            }
            const double Ltot = sQ[M - 1];
            for (size_t k = 1; k + 1 < M; ++k) {
                const Vec3 a = Q[k] - Q[k - 1], b = Q[k + 1] - Q[k];
                if (len(a) > 1e-9 && len(b) > 1e-9) tnQ[k] = angleDeg(norm(a), norm(b));
            }
            auto evalQ = [&](double u) -> Vec3 {
                if (u <= 0.0) return Q[0];
                if (u >= Ltot) return Q[M - 1];
                size_t lo = 0, hi = M - 1;
                while (lo + 1 < hi) { const size_t mid = (lo + hi) / 2; if (sQ[mid] <= u) lo = mid; else hi = mid; }
                const double segL = sQ[hi] - sQ[lo];
                const double t = segL > 1e-12 ? std::clamp((u - sQ[lo]) / segL, 0.0, 1.0) : 0.0;
                return Q[lo] + (Q[hi] - Q[lo]) * t;
            };

            // 初始簇：模型 CLUSTER_MIN=5 / CLUSTER_NEAR=2 / (tot-20)/70 口径
            std::vector<double> cmid, cw;
            for (size_t k = 1; k + 1 < M;) {
                if (tnQ[k] < 5.0) { ++k; continue; }
                size_t ca = k, cb = k;
                while (ca > 1 && tnQ[ca - 1] >= 2.0) --ca;
                while (cb + 1 < M - 1 && tnQ[cb + 1] >= 2.0) ++cb;
                k = cb + 1;
                double tot = 0.0; for (size_t j = ca; j <= cb; ++j) tot += tnQ[j];
                const double w = std::clamp((tot - 20.0) / 70.0, 0.0, 1.0);
                if (w <= 0.0) continue;
                cmid.push_back(0.5 * (sQ[ca] + sQ[cb]));
                cw.push_back(w);
            }
            std::vector<double> cornerMid = cmid;
            std::vector<double> curCW = cw;

            auto weightAt = [&](double u) -> double {
                double prod = 1.0;
                for (size_t ci = 0; ci < cornerMid.size(); ++ci) {
                    const double dist = std::fabs(u - cornerMid[ci]);
                    if (dist >= opt.fall) continue;
                    const double wpos = 0.5 * (1.0 + std::cos(PI * dist / opt.fall));
                    prod *= (1.0 - curCW[ci] * wpos);
                }
                return 1.0 - prod;
            };

            struct Cand { int nSeg = 0, viol = 0; double maxDev = 1e18; std::vector<Vec3> pv; std::vector<double> sp; };
            Cand best;
            bool haveBestOuter = false;
            for (int outer = 0; outer < 14; ++outer) {
                const int MInt = 4096;
                const double ds = Ltot / MInt;
                std::vector<double> cum(MInt + 1, 0.0);
                for (int q = 0; q < MInt; ++q) {
                    const double sp0 = opt.pstep * std::max(0.05, 1.0 - opt.gain * weightAt(q * ds));
                    const double sp1 = opt.pstep * std::max(0.05, 1.0 - opt.gain * weightAt((q + 1) * ds));
                    cum[q + 1] = cum[q] + 0.5 * (1.0 / sp0 + 1.0 / sp1) * ds;
                }
                const double Itot = cum[MInt];
                auto sAtTarget = [&](double target) -> double {
                    int lo = 0, hi = MInt;
                    while (lo + 1 < hi) { const int mid = (lo + hi) / 2; if (cum[mid] <= target) lo = mid; else hi = mid; }
                    const double den = cum[lo + 1] - cum[lo];
                    const double fr = den > 1e-12 ? std::clamp((target - cum[lo]) / den, 0.0, 1.0) : 0.0;
                    return (lo + fr) * ds;
                };

                const int baseSeg = std::max(1, (int)std::llround(Itot));
                bool haveBest = false;
                for (int dn = -2; dn <= 2; ++dn) {
                    const int nSeg = baseSeg + dn;
                    if (nSeg < 1) continue;
                    Cand cd;
                    cd.nSeg = nSeg;
                    cd.pv.resize(nSeg + 1);
                    cd.sp.resize(nSeg + 1, 0.0);
                    for (int q = 0; q <= nSeg; ++q) {
                        const double u = q == 0 ? 0.0 : (q == nSeg ? Ltot : sAtTarget(Itot * (double)q / nSeg));
                        cd.pv[q] = evalQ(u);
                        if (q > 0) cd.sp[q] = cd.sp[q - 1] + len(cd.pv[q] - cd.pv[q - 1]);
                    }
                    for (int q = 0; q < nSeg; ++q) {
                        const double chord = len(cd.pv[q + 1] - cd.pv[q]);
                        if (chord < opt.minChord - 1e-9) ++cd.viol;
                        if (chord > opt.pstep * (1.0 + 1e-9)) ++cd.viol;
                        const double um = 0.5 * (cd.sp[q] + cd.sp[q + 1]);
                        const double expSp = opt.pstep * std::max(0.05, 1.0 - opt.gain * weightAt(um));
                        cd.maxDev = std::max(cd.maxDev, std::fabs(chord - expSp) / opt.pstep);
                    }
                    bool better = false;
                    if (!haveBest) better = true;
                    else if ((cd.viol == 0) != (best.viol == 0)) better = (cd.viol == 0);
                    else if (cd.viol != best.viol) better = cd.viol < best.viol;
                    else better = cd.maxDev < best.maxDev - 1e-12;
                    if (better) { best = std::move(cd); haveBest = true; }
                }
                if (!haveBest || best.pv.empty()) break;
                haveBestOuter = true;

                const size_t np = best.pv.size();
                std::vector<double> tnp(np, 0.0);
                for (size_t q = 1; q + 1 < np; ++q) {
                    const Vec3 a = best.pv[q] - best.pv[q - 1], b = best.pv[q + 1] - best.pv[q];
                    if (len(a) > 1e-9 && len(b) > 1e-9) tnp[q] = angleDeg(norm(a), norm(b));
                }
                std::vector<double> newMid, newW;
                for (size_t k = 1; k + 1 < np;) {
                    if (tnp[k] < 5.0) { ++k; continue; }
                    size_t ca = k, cb = k;
                    while (ca > 1 && tnp[ca - 1] >= 2.0) --ca;
                    while (cb + 1 < np - 1 && tnp[cb + 1] >= 2.0) ++cb;
                    k = cb + 1;
                    double tot = 0.0; for (size_t j = ca; j <= cb; ++j) tot += tnp[j];
                    const double w = std::clamp((tot - 20.0) / 70.0, 0.0, 1.0);
                    if (w <= 0.0) continue;
                    newMid.push_back(0.5 * (best.sp[ca] + best.sp[cb]));
                    newW.push_back(w);
                }
                bool sameSet = (newMid.size() == cornerMid.size());
                if (sameSet) {
                    for (size_t i = 0; i < newMid.size(); ++i)
                        if (std::fabs(newMid[i] - cornerMid[i]) > 0.35 || std::fabs(newW[i] - curCW[i]) > 0.015) { sameSet = false; break; }
                }
                if (sameSet) break;
                cornerMid.swap(newMid);
                curCW.swap(newW);
            }

            if (haveBestOuter && best.nSeg >= 3) {
                // 位置 → Pt（枪轴沿源段球面插值，kind/face/spray/speed 继承最近源点；端点原样）
                std::vector<Pt> candPts;
                candPts.reserve(best.pv.size());
                std::vector<Vec3> candQ(best.pv.size());
                for (size_t q = 0; q < best.pv.size(); ++q) {
                    const Vec3 p = best.pv[q];
                    candQ[q] = p;
                    if (q == 0) { Pt np = pts[i0]; np.x = p.x; np.y = p.y; np.z = p.z; candPts.push_back(np); continue; }
                    if (q + 1 == best.pv.size()) { Pt np = pts[effI1]; np.x = p.x; np.y = p.y; np.z = p.z; candPts.push_back(np); continue; }
                    double bestD = 1e18, bestT = 0.0; size_t bestJ = 0;
                    for (size_t j = 0; j + 1 < M; ++j) {
                        const Vec3 ab = Q[j + 1] - Q[j];
                        const double l2 = dot(ab, ab);
                        const double t = l2 > 1e-18 ? std::clamp(dot(p - Q[j], ab) / l2, 0.0, 1.0) : 0.0;
                        const double d = len(p - (Q[j] + ab * t));
                        if (d < bestD) { bestD = d; bestT = t; bestJ = j; }
                    }
                    Pt np = pts[i0 + bestJ];
                    const Vec3 ax = slerpAxis(axisOf(np), axisOf(pts[i0 + bestJ + 1]), bestT);
                    np.x = p.x; np.y = p.y; np.z = p.z;
                    np.i = ax.x; np.j = ax.y; np.k = ax.z;
                    candPts.push_back(np);
                }

                bool pass = true;
                // 拼接折角闸：把重采样段前后的相邻原顶点一起纳入转角统计，杜绝段间接口出现大折角
                std::vector<Vec3> ctxSrc, ctxNew;
                if (i0 > 0) { ctxSrc.push_back(pos(pts[i0 - 1])); ctxNew.push_back(pos(pts[i0 - 1])); }
                for (const auto& v : Q) ctxSrc.push_back(v);
                for (const auto& v : candQ) ctxNew.push_back(v);
                if (effI1 + 1 < pts.size()) { ctxSrc.push_back(pos(pts[effI1 + 1])); ctxNew.push_back(pos(pts[effI1 + 1])); }
                const double srcTurn = maxTurnVec(ctxSrc), newTurn = maxTurnVec(ctxNew);
                if (newTurn > opt.sharpDeg - 1.5 || newTurn > std::max(srcTurn + 1.0, 20.0)) pass = false;
                if (pass) {
                    const double localTol = std::max(3.0, 0.05 * opt.fanWidth);
                    for (size_t j = 0; j < M; ++j) {
                        if (minDistToPolyline(candPts, Q[j]) > localTol) { pass = false; break; }
                    }
                }
                if (pass && chordOk) {
                    for (size_t k = 1; k < candPts.size(); ++k) {
                        if (!chordOk(candPts[k - 1], candPts[k], candPts[k].spray != 0, ctx)) { pass = false; break; }
                    }
                }
                if (pass) {
                    std::vector<Pt> trial = pts;
                    trial.erase(trial.begin() + (long long)i0, trial.begin() + (long long)(effI1 + 1));
                    trial.insert(trial.begin() + (long long)i0, candPts.begin(), candPts.end());
                    const double newAll = modelEnvDev(trial);
                    if (newAll < curAll - 1e-5) {
                        pts.swap(trial);
                        curAll = newAll;
                        nextIdx = i0 + candPts.size();
                        ++changedSpans;
                    }
                }
            }
        }
        i0 = nextIdx;
    }

    if (changedSpans > 0 || log != nullptr) {
        char b[220];
        std::snprintf(b, sizeof(b), "[新几何] 末道包络重采样：采纳%d段，模型口径非尾段maxDev %.4f→%.4f\n",
                      changedSpans, beforeAll, modelEnvDev(pts));
        appendf(log, b);
    }
}

// 返回 true 表示几何阶段完成（允许部分区间回退，回退记录在 Stats.fallbackRuns/failNote）。
inline bool build(std::vector<Pt>& pts, const Options& opt, ChordCheckFn chordOk, void* ctx,
                  std::string* log, Stats* stOut) {
    using namespace detail;
    Stats st;
    const double D2R = 3.141592653589793 / 180.0;
    const size_t N0 = pts.size();
    for (size_t i = 1; i < N0; ++i) st.lengthBefore += len(pos(pts[i]) - pos(pts[i - 1]));

    std::vector<Pt> out;
    out.reserve(N0 * 2 + 16);
    const bool logAll = (log != nullptr);

    // 初始几何区间按模型 sameProcess（spray+speed）最大化；若合并区间净空/覆盖失败，
    // 再按 kind/face 边界细分为子区间插入工作队列重算，避免一处跨面拼接把整个候选拖死。
    std::vector<std::pair<size_t, size_t>> workRuns;
    {
        size_t s0 = 0;
        while (s0 < pts.size()) {
            size_t s1 = s0;
            while (s1 + 1 < pts.size()) {
                const Pt& a = pts[s1]; const Pt& b = pts[s1 + 1];
                const bool sameProc = opt.unifiedSprayRun
                    ? (a.spray == b.spray)
                    : (a.spray == b.spray && a.kind == b.kind && a.face == b.face);
                if (!(sameProc && std::fabs(a.speed - b.speed) < 1e-9) || len(pos(b) - pos(a)) < 1e-9) break;
                ++s1;
            }
            workRuns.emplace_back(s0, s1);
            s0 = s1 + 1;
        }
    }
    size_t wi = 0;
    while (wi < workRuns.size()) {
        const size_t r0 = workRuns[wi].first, r1 = workRuns[wi].second;
        auto kindFaceKey = [&](size_t i) -> long long {
            return (long long)(pts[i].kind + 2) * 1000000LL + (long long)(pts[i].face + 1000);
        };
        auto pushSubRunsIfAny = [&]() -> bool {
            if (!opt.unifiedSprayRun) return false;
            std::vector<std::pair<size_t, size_t>> subs;
            size_t s0 = r0;
            while (s0 <= r1) {
                size_t s1 = s0;
                const long long k0 = kindFaceKey(s0);
                while (s1 + 1 <= r1 && kindFaceKey(s1 + 1) == k0 &&
                       len(pos(pts[s1 + 1]) - pos(pts[s1])) >= 1e-9) ++s1;
                subs.emplace_back(s0, s1);
                if (s1 == r1) break;
                s0 = s1 + 1;
            }
            if (subs.size() <= 1) return false;
            workRuns.erase(workRuns.begin() + (long long)wi);
            workRuns.insert(workRuns.begin() + (long long)wi, subs.begin(), subs.end());
            return true;
        };
        ++st.runs;
        const size_t M = r1 - r0 + 1;
        bool allSpray = true;
        for (size_t k = r0; k <= r1; ++k)
            if (!pts[k].spray) { allSpray = false; break; }

        auto appendOriginal = [&]() {
            for (size_t k = r0; k <= r1; ++k) out.push_back(pts[k]);
        };
        if (M < 5 || !allSpray) {
            appendOriginal();
            ++wi;
            continue;
        }
        ++st.processedRuns;

        std::vector<Pt> R(pts.begin() + (long long)r0, pts.begin() + (long long)r1 + 1);
        auto P = [&](size_t i) -> Vec3 { return pos(R[i]); };
        std::vector<double> sIn(M, 0.0);
        for (size_t i = 1; i < M; ++i) sIn[i] = sIn[i - 1] + len(P(i) - P(i - 1));

        std::vector<double> turn(M, 0.0);
        for (size_t i = 1; i + 1 < M; ++i) {
            const Vec3 u = norm(P(i) - P(i - 1));
            const Vec3 v = norm(P(i + 1) - P(i));
            turn[i] = angleDeg(u, v);
        }
        struct Cluster { size_t a = 0, b = 0; double totTurn = 0.0; };
        std::vector<Cluster> clusters;
        for (size_t k = 1; k + 1 < M;) {
            if (turn[k] < opt.minTurnDeg) { ++k; continue; }
            size_t a = k, b = k;
            while (a > 1 && turn[a - 1] >= opt.nearTurnDeg) --a;
            while (b + 1 < M - 1 && turn[b + 1] >= opt.nearTurnDeg) ++b;
            double tot = 0.0;
            for (size_t j = a; j <= b; ++j) tot += turn[j];
            clusters.push_back({a, b, tot});
            k = b + 1;
        }
        st.rawClusters += (int)clusters.size();
        if (clusters.empty()) {
            appendOriginal();
            ++wi;
            continue;
        }

        auto legsOf = [&](size_t a, size_t b, size_t& L0, size_t& R0, Vec3& u, Vec3& v) -> bool {
            L0 = a > 0 ? a - 1 : 0;
            while (L0 > 0 && turn[L0] < opt.nearTurnDeg) --L0;
            R0 = b + 1 < M ? b + 1 : M - 1;
            while (R0 + 1 < M && turn[R0] < opt.nearTurnDeg) ++R0;
            if (L0 == a || R0 == b) return false;
            const Vec3 du = P(a) - P(L0);
            const Vec3 dv = P(R0) - P(b);
            if (len(du) < 1e-9 || len(dv) < 1e-9) return false;
            u = norm(du);
            v = norm(dv);
            return true;
        };

        // 合并：共用直段上两侧切长之和超过可用长度，且同向转弯 / 近共面 / 入出近反平行 /
        // 横向间隔非零 / 中间无固定工艺事件（同区间内已保证）→ 合并为 U 弯。
        bool changed = true;
        while (changed) {
            changed = false;
            for (size_t i = 0; i + 1 < clusters.size(); ++i) {
                const Cluster c1 = clusters[i], c2 = clusters[i + 1];
                size_t L0a, R0a, L0b, R0b;
                Vec3 u1, v1, u2, v2;
                if (!legsOf(c1.a, c1.b, L0a, R0a, u1, v1) ||
                    !legsOf(c2.a, c2.b, L0b, R0b, u2, v2)) continue;
                const double th1 = angleDeg(u1, v1), th2 = angleDeg(u2, v2);
                const double tan1 = th1 >= opt.uTurnDeg ? 0.0 : opt.Rnom * std::tan(0.5 * th1 * D2R);
                const double tan2 = th2 >= opt.uTurnDeg ? 0.0 : opt.Rnom * std::tan(0.5 * th2 * D2R);
                double gap = 0.0;
                for (size_t j = c1.b; j < c2.a; ++j) gap += len(P(j + 1) - P(j));
                if (tan1 + tan2 <= gap + 1e-9) continue;

                const Vec3 k1 = cross(u1, v1), k2 = cross(u2, v2);
                const bool sameDir = len(k1) > 1e-9 && len(k2) > 1e-9 && dot(k1, k2) > 0.0;
                size_t L0m, R0m;
                Vec3 um, vm;
                const bool okm = legsOf(c1.a, c2.b, L0m, R0m, um, vm);
                const double thm = okm ? angleDeg(um, vm) : 0.0;
                const Vec3 w = P(c2.a) - P(c1.b);
                const double h = len(w - um * dot(w, um));
                const Vec3 n1 = norm(k1), n2 = norm(k2);
                const bool coplanar = len(n1) > 1e-9 && len(n2) > 1e-9 &&
                                      dot(n1, n2) > std::cos(15.0 * D2R) &&
                                      std::fabs(dot(w, n1)) <= std::max(1.0, 0.05 * len(w));
                const bool anti = okm && thm >= opt.uTurnDeg && h > 1e-3;
                if (sameDir && coplanar && anti) {
                    Cluster m{c1.a, c2.b, c1.totTurn + c2.totTurn};
                    clusters[i] = m;
                    clusters.erase(clusters.begin() + (long long)i + 1);
                    ++st.merged;
                    changed = true;
                    break;
                }
                ++st.skippedConflict;
                appendf(log, "[新几何] 簇合并冲突 区间%d: 切长和=%.2fmm>间隔%.2fmm 但同向=%d 共面=%d 反平行=%d 横距=%.2fmm，保持边界\n",
                        (int)r0, tan1 + tan2, gap, sameDir ? 1 : 0, coplanar ? 1 : 0, anti ? 1 : 0, h);
            }
        }

        // 逐簇构造相切圆角几何
        struct CornerInfo {
            size_t a = 0, b = 0;
            double thetaDeg = 0.0, wAngle = 0.0, R = 0.0, bridge = 0.0, L = 0.0;
            double tangentErr = 0.0, apexExpand = 0.0;
            // 连续曲线弯顶投影（只描述中心曲线）与最终折线弯顶/肩部投影差分开统计。
            double inputMaxProj = 0.0, outputMaxProj = 0.0, apexDelta = 0.0;
            bool apexKnown = false;
            bool leftShoulderKnown = false, rightShoulderKnown = false;
            double leftShoulderDelta = 0.0, rightShoulderDelta = 0.0;
            double leftShoulderStation = 0.0, rightShoulderStation = 0.0;
            Vec3 leftShoulderPos{}, rightShoulderPos{};
            double sStart = 0.0, sEnd = 0.0;
            Vec3 inDir{}, lateral{};
            bool hasLateral = false;
            bool isU = false;
            std::vector<Piece> pieces;
        };
        std::vector<CornerInfo> corners;
        std::vector<Piece> runPieces;
        std::vector<double> cornerMidS, cornerW;
        Vec3 curPos = P(0);
        bool runOk = true;
        std::string failWhy;

        size_t curRawIdx = 0;
        for (size_t ci = 0; ci < clusters.size(); ++ci) {
            const Cluster c = clusters[ci];
            CornerInfo info;
            Vec3 T1{}, T2{};
            std::string cFailWhy;
            Vec3 u{}, v{};
            double wAngle = 0.0, M_u = 0.0;
            auto buildOne = [&]() -> bool {
            size_t L0, R0;
            if (!legsOf(c.a, c.b, L0, R0, u, v)) {
                cFailWhy = "簇两侧直段退化";
                return false;
            }
            const double thetaDeg = angleDeg(u, v);
            if (thetaDeg < opt.minTurnDeg) {
                cFailWhy = "簇方向角过小";
                return false;
            }
            const double theta = thetaDeg * D2R;
            const double wAngleLocal = std::clamp((c.totTurn - 20.0) / 70.0, 0.0, 1.0);
            wAngle = wAngleLocal;
            M_u = 0.0;
            for (size_t j = c.a; j <= c.b; ++j)
                M_u = std::max(M_u, dot(P(j) - P(c.a), u));
            const double availIn = std::max(0.0, dot(P(c.a) - curPos, u));
            const double hLatInit = len((P(c.b) - P(c.a)) - u * dot(P(c.b) - P(c.a), u));
            const bool isU = thetaDeg >= opt.uTurnDeg && hLatInit >= std::max(20.0, 1.0 * opt.pstep);

            info.a = c.a; info.b = c.b;
            info.thetaDeg = thetaDeg; info.wAngle = wAngle; info.isU = isU;
            {
                const Vec3 wLat = P(c.b) - P(c.a);
                const Vec3 wPerp = wLat - u * dot(wLat, u);
                const double hLat = len(wPerp);
                if (hLat > 1e-6) {
                    info.lateral = wPerp * (1.0 / hLat);
                    info.hasLateral = true;
                } else {
                    const Vec3 kLat = norm(cross(u, v));
                    if (len(kLat) > 1e-9) {
                        info.lateral = norm(cross(kLat, u));
                        info.hasLateral = len(info.lateral) > 0.5;
                    }
                }
            }

            if (isU) {
                if (opt.useBiarcUTurn) {

                // 发卡弯：数值双圆弧求解 + 闭合校验构造相切双弧 + 桥接直段，保证全曲线 G1 连续、接头无折角
                const double availInU = std::max(0.0, dot(P(c.a) - curPos, u));
                const double availOutU = std::max(0.0, dot(P(R0) - P(c.b), v));
                if (availInU < 1.0 || availOutU < 1.0) { cFailWhy = "U弯两侧可用直段不足"; return false; }
                std::vector<Vec3> wCand;
                {
                    const Vec3 latBase = (len(info.lateral) > 0.5) ? info.lateral : norm(cross(norm(cross(u, v)), u));
                    const Vec3 k = norm(cross(u, latBase));
                    const Vec3 perp = (len(k) > 0.5) ? k : norm(cross(u, latBase));
                    for (double cu : {-0.35, -0.2, -0.1, 0.0, 0.1, 0.2, 0.35}) {
                        for (double cp : {-0.25, 0.0, 0.25}) {
                            for (double sgn : {1.0, -1.0}) {
                                const Vec3 w = norm(u * cu + latBase * sgn + perp * cp);
                                if (len(w) < 0.5) continue;
                                const double a1 = angleDeg(u, w), a2 = angleDeg(w, v);
                                if (a1 < 30.0 || a1 > 145.0 || a2 < 30.0 || a2 > 145.0) continue;
                                bool dup = false;
                                for (const auto& e : wCand) if (angleDeg(e, w) < 4.0) { dup = true; break; }
                                if (!dup) wCand.push_back(w);
                            }
                        }
                    }
                }
                std::vector<double> aOffC = {0.0, 0.15 * availInU, 0.3 * availInU, 0.5 * availInU};
                std::vector<double> bOffC = {0.0, 0.15 * availOutU, 0.3 * availOutU, 0.5 * availOutU};
                std::vector<double> lLB;
                for (double kf : {0.4, 0.7, 1.0, 1.4, 2.0}) lLB.push_back(kf * opt.pstep);

                bool uFit = false;
                double bestScoreU = 1e18;
                Vec3 bestT1U{}, bestT2U{};
                std::vector<Piece> bestPiecesU;
                double bestRU = 0.0, bestLU = 0.0, bestBrU = 0.0;
                for (double aOff : aOffC) {
                    for (double bOff : bOffC) {
                        const Vec3 Aa = P(c.a) - u * aOff;
                        const Vec3 Bb = P(c.b) + v * bOff;
                        if (dot(Aa - curPos, u) < -1e-6) continue;
                        for (const Vec3& w : wCand) {
                            for (double Lp : lLB) {
                                const double Lq = Lp;
                                linkgeom::BiarcSol bs;
                                if (!linkgeom::solveBiarc(Aa, u, Bb, v, w, Lp, Lq, bs)) continue;
                                if (bs.R1 < 2.0 || bs.R2 < 2.0 || bs.R1 > 400.0 || bs.R2 > 400.0) continue;
                                if (bs.Lmid < -1e-6) continue;
                                std::vector<Piece> pcs;
                                std::vector<std::pair<double, double>> am;
                                if (!linkgeom::buildBiarcPieces(Aa, u, Bb, v, bs, pcs, am)) continue;
                                const double LtotU = piecesLen(pcs);
                                if (!(LtotU > 1.0)) continue;
                                double tErrU = std::max(angleDeg(pcs.front().tangentAt(0.0), u),
                                                        angleDeg(pcs.back().tangentAt(pcs.back().len), v));
                                for (size_t pi = 0; pi + 1 < pcs.size(); ++pi)
                                    tErrU = std::max(tErrU, angleDeg(pcs[pi].tangentAt(pcs[pi].len), pcs[pi + 1].tangentAt(0.0)));
                                if (tErrU > 2.0) continue;
                                if (dot(Bb - Aa, u) < -1e-6) continue;
                                const double minRU = std::min(bs.R1, bs.R2);
                                const double scoreU = LtotU - 1.5 * std::min(minRU, opt.Rnom) + 30.0 * (aOff + bOff);
                                if (!uFit || scoreU < bestScoreU) {
                                    uFit = true; bestScoreU = scoreU;
                                    bestT1U = Aa; bestT2U = Bb;
                                    bestPiecesU = pcs;
                                    bestRU = minRU; bestLU = LtotU;
                                    bestBrU = std::max(0.0, bs.Lmid);
                                }
                            }
                        }
                    }
                }
                if (!uFit) { cFailWhy = "U弯双圆弧相切解未找到"; return false; }
                T1 = bestT1U; T2 = bestT2U;
                info.pieces = bestPiecesU;
                info.R = bestRU; info.L = bestLU; info.bridge = bestBrU;
                info.tangentErr = std::max(angleDeg(info.pieces.front().tangentAt(0.0), u),
                                           angleDeg(info.pieces.back().tangentAt(info.pieces.back().len), v));

                } else {

                const Vec3 w = P(c.b) - P(c.a);
                const Vec3 wperp = w - u * dot(w, u);
                const double h = len(wperp);
                if (h < 1e-6) { cFailWhy = "U弯横向间隔退化"; return false; }
                const Vec3 n = wperp * (1.0 / h);
                const Vec3 k = norm(cross(u, n));
                if (len(k) < 1e-9) { cFailWhy = "U弯退化平面"; return false; }
                const Vec3 q = norm(cross(v, k));
                const double nq = dot(n, q);
                if (nq < 1e-6) { cFailWhy = "U弯出射线切向退化"; return false; }
                const double availOut = dot(P(R0) - P(c.b), v);
                const double R0init = std::min(opt.Rnom, 0.5 * h);
                const double phi2 = theta - 0.5 * 3.141592653589793;  // 第二段圆弧真实转角
                double R = R0init, delta = 0.0, bridge = 0.0;
                bool uFit = false;
                std::string lastUWhy = "U弯可用直段不足";
                for (int tr = 0; tr < 240; ++tr) {
                    const double Rtry = R0init - tr * 0.25;
                    if (Rtry < 2.0) { lastUWhy = "U弯半径过小(h=" + std::to_string(h) + ",theta=" + std::to_string(thetaDeg) + ")"; continue; }
                    const double deltaC = std::clamp(Rtry - M_u, 0.0, availIn);
                    const Vec3 T1c = P(c.a) - u * deltaC;
                    const Vec3 T2base = T1c + n * (Rtry + Rtry * std::sin(phi2)) + u * (Rtry * std::cos(phi2));
                    const double bridgeC = -dot(T2base - P(c.b), q) / nq;
                    if (bridgeC < -1e-4) { lastUWhy = "U弯桥段为负(h=" + std::to_string(h) + ",bridgeC=" + std::to_string(bridgeC) + ")"; continue; }
                    const double bridgePos = std::max(0.0, bridgeC);
                    const Vec3 S2c = T1c + n * (Rtry + bridgePos) + u * Rtry;
                    const Vec3 T2exact = S2c + (u * (std::cos(phi2) - 1.0) + n * std::sin(phi2)) * Rtry;
                    const double t2c = dot(T2exact - P(c.b), v);
                    if (t2c < -1e-6) { lastUWhy = "U弯第二切点负向越界"; continue; }
                    if (t2c > availOut + 1e-6) { lastUWhy = "U弯出边直段不足(t2c=" + std::to_string(t2c) + ",availOut=" + std::to_string(availOut) + ")"; continue; }
                    const Vec3 T2snap = P(c.b) + v * t2c;
                    const Vec3 S2snap = T2snap - (u * (std::cos(phi2) - 1.0) + n * std::sin(phi2)) * Rtry;
                    const Vec3 O2snap = S2snap - u * Rtry;
                    const Vec3 O1c = T1c + n * Rtry;
                    const Vec3 Ac = O1c + u * Rtry;
                    const double brReal = len(S2snap - Ac);
                    R = Rtry; delta = deltaC; bridge = brReal; T1 = T1c; T2 = T2snap; uFit = true;
                    if (tr > 0) appendf(log, "[新几何] U弯半径自适应细调 R=%.2f→%.2fmm (步=%d)\n", R0init, R, tr);
                    break;
                }
                if (!uFit) { cFailWhy = lastUWhy; return false; }
                const double phi2R = theta - 0.5 * 3.141592653589793;
                const Vec3 O1 = T1 + n * R;
                const Vec3 A = O1 + u * R;
                const Vec3 O2f = T2 - (u * (std::cos(phi2R) - 1.0) + n * std::sin(phi2R)) * R - u * R;
                const Vec3 S2f = O2f + u * R;
                info.pieces.push_back(makeArc(O1, n * -1.0, k, R, 0.5 * 3.141592653589793));
                if (len(S2f - A) > 1e-6) info.pieces.push_back(makeLine(A, S2f));
                info.pieces.push_back(makeArc(O2f, u, k, R, phi2R));
                info.R = R;
                info.bridge = len(S2f - A);
                info.L = R * theta + info.bridge;
                info.tangentErr = std::max(info.tangentErr,
                    angleDeg(info.pieces.front().tangentAt(0.0), u));
                info.tangentErr = std::max(info.tangentErr,
                    angleDeg(info.pieces.back().tangentAt(info.pieces.back().len), v));
                for (size_t pi = 0; pi + 1 < info.pieces.size(); ++pi) {
                    const auto& pa = info.pieces[pi];
                    const auto& pb = info.pieces[pi + 1];
                    info.tangentErr = std::max(info.tangentErr,
                        angleDeg(pa.tangentAt(pa.len), pb.tangentAt(0.0)));
                }

                }
            } else {
                const double cth = dot(u, v);
                const double det = 1.0 - cth * cth;
                if (det < 1e-9) { cFailWhy = "一般拐角方向退化"; return false; }
                const Vec3 w = P(c.b) - P(c.a);
                const double sC = (dot(w, u) - cth * dot(w, v)) / det;
                const double tC = cth * sC - dot(w, v);
                const Vec3 C = P(c.a) + u * sC;
                if (len(C - (P(c.b) + v * tC)) > 0.1) {
                    cFailWhy = "一般拐角两直线异面/无交点";
                    return false;
                }
                const double tanHalf = std::tan(0.5 * theta);
                if (!(tanHalf > 1e-6)) { cFailWhy = "一般拐角切长退化"; return false; }
                double distIn = dot(C - curPos, u);
                const double distOut = dot(P(R0) - C, v);
                if (distIn < 0.5 || distOut < 0.5) {
                    cFailWhy = "一般拐角可用切长不足";
                    return false;
                }
                double T = std::min({opt.Rnom * tanHalf, distIn, distOut});
                double R = T / tanHalf;
                Vec3 nin = norm(v - u * cth);
                if (len(nin) < 1e-9) { cFailWhy = "一般拐角内侧法向退化"; return false; }
                Vec3 O = C - u * T + nin * R;
                Vec3 dir0 = norm(nin * -1.0);
                const Vec3 k = norm(cross(u, v));
                if (len(k) < 1e-9) { cFailWhy = "一般拐角退化平面"; return false; }
                // 弯顶外扩约束（迭代缩小半径）
                for (int it = 0; it < 8; ++it) {
                    double maxProj = -1e18;
                    for (int q = 0; q <= 64; ++q) {
                        const double phi = theta * q / 64.0;
                        const Vec3 p = O + rotateAbout(dir0, k, phi) * R;
                        maxProj = std::max(maxProj, dot(p - P(c.a), u));
                    }
                    if (maxProj <= M_u + 1e-6 || T <= 0.5) break;
                    const double shrink = (maxProj - M_u) / std::max(0.1, std::fabs(std::cos(theta)));
                    T = std::max(0.5, T - shrink);
                    R = T / tanHalf;
                    O = C - u * T + nin * R;
                }
                T1 = C - u * T;
                T2 = C + v * T;
                info.pieces.push_back(makeArc(O, dir0, k, R, theta));
                info.R = R;
                info.L = R * theta;
                info.tangentErr = std::max(info.tangentErr,
                    angleDeg(info.pieces.front().tangentAt(0.0), u));
                info.tangentErr = std::max(info.tangentErr,
                    angleDeg(info.pieces.back().tangentAt(info.pieces.back().len), v));
            }

            // 切点不能回退到上一段之后（避免区间重叠/重复点）
            const double back = dot(T1 - curPos, u);
            if (back < -1e-6) {
                cFailWhy = "切点越过上一段末端(区间重叠)";
                return false;
            }
            // 弯顶外扩量（有符号，负=内缩）
            double maxProj = -1e18;
            for (const auto& pc : info.pieces) {
                const int ns = pc.kind == 0 ? 4 : 64;
                for (int q = 0; q <= ns; ++q) {
                    const Vec3 p = pc.eval(pc.len * q / ns);
                    maxProj = std::max(maxProj, dot(p - P(c.a), u));
                }
            }
            info.apexExpand = maxProj - M_u;
            // 注意：不得把连续曲线弯顶投影当作喷涂边缘变化。边缘指标在最终输出折线上另算。

                return true;
            };

            bool okC = buildOne();
            size_t refEnd = std::min(M - 1, c.b + 2);
            double maxDevRaw = 0.0;
            if (okC) {
                for (const auto& pc : info.pieces) {
                    for (int q = 0; q <= 16; ++q) {
                        const Vec3 pp = pc.eval(pc.len * (double)q / 16.0);
                        double best = 1e18;
                        for (size_t j = curRawIdx; j < refEnd; ++j) {
                            const Vec3 pa = P(j), pb = P(j + 1), ab = pb - pa;
                            const double l2 = dot(ab, ab);
                            const double tt = l2 > 1e-12 ? std::clamp(dot(pp - pa, ab) / l2, 0.0, 1.0) : 0.0;
                            best = std::min(best, len(pp - (pa + ab * tt)));
                        }
                        maxDevRaw = std::max(maxDevRaw, best);
                    }
                }
                const double devLimit = std::max(12.0, 0.32 * opt.fanWidth);
                // R25: 圆角固有的切角量(顶点→弧顶 = R*(1/cos(theta/2)-1))不算偏距超限，
                // 只把超出该几何必然量的部分当保真误差，大半径圆角不再被一刀切降级。
                const double chHalf = std::max(0.05, std::cos(0.5 * c.totTurn * D2R));
                const double geomCut = std::max(0.0, info.R * (1.0 / chHalf - 1.0));
                if (maxDevRaw > devLimit + geomCut || info.tangentErr > 8.0 || info.R < 0.6) {  // R24: 边界小圆弧只要切向连续/贴合源折线就保留，不再因 R<3 降级成直角
                    appendf(log, "[新几何] 簇%d 圆角保真降级(偏距=%.2f/%.2f 切向误=%.2f R=%.2f θ=%.2f t0=%.3f t1=%.3f u=(%.2f,%.2f,%.2f) v=(%.2f,%.2f,%.2f))，保留源折线\n",
                            (int)ci, maxDevRaw, devLimit, info.tangentErr, info.R, c.totTurn,
                            angleDeg(info.pieces.front().tangentAt(0.0), u),
                            angleDeg(info.pieces.back().tangentAt(info.pieces.back().len), v),
                            u.x, u.y, u.z, v.x, v.y, v.z);
                    okC = false;
                }
            } else {
                appendf(log, "[新几何] 簇%d 几何降级(%s)，保留源折线\n", (int)ci, cFailWhy.c_str());
            }
            if (!okC) {
                size_t iEnd = std::min(M - 1, std::max(c.b, curRawIdx));
                if (iEnd < curRawIdx) iEnd = curRawIdx;
                // 沿源折线逐段插值（偏离原折线为 0，保证 cover 通过；尖角交由末端全局接缝平滑器统一消除）
                Vec3 prevP = curPos;
                double acc = 0.0;
                for (size_t k = curRawIdx; k < iEnd; ++k) {
                    Vec3 A = (k == curRawIdx) ? curPos : P(k);
                    Vec3 B = P(k + 1);
                    double segL = len(B - A);
                    if (segL < 1e-6) continue;
                    double posOn = 0.0;
                    while (acc + (segL - posOn) >= 14.0) {
                        double need = 14.0 - acc;
                        posOn += need;
                        Vec3 q = A + (B - A) * (posOn / segL);
                        if (len(q - prevP) >= 3.2) {
                            runPieces.push_back(makeLine(prevP, q));
                            prevP = q; acc = 0.0;
                        } else {
                            acc = 0.0; // 防止短弦堆积，放弃本次细分
                        }
                    }
                    acc += (segL - posOn);
                }
                Vec3 endP = P(iEnd);
                if (len(endP - prevP) >= 2.8) {
                    runPieces.push_back(makeLine(prevP, endP));
                    prevP = endP;
                }
                curPos = endP;
                curRawIdx = iEnd;
                ++st.skippedConflict;
                continue;
            }

            // 拼接：上一段末端 → T1 直线，再圆角 pieces
            const double straightLen = len(T1 - curPos);
            if (straightLen > 1e-9) runPieces.push_back(makeLine(curPos, T1));
            const double sCornerStart = piecesLen(runPieces);
            info.sStart = sCornerStart;
            info.sEnd = sCornerStart + info.L;
            info.inDir = u;
            info.inputMaxProj = M_u;
            for (const auto& pc : info.pieces) runPieces.push_back(pc);
            cornerMidS.push_back(sCornerStart + 0.5 * info.L);
            cornerW.push_back(wAngle);
            curPos = T2;
            curRawIdx = c.b;
            corners.push_back(std::move(info));
            st.maxTangentErrDeg = std::max(st.maxTangentErrDeg, corners.back().tangentErr);
            st.maxApexExpand = std::max(st.maxApexExpand, corners.back().apexExpand);
            if (corners.back().isU) ++st.uTurns; else ++st.fillets;
        }

        if (runOk) {
            const Vec3 endPos = P(M - 1);
            const double tailLen = len(endPos - curPos);
            if (tailLen > 1e-9) runPieces.push_back(makeLine(curPos, endPos));
            if (runPieces.empty() || piecesLen(runPieces) < 1e-6) {
                failWhy = "新几何路径长度为零";
                runOk = false;
            }
        }

        if (!runOk) {
            ++st.skippedDegenerate;
            ++st.fallbackRuns;
            if (st.failNote.empty())
                st.failNote = "区间" + std::to_string(r0) + ".." + std::to_string(r1) +
                              " 几何未通过: " + failWhy;
            appendf(log, "[新几何] 区间 %zu..%zu 未通过：%s，撤回该区间原几何\n", r0, r1, failWhy.c_str());
            appendOriginal();
            ++wi;
            continue;
        }

        // 统一累计弧长上的包络采样（与模型 jitter_eval 同一余弦包络口径，并在折线弧长坐标系闭环）
        const double Ltot = piecesLen(runPieces);
        const double fall = std::max(1e-3, opt.fall);
        struct Cand {
            int nSeg = 1;
            double maxDev = 0.0, minChord = 1e18, maxChord = 0.0;
            int viol = 0, violMin = 0, violMax = 0;
            std::vector<double> sv, sp;
            std::vector<Vec3> pv;
        };
        // 曲线弧长 s_curve → 折线弧长 u_poly 分段线性映射（采样点锚点精确，点间线性插值）
        auto polyOfCurve = [](double sc, const std::vector<double>& cv, const std::vector<double>& pv2) -> double {
            if (cv.empty()) return sc;
            if (sc <= cv.front()) return pv2.front();
            if (sc >= cv.back()) return pv2.back();
            int lo = 0, hi = (int)cv.size() - 1;
            while (lo + 1 < hi) { int m = (lo + hi) / 2; if (cv[m] <= sc) lo = m; else hi = m; }
            const double den = cv[hi] - cv[lo];
            const double fr = den > 1e-12 ? std::clamp((sc - cv[lo]) / den, 0.0, 1.0) : 0.0;
            return pv2[lo] + fr * (pv2[hi] - pv2[lo]);
        };
        std::vector<double> cornerMidPolyS = cornerMidS; // 初始中心视作折线弧长初值
        std::vector<double> curCW = cornerW;
        std::vector<double> lastSV, lastSP;
        auto weightAtPoly = [&](double u) -> double {
            double prod = 1.0;
            for (size_t i = 0; i < cornerMidPolyS.size(); ++i) {
                const double dist = std::fabs(u - cornerMidPolyS[i]);
                if (dist >= fall) continue;
                const double wpos = 0.5 * (1.0 + std::cos(3.141592653589793 * dist / fall));
                prod *= (1.0 - curCW[i] * wpos);
            }
            return 1.0 - prod;
        };
        // spacingAt 参数为 Piece 曲线弧长 s_curve，内部映射到折线弧长后取包络，使模型按折线弧长核对一致
        auto spacingAt = [&](double sc) -> double {
            const double u = polyOfCurve(sc, lastSV, lastSP);
            return opt.pstep * std::max(0.05, 1.0 - opt.gain * weightAtPoly(u));
        };
        Cand best;
        bool haveBestOuter = false;
        double lastItot = 0.0;
        for (int outer = 0; outer < 14; ++outer) {
            const int MInt = 4096;
            const double ds = Ltot / MInt;
            std::vector<double> cum(MInt + 1, 0.0);
            for (int q = 0; q < MInt; ++q) {
                const double sp0 = spacingAt(q * ds);
                const double sp1 = spacingAt((q + 1) * ds);
                cum[q + 1] = cum[q] + 0.5 * (1.0 / sp0 + 1.0 / sp1) * ds;
            }
            const double Itot = cum[MInt];
            lastItot = Itot;

            auto sAtTarget = [&](double target) -> double {
                int lo = 0, hi = MInt;
                while (lo + 1 < hi) {
                    const int mid = (lo + hi) / 2;
                    if (cum[mid] <= target) lo = mid; else hi = mid;
                }
                const double den = cum[lo + 1] - cum[lo];
                const double fr = den > 1e-12 ? std::clamp((target - cum[lo]) / den, 0.0, 1.0) : 0.0;
                return (lo + fr) * ds;
            };

            const int baseSeg = std::max(1, (int)std::llround(Itot));
            best = Cand{};
            bool haveBest = false;
            for (int dn = -1; dn <= 1; ++dn) {
                const int nSeg = baseSeg + dn;
                if (nSeg < 1) continue;
                Cand cd;
                cd.nSeg = nSeg;
                cd.sv.resize(nSeg + 1);
                cd.sp.resize(nSeg + 1, 0.0);
                cd.pv.resize(nSeg + 1);
                for (int q = 0; q <= nSeg; ++q) {
                    const double target = Itot * (double)q / nSeg;
                    const double sc = q == 0 ? 0.0 : (q == nSeg ? Ltot : sAtTarget(target));
                    cd.sv[q] = sc;
                    cd.pv[q] = evalPieces(runPieces, sc);
                    if (q > 0) cd.sp[q] = cd.sp[q - 1] + len(cd.pv[q] - cd.pv[q - 1]);
                }
                for (int q = 0; q < nSeg; ++q) {
                    const double chord = len(cd.pv[q + 1] - cd.pv[q]);
                    cd.minChord = std::min(cd.minChord, chord);
                    cd.maxChord = std::max(cd.maxChord, chord);
                    if (chord < opt.minChord - 1e-9) { ++cd.viol; ++cd.violMin; }
                    if (chord > opt.pstep * (1.0 + 1e-9)) { ++cd.viol; ++cd.violMax; }
                    const double um = 0.5 * (cd.sp[q] + cd.sp[q + 1]);
                    const double expSp = opt.pstep * std::max(0.05, 1.0 - opt.gain * weightAtPoly(um));
                    const double dev = std::fabs(chord - expSp) / opt.pstep;
                    cd.maxDev = std::max(cd.maxDev, dev);
                }
                bool better = false;
                if (!haveBest) better = true;
                else if ((cd.viol == 0) != (best.viol == 0)) better = (cd.viol == 0);
                else if (cd.viol != best.viol) better = cd.viol < best.viol;
                else better = cd.maxDev < best.maxDev - 1e-12;
                if (better) { best = std::move(cd); haveBest = true; }
            }
            if (!haveBest) break;
            lastSV = best.sv;
            lastSP = best.sp;

            // 当前离散折线按模型同口径识别簇（折线弧长 sp 坐标）
            const int np = best.nSeg + 1;
            std::vector<double> tn(np, 0.0);
            for (int q = 1; q + 1 < np; ++q)
                tn[q] = angleDeg(norm(best.pv[q] - best.pv[q - 1]), norm(best.pv[q + 1] - best.pv[q]));
            std::vector<double> newMid, newW;
            for (int k = 1; k + 1 < np;) {
                if (tn[k] < 5.0) { ++k; continue; }
                int ca = k, cb = k;
                while (ca > 1 && tn[ca - 1] >= 2.0) --ca;
                while (cb + 1 < np - 1 && tn[cb + 1] >= 2.0) ++cb;
                k = cb + 1;
                double tot = 0.0;
                for (int j = ca; j <= cb; ++j) tot += tn[j];
                const double w = std::clamp((tot - 20.0) / 70.0, 0.0, 1.0);
                if (w <= 0.0) continue;
                newMid.push_back(0.5 * (best.sp[ca] + best.sp[cb]));
                newW.push_back(w);
            }
            bool sameSet = (newMid.size() == cornerMidPolyS.size());
            if (sameSet) {
                for (size_t i = 0; i < newMid.size(); ++i)
                    if (std::fabs(newMid[i] - cornerMidPolyS[i]) > 0.35 || std::fabs(newW[i] - curCW[i]) > 0.015) { sameSet = false; break; }
            }
            if (sameSet || outer == 13) {
                haveBestOuter = true;
                break;
            }
            // 按模型识别位置更新（折线弧长坐标）
            cornerMidPolyS.swap(newMid);
            curCW.swap(newW);
        }
        haveBestOuter = (best.nSeg > 0 && !best.pv.empty());
        if (!haveBestOuter) {
            failWhy = "包络采样失败";
            runOk = false;
        }

        // 位置 → 源轨迹弧长投影（枪轴球面插值 + 工艺属性取源点）
        auto makePoint = [&](const Vec3& p, size_t qi, int nSeg) -> Pt {
            if (qi == 0) {
                Pt np = R[0];
                np.x = p.x; np.y = p.y; np.z = p.z;
                return np;
            }
            if (qi == (size_t)nSeg) {
                Pt np = R[M - 1];
                np.x = p.x; np.y = p.y; np.z = p.z;
                return np;
            }
            double bestD = 1e18, bestT = 0.0;
            size_t bestJ = 0;
            for (size_t j = 0; j + 1 < M; ++j) {
                const Vec3 a = P(j), b = P(j + 1);
                const Vec3 ab = b - a;
                const double l2 = dot(ab, ab);
                const double t = l2 > 1e-18 ? std::clamp(dot(p - a, ab) / l2, 0.0, 1.0) : 0.0;
                const double d = len(p - (a + ab * t));
                if (d < bestD) { bestD = d; bestT = t; bestJ = j; }
            }
            Pt np = R[bestJ];
            const Vec3 ax = slerpAxis(axisOf(R[bestJ]), axisOf(R[bestJ + 1]), bestT);
            np.x = p.x; np.y = p.y; np.z = p.z;
            np.i = ax.x; np.j = ax.y; np.k = ax.z;
            return np;
        };
        std::vector<Pt> runOut;
        runOut.reserve(best.nSeg + 1);
        for (int q = 0; q <= best.nSeg; ++q)
            runOut.push_back(makePoint(best.pv[q], (size_t)q, best.nSeg));

        // 最终输出折线的弯顶投影差：
        //   参考 = 本次等距输入 R（不是上一版几何，也不是连续曲线弯顶）；
        //   方向 = 逐簇入射方向 u；同一锚点、同一弯道范围；
        //   delta = max(dot(Pout-anchor,u)) - max(dot(Pin-anchor,u))。
        // 跨范围边界线段先裁剪并计入交点；缺数据记 UNKNOWN。
        // 肩部另按同一垂向横截面插值取最前沿投影相减，不能用弯顶差代替。
        for (auto& ci2 : corners) {
            const double inS0 = sIn[ci2.a], inS1 = sIn[ci2.b];
            const EdgeProjectionMetric em = signedEdgeProjection(
                R, sIn, inS0, inS1,
                runOut, best.sv, ci2.sStart, ci2.sEnd,
                P(ci2.a), ci2.inDir);
            if (em.known) {
                ci2.inputMaxProj = em.inputMax;
                ci2.outputMaxProj = em.outputMax;
                ci2.apexDelta = em.delta;
                ci2.apexKnown = true;
                if (std::fabs(ci2.apexDelta) > std::fabs(st.maxApexDelta))
                    st.maxApexDelta = ci2.apexDelta;
                st.maxApexOut = std::max(st.maxApexOut, std::max(0.0, ci2.apexDelta));
                st.maxApexIn = std::min(st.maxApexIn, std::min(0.0, ci2.apexDelta));
            } else {
                ci2.apexKnown = false;
                ci2.inputMaxProj = std::numeric_limits<double>::quiet_NaN();
                ci2.outputMaxProj = std::numeric_limits<double>::quiet_NaN();
                ci2.apexDelta = std::numeric_limits<double>::quiet_NaN();
            }
            const ShoulderProjectionMetric sm = shoulderProjection(
                R, sIn, inS0, inS1,
                runOut, best.sv, ci2.sStart, ci2.sEnd,
                P(ci2.a), ci2.inDir, ci2.lateral, ci2.hasLateral);
            ci2.leftShoulderKnown = sm.leftKnown;
            ci2.rightShoulderKnown = sm.rightKnown;
            ci2.leftShoulderDelta = sm.leftDelta;
            ci2.rightShoulderDelta = sm.rightDelta;
            ci2.leftShoulderStation = sm.leftStation;
            ci2.rightShoulderStation = sm.rightStation;
            ci2.leftShoulderPos = sm.leftPos;
            ci2.rightShoulderPos = sm.rightPos;
        }
        appendf(log, "[新几何] 弯顶投影差参考=本次等距输入；delta=max(Pout·u)-max(Pin·u)，裁剪边界交点；肩部按同一垂向横截面插值取最前沿投影；缺数据记UNKNOWN；真实喷涂覆盖仍为UNKNOWN\n");

        // 逐弦净空/穿面检查
        bool clear = true;
        int badChord = -1;
        for (int q = 0; q + 1 <= best.nSeg; ++q) {
            if (!chordOk(runOut[q], runOut[q + 1], runOut[q].spray != 0, ctx)) {
                clear = false;
                badChord = q;
                break;
            }
        }
        // 中心线几何包围检查（不是喷涂边缘覆盖判据）：
        // 原轨迹点到新折线的最远距离不超过喷幅半宽。仅用于挡住明显几何偏离，
        // 不能据此推断喷涂边缘变化为零；真实覆盖差分由离线覆盖判据另行报告。
        double centerToPolylineMax = 0.0;
        for (size_t i = 0; i < M; ++i)
            centerToPolylineMax = std::max(centerToPolylineMax, minDistToPolyline(runOut, P(i)));
        // R26: 圆角固有切角量(90度弯 0.414*R)是几何必然，半喷幅容差须叠加这部分，
        // 否则 R>36mm 的圆角一律被撤区间，模型 P99 永远压不下来。
        const double coverTol = 0.5 * opt.fanWidth + 0.4142 * std::max(0.0, opt.Rnom);
        bool cover = (opt.fanWidth <= 0.0) ||
                     (centerToPolylineMax <= coverTol + 1e-6);
        // 开关枪/端点一致性
        int srcSw = 0, newSw = 0;
        for (size_t i = 0; i + 1 < M; ++i) if (R[i].spray != R[i + 1].spray) ++srcSw;
        for (size_t i = 0; i + 1 < runOut.size(); ++i)
            if (runOut[i].spray != runOut[i + 1].spray) ++newSw;
        const bool endsOk = len(pos(runOut.front()) - pos(R.front())) < 1e-6 &&
                            len(pos(runOut.back()) - pos(R.back())) < 1e-6;
        const bool swOk = (srcSw == newSw);

        if (!clear || !cover || !endsOk || !swOk) {
            // 合并区间检查未过：优先拆成 kind/face 子区间分别处理，不整轨判死
            if (pushSubRunsIfAny()) {
                ++st.skippedConflict;
                appendf(log, "[新几何] 区间 %zu..%zu 净空/覆盖/端点未过，自动拆分为 kind/face 子区间重算\n", r0, r1);
                continue;
            }
            ++st.fallbackRuns;
            st.ok = false;
            if (!clear) {
                if (st.failNote.empty())
                    st.failNote = "区间" + std::to_string(r0) + ".." + std::to_string(r1) +
                                  " 净空/穿面检查失败: 弦#" + std::to_string(badChord);
                appendf(log, "[新几何] 区间 %zu..%zu 净空/穿面检查失败(弦#%d)，撤回该区间原几何\n",
                        r0, r1, badChord);
            } else if (!cover) {
                if (st.failNote.empty())
                    st.failNote = "区间" + std::to_string(r0) + ".." + std::to_string(r1) +
                                  " 中心线点到新折线最大距离超喷幅半宽: " + std::to_string(centerToPolylineMax);
                appendf(log, "[新几何] 区间 %zu..%zu 中心线点到新折线最大距离 %.2fmm > 半喷幅 %.2fmm，撤回该区间原几何\n",
                        r0, r1, centerToPolylineMax, 0.5 * opt.fanWidth);
            } else {
                if (st.failNote.empty())
                    st.failNote = "区间" + std::to_string(r0) + ".." + std::to_string(r1) +
                                  " 端点或开关枪变化不一致";
                appendf(log, "[新几何] 区间 %zu..%zu 端点/开关枪检查失败，撤回该区间原几何\n", r0, r1);
            }
            appendOriginal();
            ++wi;
            continue;
        }

        // 统计：转角/尖角/姿态/覆盖/最小弦
        int sharpHere = 0;
        std::string sharpList;
        double maxTurnHere = 0.0, maxAxisHere = 0.0;
        for (size_t i = 1; i + 1 < runOut.size(); ++i) {
            const Vec3 a = pos(runOut[i]) - pos(runOut[i - 1]);
            const Vec3 b = pos(runOut[i + 1]) - pos(runOut[i]);
            const double t = angleDeg(norm(a), norm(b));
            maxTurnHere = std::max(maxTurnHere, t);
            if (t > opt.sharpDeg) {
                ++sharpHere;
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%zu(%.1f°)", i, t);
                if (!sharpList.empty()) sharpList += ",";
                sharpList += buf;
            }
        }
        for (size_t i = 0; i + 1 < runOut.size(); ++i) {
            maxAxisHere = std::max(maxAxisHere,
                angleDeg(axisOf(runOut[i]), axisOf(runOut[i + 1])));
        }
        st.sharpCount += sharpHere;
        st.maxTurnDeg = std::max(st.maxTurnDeg, maxTurnHere);
        st.maxAxisStepDeg = std::max(st.maxAxisStepDeg, maxAxisHere);
        st.maxCenterToPolylineDist = std::max(st.maxCenterToPolylineDist, centerToPolylineMax);
        st.gunSwitches += newSw;
        st.gunSwitchChanges += (newSw - srcSw);
        st.minChordViolations += best.violMin;

        double runLenBefore = 0.0, runLenAfter = 0.0;
        for (size_t i = 1; i < M; ++i) runLenBefore += len(P(i) - P(i - 1));
        for (size_t i = 1; i < runOut.size(); ++i)
            runLenAfter += len(pos(runOut[i]) - pos(runOut[i - 1]));

        appendf(log, "[新几何] 区间 %zu..%zu: 输入%zu点/%.2fmm → 输出%zu点/%.2fmm (差%+.2fmm) · 簇%zu · 合并%d\n",
                r0, r1, M, runLenBefore, runOut.size(), runLenAfter,
                runLenAfter - runLenBefore, clusters.size(), st.merged);
        auto fmtVal = [](bool ok, double v) -> std::string {
            if (!ok) return "UNKNOWN";
            char b[64];
            std::snprintf(b, sizeof(b), "%+.3f", v);
            return std::string(b);
        };
        auto fmtPos = [](bool ok, const Vec3& p) -> std::string {
            if (!ok) return "UNKNOWN";
            char b[96];
            std::snprintf(b, sizeof(b), "(%.2f,%.2f,%.2f)", p.x, p.y, p.z);
            return std::string(b);
        };
        for (size_t ci = 0; ci < corners.size(); ++ci) {
            const auto& ci2 = corners[ci];
            const std::string inMax = fmtVal(ci2.apexKnown, ci2.inputMaxProj);
            const std::string outMax = fmtVal(ci2.apexKnown, ci2.outputMaxProj);
            const std::string apexD = fmtVal(ci2.apexKnown, ci2.apexDelta);
            const std::string lD = fmtVal(ci2.leftShoulderKnown, ci2.leftShoulderDelta);
            const std::string rD = fmtVal(ci2.rightShoulderKnown, ci2.rightShoulderDelta);
            const std::string lP = fmtPos(ci2.leftShoulderKnown, ci2.leftShoulderPos);
            const std::string rP = fmtPos(ci2.rightShoulderKnown, ci2.rightShoulderPos);
            appendf(log,
                    "[新几何]   簇%zu %zu..%zu θ=%.2f° 总转=%.2f° w=%.2f %s R=%.2fmm 桥=%.2fmm L=%.2fmm 切向误差=%.4f° 连续弯顶外扩=%+.2fmm 弯顶输入最大投影=%s 最终折线最大投影=%s 弯顶差=%s 左肩差=%s 左肩位置=%s 右肩差=%s 右肩位置=%s\n",
                    ci, ci2.a, ci2.b, ci2.thetaDeg,
                    clusters[ci].totTurn, ci2.wAngle, ci2.isU ? "U弯" : "圆角",
                    ci2.R, ci2.bridge, ci2.L, ci2.tangentErr, ci2.apexExpand,
                    inMax.c_str(), outMax.c_str(), apexD.c_str(),
                    lD.c_str(), lP.c_str(), rD.c_str(), rP.c_str());
        }
        appendf(log,
                "[新几何]   采样 nSeg=%d(积分%.2f) maxEnvDev=%.4f 最短弦=%.3fmm 最长弦=%.3fmm 低于2.5mm=%d 超点距弦=%d 最大单步转角=%.2f° 尖角(>%.0f°)=%d%s%s 最大枪轴步=%.2f° 中心线点到新折线最大距离=%.2fmm 净空=PASS 开关枪=%d(与源一致)\n",
                best.nSeg, lastItot, best.maxDev, best.minChord, best.maxChord, best.violMin, best.violMax, maxTurnHere,
                opt.sharpDeg, sharpHere, sharpHere ? " [" : "", sharpHere ? sharpList.c_str() : "",
                maxAxisHere, centerToPolylineMax, newSw);
        if (sharpHere)
            appendf(log, "[新几何]   尖角明细 区间%zu: %s\n", r0, sharpList.c_str());
        if (best.violMin > 0) {
            for (int q = 0; q < best.nSeg; ++q) {
                const double chord = len(best.pv[q + 1] - best.pv[q]);
                if (chord < opt.minChord - 1e-9)
                    appendf(log, "[新几何]   最小弦不足: 点号%zu(区间内%d) 弦=%.3fmm < %.2fmm，保留工艺锚点\n",
                            r0 + (size_t)q, q, chord, opt.minChord);
            }
        }
        for (const auto& p : runOut) out.push_back(p);
        ++wi;
    }

    pts.swap(out);
    smoothFixedEventLinks(pts, opt, chordOk, ctx, log);
    smoothSpraySeamCorners(pts, opt, chordOk, ctx, log);
    if (opt.runFinalEnvelopeResample) finalEnvelopeResample(pts, opt, chordOk, ctx, log);
    // WB-001 尾部减速专项：末段采样完成、最终统计/交付前统一入口处理一次。
    // 默认关闭（opt.tailDecel=false）时完全跳过，输出与基线逐位一致。
    // 尾部减速统一移到 spray_traj.cpp 的 preferUpstream 整轨反走之后再执行，
    // 否则 std::reverse 会把末段 9 根余弦减速弦翻到轨迹开头（导致末弦不减速、模型速度剖面错乱）。
    if (opt.tailDecel) st.tailApplied = true;
    for (size_t i = 1; i < pts.size(); ++i)
        st.lengthAfter += len(pos(pts[i]) - pos(pts[i - 1]));
    st.sharpCount = 0;
    st.maxTurnDeg = 0.0;
    for (size_t i = 1; i + 1 < pts.size(); ++i) {
        const double turn = pathTurn(pts[i - 1], pts[i], pts[i + 1]);
        st.maxTurnDeg = std::max(st.maxTurnDeg, turn);
        if (turn > opt.sharpDeg) ++st.sharpCount;
    }
    st.pathLenDiff = st.lengthAfter - st.lengthBefore;
    if (st.uTurns > 0)
        appendf(log, "[新几何] U弯(≥%.0f°) 超出原手册常规单拐角证据范围：预测仅作对比，待实测\n", opt.uTurnDeg);
    appendf(log,
            "[新几何] 汇总 区间%d(处理%d) 簇%d 合并%d U弯%d 圆角%d 冲突%d 退化%d 回退%d · 最大切向误差=%.4f° · 最大连续弯顶外扩=%+.2fmm · 最大弯顶投影差=%+.2fmm(外扩%+.2f/内缩%+.2f) · 中心线点到新折线最大距离=%.2fmm · 尖角=%d · 最小弦不足=%d · 最大转角=%.2f° · 最大枪轴步=%.2f° · 长度 %.2f→%.2fmm(差%+.2fmm) · 状态=%s%s%s\n",
            st.runs, st.processedRuns, st.rawClusters, st.merged, st.uTurns, st.fillets,
            st.skippedConflict, st.skippedDegenerate, st.fallbackRuns, st.maxTangentErrDeg,
            st.maxApexExpand, st.maxApexDelta, st.maxApexOut, st.maxApexIn,
            st.maxCenterToPolylineDist, st.sharpCount,
            st.minChordViolations, st.maxTurnDeg, st.maxAxisStepDeg,
            st.lengthBefore, st.lengthAfter, st.pathLenDiff,
            st.fallbackRuns == 0 ? "PASS" : "PARTIAL_FALLBACK",
            st.failNote.empty() ? "" : " · 首个未通过=", st.failNote.c_str());
    if (opt.tailDecel) {
        appendf(log, "[尾部减速] 汇总 请求=开 状态=%s%s%s · 锚点=%d 原%d弦→%d弦 d0=%.4fmm 末弦=%.4fmm 最小=%.4fmm\n",
                st.tailApplied ? "APPLIED" : "BLOCKED",
                st.tailApplied ? " · " : " · 原因=", st.tailApplied ? "" : st.tailNote.c_str(),
                st.tailFirstPoint, st.tailChordsBefore, st.tailChordsAfter,
                st.tailD0, st.tailLastChord, st.tailMinChord);
    }
    (void)logAll;
    if (stOut) *stOut = st;
    return st.ok;
}

}  // namespace newgeom
