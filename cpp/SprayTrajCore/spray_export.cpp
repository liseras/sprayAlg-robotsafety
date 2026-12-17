// spray_export.cpp —— 查看器导出链的算法层实现（说明见 spray_export.h）
#include "spray_export.h"

#include <cmath>
#include <cstring>
#include <new>

namespace {

constexpr double kPi = 3.14159265358979323846;

// .NET Math.Round(double) 默认银行家舍入（MidpointRounding.ToEven）。
// 查看器的 ±360 展开用的就是它；C 的 round() 是四舍五入，±180° 整差时会差一档，必须对齐。
double roundHalfEven(double v)
{
    double r = std::nearbyint(v);   // 默认 FE_TONEAREST = 半数取偶
    return r;
}

double norm180(double deg)
{
    double d = std::fmod(deg + 180.0, 360.0);
    if (d < 0) d += 360.0;
    return d - 180.0;
}

// 确定性参考 +X：|Zz|<0.9 取 +Z，否则取 +X；与枪轴叉乘后归一化
void canonicalX(double ax, double ay, double az, double& xx, double& xy, double& xz)
{
    double tx = 0, ty = 0, tz = 0;
    if (std::fabs(az) < 0.9) { tz = 1; } else { tx = 1; }
    xx = ty * az - tz * ay; xy = tz * ax - tx * az; xz = tx * ay - ty * ax;
    double l = std::sqrt(xx * xx + xy * xy + xz * xz);
    if (l < 1e-12) { xx = 1; xy = 0; xz = 0; }
    else { xx /= l; xy /= l; xz /= l; }
}

struct ChainState
{
    double px = 0, py = 0, pz = 0;   // 上一点 +X（滚转前）
    bool   hasPrevX = false;
    double prevJoints[6] = {0};
    bool   hasPrevJoints = false;
};

// 单点导出链：填 out 的 rx/ry/rz 与 theta/jointValid（x,y,z 等由调用方透传）
void exportOne(ChainState& st, double ax, double ay, double az, double rollRad,
               const double* theta, int ikOk, double marginDeg, SprayExecPoint& out)
{
    // 枪轴归一化（防脏数据）
    double al = std::sqrt(ax * ax + ay * ay + az * az);
    if (al < 1e-12) { ax = 0; ay = 0; az = -1; al = 1; }
    ax /= al; ay /= al; az /= al;

    // 工具 +X：上一点 X 投影到新切平面；首点用确定性参考起头
    double xx, xy, xz;
    if (!st.hasPrevX)
    {
        canonicalX(ax, ay, az, xx, xy, xz);
    }
    else
    {
        double d = st.px * ax + st.py * ay + st.pz * az;
        xx = st.px - d * ax; xy = st.py - d * ay; xz = st.pz - d * az;
        double l = std::sqrt(xx * xx + xy * xy + xz * xz);
        // 退化阈值 1e-3：上一点 X 与新枪轴几乎平行时投影方向只由浮点噪声决定，走确定性参考
        if (l < 1e-3) canonicalX(ax, ay, az, xx, xy, xz);
        double l2 = std::sqrt(xx * xx + xy * xy + xz * xz);
        if (l2 < 1e-12) { xx = 1; xy = 0; xz = 0; }
        else { xx /= l2; xy /= l2; xz /= l2; }
    }
    // Y = Z × X，再正交化 X = Y × Z
    double yx = ay * xz - az * xy, yy = az * xx - ax * xz, yz = ax * xy - ay * xx;
    {
        double l = std::sqrt(yx * yx + yy * yy + yz * yz);
        if (l < 1e-12) { yx = 0; yy = 1; yz = 0; }
        else { yx /= l; yy /= l; yz /= l; }
    }
    {
        double nx = yy * az - yz * ay, ny = yz * ax - yx * az, nz = yx * ay - yy * ax;
        double l = std::sqrt(nx * nx + ny * ny + nz * nz);
        if (l > 1e-12) { xx = nx / l; xy = ny / l; xz = nz / l; }
    }
    st.px = xx; st.py = xy; st.pz = xz; st.hasPrevX = true;

    // 可选枪体滚转（绕 Z 旋转 X/Y）
    if (rollRad != 0)
    {
        double c = std::cos(rollRad), s = std::sin(rollRad);
        double nx = xx * c + yx * s, ny = yx * c - xx * s; xx = nx; yx = ny;
        nx = xy * c + yy * s; ny = yy * c - xy * s; xy = nx; yy = ny;
        nx = xz * c + yz * s; ny = yz * c - xz * s; xz = nx; yz = ny;
    }

    // R = [X Y Z]（列），按 Rz·Ry·Rx 分解。r20 = R[2,0] = 工具 X 轴的 z 分量
    double r20 = xz; if (r20 > 1) r20 = 1; if (r20 < -1) r20 = -1;
    double ry = -std::asin(r20);
    double cy = std::cos(ry);
    double rx, rz;
    if (std::fabs(cy) < 1e-9)
    {
        rx = std::atan2(-ay, yy);   // R[1,2]=Z.y, R[1,1]=Y.y
        rz = 0;
    }
    else
    {
        rz = std::atan2(xy, xx);    // R[1,0]=X.y, R[0,0]=X.x
        rx = std::atan2(yz, az);    // R[2,1]=Y.z, R[2,2]=Z.z
    }
    const double k = 180.0 / kPi;
    out.rx = norm180(rx * k);
    out.ry = norm180(ry * k);
    out.rz = norm180(rz * k);

    // 关节 ±360 展开：与查看器一致，ikOk 且 marginDeg>=0 且 6 个值有限才输出
    out.jointValid = 0;
    std::memset(out.theta, 0, sizeof(out.theta));
    out.ikOk = ikOk;
    out.marginDeg = marginDeg;
    bool ok = ikOk != 0 && marginDeg >= 0 && theta != nullptr;
    if (ok)
    {
        for (int j = 0; j < 6 && ok; j++)
            if (!std::isfinite(theta[j])) ok = false;
    }
    if (!ok) return;

    double u[6];
    for (int j = 0; j < 6; j++) u[j] = theta[j];
    if (st.hasPrevJoints)
    {
        for (int j = 0; j < 6; j++)
            u[j] += 360.0 * roundHalfEven((st.prevJoints[j] - u[j]) / 360.0);
    }
    std::memcpy(st.prevJoints, u, sizeof(u));
    st.hasPrevJoints = true;
    std::memcpy(out.theta, u, sizeof(u));
    out.jointValid = 1;
}

void passthrough(const SprayTrajPoint& q, SprayExecPoint& e)
{
    e.x = q.x; e.y = q.y; e.z = q.z;
    e.speed = q.speed; e.spray = q.spray; e.kind = q.kind;
}

// 待涂区示教工具 +X（seedX，世界/基座系）：作为导出链**首点**的 +X 参考。
// 首点 X = seedX 投影到新切平面（perp 于枪轴）；|投影|<1e-3 时 exportOne 自动退回确定性参考。
// 之后各点照旧沿路径投影传播 —— 即相邻姿态最小旋转，滚转锚定在待涂区姿态上。
// seedX 为 NULL/零长 → 旧口径（canonical 参考），逐位不变。
ChainState initChain(const double* seedX)
{
    ChainState st;
    if (seedX)
    {
        double x = seedX[0], y = seedX[1], z = seedX[2];
        double l = std::sqrt(x * x + y * y + z * z);
        if (std::isfinite(l) && l > 1e-9)
        {
            st.px = x / l; st.py = y / l; st.pz = z / l;
            st.hasPrevX = true;
        }
    }
    return st;
}

} // namespace

extern "C" {

int spray_exec_point_size(void) { return (int)sizeof(SprayExecPoint); }

int spray_traj_export_chain_ex(const SprayTrajPoint* pts, int n, double rollDeg,
                               const double* seedX, SprayExecPoint* out)
{
    if (!pts || !out || n <= 0) return -1;
    ChainState st = initChain(seedX);
    const double rollRad = rollDeg * kPi / 180.0;
    for (int i = 0; i < n; i++)
    {
        SprayExecPoint& e = out[i];
        std::memset(&e, 0, sizeof(e));
        passthrough(pts[i], e);
        exportOne(st, pts[i].i, pts[i].j, pts[i].k, rollRad, nullptr, 0, 0.0, e);
    }
    return 0;
}

int spray_traj_export_chain(const SprayTrajPoint* pts, int n, double rollDeg, SprayExecPoint* out)
{
    return spray_traj_export_chain_ex(pts, n, rollDeg, nullptr, out);
}

RobotSafetyResult spray_traj_check_exec_ex(
    const SprayTrajPoint* pts, int n,
    const double* cloudXyz, int cloudCount,
    const double* basePose16,
    const RobotSafetyParams* params,
    const double upCloud[3],
    int modelId, double rollDeg, double cornerWindowMm, double outputSpacingMm,
    const double* seedX,
    SprayExecPoint** outExec)
{
    if (outExec) *outExec = nullptr;
    RobotSafetyResult r;
    std::memset(&r, 0, sizeof(r));
    if (!pts || n <= 0 || !params || !outExec)
    {
        static const char* kErr = "spray_traj_check_exec: null argument";
        r.error = kErr;
        return r;
    }
    // 安全层入口与 SpraySafetyChecker 以前调用的完全相同
    r = cornerWindowMm > 0
        ? robot_safety_check_rounded(pts, n, cloudXyz, cloudCount, basePose16, params, upCloud,
                                     modelId, rollDeg, cornerWindowMm, outputSpacingMm)
        : robot_safety_check_up_model(pts, n, cloudXyz, cloudCount, basePose16, params, upCloud, modelId);
    if (r.error || !r.points || r.count <= 0) return r;

    SprayExecPoint* exec = new (std::nothrow) SprayExecPoint[r.count];
    if (!exec)
    {
        static const char* kErr = "spray_traj_check_exec: out of memory";
        robot_safety_free(&r);
        std::memset(&r, 0, sizeof(r));
        r.error = kErr;
        return r;
    }
    ChainState st = initChain(seedX);
    const double rollRad = rollDeg * kPi / 180.0;
    for (int i = 0; i < r.count; i++)
    {
        const RobotSafetyPoint& q = r.points[i];
        SprayExecPoint& e = exec[i];
        std::memset(&e, 0, sizeof(e));
        e.x = q.x; e.y = q.y; e.z = q.z;
        e.speed = q.speed; e.spray = q.spray; e.kind = q.kind;
        exportOne(st, q.i, q.j, q.k, rollRad, q.theta, q.ikOk, q.marginDeg, e);
    }
    *outExec = exec;
    return r;
}

RobotSafetyResult spray_traj_check_exec(
    const SprayTrajPoint* pts, int n,
    const double* cloudXyz, int cloudCount,
    const double* basePose16,
    const RobotSafetyParams* params,
    const double upCloud[3],
    int modelId, double rollDeg, double cornerWindowMm, double outputSpacingMm,
    SprayExecPoint** outExec)
{
    return spray_traj_check_exec_ex(pts, n, cloudXyz, cloudCount, basePose16, params, upCloud,
                                    modelId, rollDeg, cornerWindowMm, outputSpacingMm, nullptr, outExec);
}

void spray_exec_free(SprayExecPoint* p) { delete[] p; }

} // extern "C"
