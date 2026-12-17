// spray_export.h —— 查看器导出链（姿态 + 关节）下沉到算法层
//
// 2026-12-17 用户口径：「查看器的导出链路也放算法里面，我要算法直接输出关节姿态」。
//
// 此前 SprayTrajViewer.WriteDensoPlanJson 与 SprayVisionSimple.PoseMath.ExportPoseChain
// 各自在 C# 侧实现同一段导出链（工具 +X 沿路径传播 → Rz·Ry·Rx 分解 → 关节 ±360 展开）。
// 现在把它搬进 SprayTraj.dll，成为**唯一实现**；上位机只做透传，不再自行算姿态。
//
// 导出链三步（与 WriteDensoPlanJson 逐行一致，阈值 1e-3 / 1e-12 不改）：
//   1. 工具 +Z = 枪轴 i,j,k（归一化）；
//      首点 +X = 待涂区示教工具 +X（seedX）投影到切平面（无 seedX 时取 canonical：cross(ref, Z)，ref 在 |Zz|<0.9 时取 +Z，否则取 +X）；
//      后续点 +X = 上一点 +X 投影到新切平面，退化（|投影|<1e-3）回确定性参考；
//      +Y = Z × X，再把 X = Y × Z 正交化。
//   2. 可选枪体滚转 rollDeg（绕 Z 旋转 X/Y；上一点的 X 记录的是**滚转前**的值）。
//   3. R = [X Y Z] 按 Rz·Ry·Rx 分解，Norm180 输出度。
//   4. 关节：ikOk 且 marginDeg>=0 且 6 个值有限 → 相对上一点做 ±360 展开；否则本点 jointValid=0。
//
// 滚转传播跨越**整条输入路径**（含调用方之后跳过的点），调用方按 indices 取子集时
// 每个入选点的姿态与整条导出一致——与查看器行为相同。
#pragma once

#include "spray_traj.h"
#include "robot_safety.h"

#ifdef __cplusplus
extern "C" {
#endif

// 单点执行结果：算法直接给出的关节姿态。
// 布局 doubles 在前、ints 在后（与 RobotSafetyPoint 同一约定，避免 P/Invoke padding 分歧）。
typedef struct SprayExecPoint {
    double x, y, z;        // TCP（与输入同坐标系，未做任何变换）
    double rx, ry, rz;     // 工具姿态 Rz·Ry·Rx 欧拉角（度，Norm180）
    double theta[6];       // J1~J6（度，已 ±360 展开）；jointValid=0 时全 0
    double speed;          // mm/s（透传）
    double marginDeg;      // 关节限位最小余量（透传；无安全层时 0）
    int    spray;          // 1=喷涂
    int    kind;           // 换面标记（透传）
    int    ikOk;           // 安全层 IK 成功（无安全层时 0）
    int    jointValid;     // 1 = theta 有效且已展开
} SprayExecPoint;

// sizeof(SprayExecPoint)：C# 侧 Marshal.SizeOf 必须与之一致，否则禁止调用。
SPRAYTRAJ_API int spray_exec_point_size(void);

// 纯导出链：对一条轨迹（spray_traj 输出，无关节）算姿态欧拉角。
//   pts    : 轨迹点（x,y,z,i,j,k,speed,spray,kind）
//   rollDeg: 枪体滚转（度），查看器 Simple 均传 0
//   out    : 调用方分配 n 个 SprayExecPoint
// 返回 0 = 成功；-1 = 参数空。
SPRAYTRAJ_API int spray_traj_export_chain(
    const SprayTrajPoint* pts, int n, double rollDeg, SprayExecPoint* out);

// 同上，但首点工具 +X 由 seedX 锚定（**待涂区示教姿态的工具 +X**，世界/基座系，任意长度自动归一化）：
//   首点 X = seedX 投影到 perp(首点枪轴) 平面；|投影|<1e-3 退回确定性参考；之后各点照旧沿路径投影传播。
//   seedX = NULL（或零长/非有限）→ 与不带 seedX 的调用逐位一致。
// 注意：这里只锚定**滚转**；工具 +Z 始终严格等于该点枪轴（喷涂方向不受待涂区影响）。
SPRAYTRAJ_API int spray_traj_export_chain_ex(
    const SprayTrajPoint* pts, int n, double rollDeg, const double* seedX, SprayExecPoint* out);

// 安全层 + 导出链一次调用：算法直接输出关节姿态。
//   与 robot_safety_check_up_model / _rounded 完全相同的入参；cornerWindowMm>0 走 rounded 入口。
//   outExec : 接收 new[] 分配的 n 个 SprayExecPoint（n = 返回值 count），失败时为 NULL；
//             用 spray_exec_free 释放。返回的 RobotSafetyResult 仍用 robot_safety_free 释放。
//   首点 IK 分支锚定沿用 robot_safety_set_first_seed（全局静态，调用前后由调用方设置/清除）。
SPRAYTRAJ_API RobotSafetyResult spray_traj_check_exec(
    const SprayTrajPoint* pts, int n,
    const double* cloudXyz, int cloudCount,
    const double* basePose16,
    const RobotSafetyParams* params,
    const double upCloud[3],
    int modelId, double rollDeg, double cornerWindowMm, double outputSpacingMm,
    SprayExecPoint** outExec);

// 同上，额外接收待涂区工具 +X（seedX，基座系，NULL = 旧口径）；语义见 spray_traj_export_chain_ex。
SPRAYTRAJ_API RobotSafetyResult spray_traj_check_exec_ex(
    const SprayTrajPoint* pts, int n,
    const double* cloudXyz, int cloudCount,
    const double* basePose16,
    const RobotSafetyParams* params,
    const double upCloud[3],
    int modelId, double rollDeg, double cornerWindowMm, double outputSpacingMm,
    const double* seedX,
    SprayExecPoint** outExec);

SPRAYTRAJ_API void spray_exec_free(SprayExecPoint* p);

#ifdef __cplusplus
}
#endif
