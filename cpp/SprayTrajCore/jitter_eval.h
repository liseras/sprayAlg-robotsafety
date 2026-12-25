// jitter_eval.h —— 轨迹抖动规律（点距包络 + 抖动评估）的版本化 C ABI 扩展
//
// 背景：docs/轨迹抖动总规律与传送带测试手册-20261221.md（§2）给出固定周期槽回放的
// 关节加速度范数经验公式：
//   v    = 1000·d / T                       （d 直段点距 mm，T 指令周期 ms）
//   x1   = ((1−e)·v)^2 / R                  （拐角向心项，R 取实际钳制后的有效半径）
//   x2   = v^2·(2e−e^2) / f_eff             （过渡带纵向项；e=0 / 无加密时 x2=0）
//   a_p99 = 17 + 0.150·x1 + 0.1025·x2
//   a_rms =  6 + 0.040·x1 + 0.0425·x2
// 合格线 a_p99 ≤ 90，工程目标 a_p99 ≤ 80（余量不足：80 < p99 ≤ 90）。
//
// 本模块只做“评估/反解”，不改写既有 SprayTrajResult 结构体布局：
//   · 旧入口（spray_traj_generate / plan_once / abi_sizes …）逐位不变；
//   · 新入口一律带版本后缀 _v1 / 版本号字段，供主程序按需读取；
//   · 新增规划入口 spray_traj_plan_once_jitter_v1 在正常规划之后，对**最终点序列**
//     做评估并回填报告，不改变任何轨迹点。
//
// 新旧 ABI 协议：
//   旧 ABI = spray_traj.h 中的 SprayTrajParams / SprayTrajPoint / SprayTrajResult，
//            字段顺序与 sizeof 不变（spray_traj_abi_sizes 可核对）。
//   新 ABI = 本文件中的 SprayJitterEvalParams / SprayJitterCorner / SprayJitterReport，
//            调用方必须先用 spray_jitter_abi_sizes 与 spray_jitter_abi_version 对账，
//            版本号不一致时拒绝调用。SprayJitterReport.corners 由 DLL 分配，
//            用 spray_jitter_free_report 释放。
#pragma once

#include "spray_traj.h"

#ifdef __cplusplus
extern "C" {
#endif

#define SPRAY_JITTER_ABI_VERSION 1

// 评估状态（按拐角 / 全局）
enum {
    SPRAY_JITTER_STATUS_OK          = 0,  // p99 <= 目标
    SPRAY_JITTER_STATUS_MARGIN_LOW  = 1,  // 目标 < p99 <= 验收线（余量不足）
    SPRAY_JITTER_STATUS_FAIL        = 2,  // p99 > 验收线
    SPRAY_JITTER_STATUS_UNVERIFIED  = 3,  // 无法定量 / 超出实测口径
    SPRAY_JITTER_STATUS_STRAIGHT    = 4,  // 直线 / 无拐角（x1=x2=0）
    SPRAY_JITTER_STATUS_NO_FEASIBLE = 5   // 约束冲突：模型域内无可行周期
};

// 失败/未验证原因位掩码
enum {
    SPRAY_JITTER_REASON_NONE               = 0,
    SPRAY_JITTER_REASON_STRAIGHT           = 1 << 0,  // 直线，无拐角
    SPRAY_JITTER_REASON_SHARP_CORNER       = 1 << 1,  // 仍有尖角（未圆角/单顶点大转角）
    SPRAY_JITTER_REASON_WINDOW_TRUNCATED   = 1 << 2,  // 包络窗口被工艺边界/端点截断
    SPRAY_JITTER_REASON_ATTITUDE_DOMINATED = 1 << 3,  // 姿态主导突变
    SPRAY_JITTER_REASON_OUT_OF_MODEL       = 1 << 4,  // 超出模型适用域（非平面/参数越界）
    SPRAY_JITTER_REASON_OVERLAP_UNVERIFIED = 1 << 5,  // 重叠合并但 e 不在实测口径
    SPRAY_JITTER_REASON_PERIOD_OVER_MAX    = 1 << 6,  // 推荐周期超过 130ms 上限
    SPRAY_JITTER_REASON_MIN_SPACING        = 1 << 7,  // 拐角点距 < 2.5mm
    SPRAY_JITTER_REASON_SPACING_MISMATCH   = 1 << 8,  // 实际点距与包络预期不符（重采样/余段/后续修正）
    SPRAY_JITTER_REASON_E_ZERO             = 1 << 9,  // e=0：无加密，纵向项为零
    SPRAY_JITTER_REASON_NO_FEASIBLE        = 1 << 10, // 工艺给定范围内无可行解
    SPRAY_JITTER_REASON_U_TURN_UNVERIFIED  = 1 << 11, // 累计转角≥150°的合并U弯：超出实测证据范围，待实测
    // WB-003 fix1：跨工艺边界（开关枪/变速/空移）的真实运动转角。
    // 该类转角此前被 sameProcess 判断整簇丢弃，导致带拐角的轨迹错误得到 STRAIGHT/17。
    // 现在单列为"模型不适用/待验证"，绝不取得直线基线参与最优排名。
    SPRAY_JITTER_REASON_PROCESS_BOUNDARY   = 1 << 12
};

// 评估输入。全部显式给出，避免评估函数隐式依赖全局状态。
typedef struct SprayJitterEvalParams {
    double cmdPeriodMs;          // 指令周期 T（ms）
    double pointSpacingMm;       // 直段点距 d（mm）
    double gain;                 // 加密深度 e（0..0.85）
    double falloffMm;            // 过渡长度 f（mm）
    double roundFactor;          // 圆角半径系数（名义 R = roundFactor·d；仅用于对照）
    double p99Target;            // 工程目标，默认 80
    double p99Accept;            // 抖动验收线，默认 90
    double maxPeriodMs;          // 模型适用周期上限，默认 130
    double minCornerSpacingMm;   // 最终基系拐角点距下限，默认 2.5
    double periodStepMs;         // 控制器可用周期步长，默认 1.0ms
    double axisStepDeg;          // 姿态主导判据：相邻点枪轴转角阈值，默认 3.0°
    double attitudeTotalDeg;     // 姿态主导判据：拐角窗口累计枪轴转角阈值，默认 60°
    double sharpTurnDeg;         // 尖角判据：单顶点转角阈值，默认 30°
    double envelopeTolFrac;      // 实际点距相对包络预期的容差（|seg-expected|/d 比例），默认 0.15
    int    version;              // = SPRAY_JITTER_ABI_VERSION
    int    flags;                // 保留，填 0
} SprayJitterEvalParams;

// 单个拐角的评估结果（double 在前、int 在后，便于 P/Invoke 对齐）
typedef struct SprayJitterCorner {
    double centerArcMm;          // 拐角中心弧长位置 s
    double totalTurnDeg;         // 转角簇合计转角（度）
    double angleWeight;          // 角度权重 wAngle（20°→0，90°→1）
    double radiusNominalMm;      // 名义圆角半径 roundFactor·d
    double radiusEffectiveMm;    // 实际钳制后有效半径（由最终几何测得）
    double gainEffective;        // 角度加权后有效加密深度 e_eff = gain·wAngle
    double falloffInputMm;       // 输入 f
    double falloffEffectiveMm;   // p99 用有效过渡长度 f_eff
    double falloffRmsMm;         // RMS 诊断用有效过渡长度
    double straightSpacingMm;    // 直段点距 d
    double minSpacingMm;         // 拐角窗口内实际最小点距
    double actualGain;           // 1 − minSpacing/d
    double vMmPerS;              // v = 1000·d/T
    double x1;                   // 向心项
    double x2;                   // 纵向项（e=0 时为 0）
    double p99;                  // 预测 a_p99
    double rms;                  // 预测 a_rms
    double requiredPeriodMs;     // 反解到工程目标所需周期（未取整）
    double recommendedPeriodMs;  // 向上取整到控制器周期步长后的推荐值
    double recommendedP99;       // 推荐周期下复算 p99
    double recommendedRms;       // 推荐周期下复算 rms
    double speedCostRatio;       // 推荐周期 / 当前周期（>1 表示变慢）
    double axisTurnDeg;          // 拐角窗口内枪轴累计转角
    double maxAxisStepDeg;       // 拐角窗口内相邻点枪轴最大转角
    int    index;                // 拐角序号（0 起）
    int    firstPoint;           // 转角簇首点下标
    int    lastPoint;            // 转角簇末点下标
    int    centerPoint;          // 最靠近拐角中心的点下标
    int    worstPoint;           // 窗口内点距最小的点下标
    int    overlap;              // 1 = 与其它拐角窗口重叠（1−Π 合并）
    int    status;               // SPRAY_JITTER_STATUS_*
    int    reasons;              // SPRAY_JITTER_REASON_* 位掩码
} SprayJitterCorner;

// 整条轨迹的评估报告
typedef struct SprayJitterReport {
    SprayJitterCorner* corners;  // DLL 分配，spray_jitter_free_report 释放
    double cmdPeriodMs;
    double recommendedPeriodMs;  // 全局推荐周期（各拐角最大值，且不低于当前周期）
    double worstP99;             // 最差拐角 p99（直线为 17）
    double worstRms;             // 最差拐角 rms（直线为 6）
    double worstX1;
    double worstX2;
    double worstCenterArcMm;
    double straightSpacingMm;    // 输入 d
    double measuredStraightSpacingMm; // 最终点序列实测直段点距（中位）
    double minSpacingMm;         // 全轨迹最小点距（同工艺相邻点）
    double totalLengthMm;        // 全轨迹弧长
    double totalTimeMs;          // 播放时长 N·T
    double spanTimeMs;           // 首末跨度 (N−1)·T
    double recommendedTotalTimeMs; // N·T_rec
    double speedCostRatio;       // T_rec / T
    double maxEnvelopeDeviation; // 实际点距相对包络预期的最大偏差（|seg-expected|/d，以名义点距归一化）
    double conflictArcMm;        // 无可行解时的冲突位置（弧长）
    int    version;              // = SPRAY_JITTER_ABI_VERSION
    int    cornerCount;
    int    worstCorner;          // 最差拐角序号，-1 = 无拐角
    int    worstCenterPoint;     // 最差拐角中心点下标，-1 = 无
    int    modelStatus;          // 全局状态（SPRAY_JITTER_STATUS_*）
    int    feasibility;          // 0 = 可行；1 = 约束冲突/无可行周期
    int    conflictCorner;       // 冲突拐角序号，-1 = 无
    int    pointCount;
    int    unverifiedCount;      // 未验证拐角数
    int    overlapCount;         // 重叠合并拐角数
    int    flags;                // 报告级标志位（同 REASON 位）
} SprayJitterReport;

// ---- 尾部减速专项（WB-001）：显式尾段范围与目标点距 ----
// 不修改既有 SprayJitterEvalParams / SprayJitterReport 布局，新增独立输入/输出结构。
// firstPoint = 尾段锚点下标（最后 6 弦起点）；chordCount = 替换后的尾段弦数（本专项为 9）；
// d0Mm = 尾段平均步长 L/6；minChordMm = 尾部最小弦下限（保守 2.5mm）。
typedef struct SprayJitterTailEval {
    int    firstPoint;      // <0 表示未启用尾部口径
    int    chordCount;      // 9
    double d0Mm;            // L/6
    double minChordMm;      // 2.5
    int    version;         // = SPRAY_JITTER_ABI_VERSION
    int    flags;           // 保留，填 0
} SprayJitterTailEval;

typedef struct SprayJitterTailInfo {
    int    enabled;
    int    firstPoint;
    int    lastPoint;
    int    chordCount;
    int    version;
    int    flags;                  // SPRAY_JITTER_REASON_*（仅尾段相关）
    int    minSpacingViolation;
    int    spacingMismatch;
    int    duplicateEndpoint;
    int    processBoundary;
    double d0Mm;
    double minChordMm;
    double lastChordMm;
    double maxDeviation;           // |seg - target_j| / d0 最大值
    double maxDeviationArcMm;
} SprayJitterTailInfo;

// 尾部评估：尾段内按显式目标点距 d_j=d0*(2/3+cos(pi*j/(N-1))/3) 检查偏差，
// 非尾段仍用原口径（同一非尾段样本估算直段点距）；异常短弦/重复终点不得忽略。
SPRAYTRAJ_API int spray_jitter_eval_tail_v1(
    const SprayTrajPoint* pts, int n,
    const SprayJitterEvalParams* ep,
    const SprayJitterTailEval* tail,
    SprayJitterReport* out,
    SprayJitterTailInfo* tailOut);

// 工艺给定范围内的重选求解（d/e/f/R 网格搜索；无可行解返回约束冲突）
typedef struct SprayJitterSolveRanges {
    double dMin, dMax, dStep;
    double eMin, eMax, eStep;
    double fMin, fMax, fStep;
    double radiusMin, radiusMax, radiusStep;   // 有效半径 R 的搜索范围
    double periodMin, periodMax, periodStep;   // 允许周期范围（periodMax 不得超过模型上限）
    double targetP99;
    double minCornerSpacingMm;
    double cornerTurnDeg;        // 最差拐角合计转角（用于 wAngle）
    double connectionHalfMm;     // 单拐角可用连接段/2（<=0 表示不限）
    double overlap;              // 1 = 重叠合并包络
    double rmsFalloffFactor;     // 重叠时 RMS 口径：0.85（e>=0.8）/ 0.70（e≈0.55）
    double cornerArcMm;          // 冲突位置回填（拐角弧长）
    int    version;
    int    flags;
} SprayJitterSolveRanges;

typedef struct SprayJitterSolveResult {
    double d, e, f, roundFactor;
    double radiusEffectiveMm;
    double periodMs;
    double p99, rms;
    double minCornerSpacingMm;
    double cornerArcMm;
    // 1 = 按公式找到候选参数（仅候选，不等同最终可行：必须用候选参数重新生成实际轨迹，
    // 再用 spray_jitter_verify_candidate_v1 做最终点级检查后才可报告可行）。
    int    feasible;
    int    conflictReason;       // SPRAY_JITTER_REASON_* 位掩码
    int    conflictSide;         // 0 无 / 1 d / 2 e / 3 f / 4 R / 5 period
    int    version;
} SprayJitterSolveResult;

// ---- 版本 / ABI ----
SPRAYTRAJ_API int  spray_jitter_abi_version(void);
SPRAYTRAJ_API void spray_jitter_abi_sizes(int* evalParamsSize, int* cornerSize, int* reportSize);

// ---- 参数与模型 ----
SPRAYTRAJ_API void spray_jitter_default_eval_params(SprayJitterEvalParams* p);
// 由 SprayTrajParams + 指令周期填充评估参数（d/e/f/roundFactor 从工艺参数取，余量取默认）。
SPRAYTRAJ_API void spray_jitter_eval_params_from_spray_params(
    const SprayTrajParams* sp, double cmdPeriodMs, SprayJitterEvalParams* p);

// 纯公式预测：返回 0 成功；-1 参数无效。R_eff<=0 表示直线（x1=0）。
SPRAYTRAJ_API int spray_jitter_predict(
    double radiusEffectiveMm, double gainEffective, double falloffEffectiveMm,
    double straightSpacingMm, double cmdPeriodMs,
    double* outP99, double* outRms, double* outX1, double* outX2);

// 以工程目标反解最小周期（ms）；A<=0 时返回 0（无约束）。
SPRAYTRAJ_API double spray_jitter_required_period(
    double radiusEffectiveMm, double gainEffective, double falloffEffectiveMm,
    double straightSpacingMm, double targetP99);

// 向上取整到控制器周期步长；非法输入返回 0。
SPRAYTRAJ_API double spray_jitter_round_period(double requiredMs, double periodStepMs);

// ---- 评估 ----
// 对最终点序列评估。返回 0 成功；-1 参数无效。out->corners 需 spray_jitter_free_report。
SPRAYTRAJ_API int spray_jitter_eval_v1(
    const SprayTrajPoint* pts, int n,
    const SprayJitterEvalParams* ep,
    SprayJitterReport* out);

SPRAYTRAJ_API void spray_jitter_free_report(SprayJitterReport* r);

// 工艺范围内重选 d/e/f/R（网格搜索）；返回的只是公式候选参数。
// 无候选时 feasible=0 并给出冲突原因/位置；有候选时 feasible=1 仍需重生成轨迹并复核。
SPRAYTRAJ_API int spray_jitter_solve_v1(
    const SprayJitterSolveRanges* ranges,
    SprayJitterSolveResult* out);

// 对候选参数重新生成的最终点序列做点级复核：
// 返回 1 = 通过（可报告可行）；0 = 不通过（点距/模型适用性/周期/未验证等失败）；
// -1 = 参数无效。out 非空时回填按候选参数评估的完整报告（需 spray_jitter_free_report）。
SPRAYTRAJ_API int spray_jitter_verify_candidate_v1(
    const SprayJitterSolveResult* candidate,
    const SprayTrajPoint* pts, int n,
    SprayJitterReport* out);

SPRAYTRAJ_API const char* spray_jitter_status_text(int status);
SPRAYTRAJ_API const char* spray_jitter_reason_text(int reasonBit);

// ---- 规划 + 评估一步入口（版本化扩展；不改既有 SprayTrajResult 布局）----
// 先走 spray_traj_plan_once_with_area，再对 out->points 评估回填 report。
// 返回同 spray_traj_plan_once_with_area：0 成功；1 算法失败；-1 参数空。
SPRAYTRAJ_API int spray_traj_plan_once_jitter_v1(
    const double* xyz, int n, const SprayTrajParams* params,
    const double* basePose16, int aimRefMode, double tiltK,
    const double* conveyorDirBase, double minFaceArea,
    const SprayJitterEvalParams* evalParams,
    SprayTrajResult* out, SprayJitterReport* report);

#ifdef __cplusplus
}
#endif
