using System;
using System.Runtime.InteropServices;

namespace SprayTrajViewer
{
    [StructLayout(LayoutKind.Sequential)]
    public struct SprayTrajParams
    {
        public double scanRowSpacing;   // 行距 mm
        public double pointSpacing;     // 点距 mm
        public double standoff;         // 离面距离 mm
        public double speed;            // 速度 mm/s
        public double turnRadiusFactor; // 折返半径系数
        public double flatnessTol;      // 平面内点阈值 mm
        public double curvatureTol;     // 曲面升级阈值 mm
        public int    sorK;             // SOR 近邻数
        public double sorZ;             // SOR Z 倍数
        public int    normalFlip;       // 法向翻转：0=自动，1=强制翻转
        public double fillHoleSize;     // 孔洞填补阈值 mm（间隙<此值覆盖重建，行连续跨越）
        public int    scanDirMode;      // 轨迹方向：0=自动，1=沿长边喷，2=沿短边喷
        public double gunClear;         // 枪体安全半径 mm（喷头外径/2 + 安全余量）
        public double edgeExtend;       // 行端点外扩 mm（<0=自动 1×行距，0=不外扩）
        public double edgeExtendAcross; // 跨行方向外扩 mm（<0=自动 0.25×行距，0=不外扩）
        public double shellThick;       // 薄板双面壁厚 mm（0=关闭；>0 时给单层壳补出另一面）
        // ---- 空移抬枪方向（点云系里的"重力反向"，不必归一化）----
        //
        // 注意与 SPRAYTRAJ_UP(-up) 的区别：那是"可喷侧方向"（相机看得见那一面，
        // 随工件怎么摆而变），这里只决定"空移往哪边抬"。侧装/斜装工件上两者近乎
        // 垂直，混用会让"抬枪"变成贴着工件横扫（背板_X+800 实测横划 400~900mm）。
        //
        // 三轴全 0（默认）= 退回旧口径（沿内部 +Z 抬，等价于"工件朝上、相机俯拍"）。
        // 调用方应填手眼矩阵 R 的第 3 行（重力向上在点云系的方向）。
        public double liftDirX, liftDirY, liftDirZ;
        // 最小可喷面宽度 mm：重建面片最小外接矩形短边 < 此值 → 判为线状/退化面，
        // 不输出重建面、不生成轨迹。<=0 关闭。默认 18。
        public double minFaceWidth;
        // 换面不关枪的长度上限 mm（枪位直线距离）。<=0 = 关闭（换面一律关枪，旧行为）。
        // 短于它、且两端姿态夹角 <60°、直线不擦件/不穿面 → 直接连过去不停枪，
        // 轨迹点的 kind=1（查看器画橙色）；更长的换面仍旧关枪（蓝）。
        public double crossFaceGunOnLen;
        // 换面不关枪的枪轴转角上限（度）。默认 60。
        // 距离门放行了却仍关枪时，九成是这里拦的 —— 折角件两块面夹角常见 70~90°。
        // <=0 = 不判夹角。
        public double crossFaceMaxTurnDeg;
        // 喷幅宽度 mm —— **独立工艺量，不由行距反推**。
        // 喷幅由出粉量/雾化气压/喷距决定；行距是为覆盖效果选出来的（L = W(1-搭接率)）。
        // <=0 = 未提供 → 退回旧的"由行距反推"口径（保持既有行为）。
        public double fanWidth;
        // 有效喷距上限 mm —— 喷距 = standoff + 点沿枪轴的弧高，超过就喷不到
        // （雾滴干涸、锥面扩散）。<=0 = 不判轴向（旧口径，只按横向喷幅判覆盖）。
        public double maxSprayDist;
        // 拐角自适应点距：直角转弯高速抖动时，在拐角附近加密点（不改 speed、不改几何）。
        // 只看几何转角，与开枪/关枪无关（关枪空移段同样加密），插点沿用原线段枪状态。
        // cornerStepGain：拐角最小间距 = 点距×(1-gain×角度权重)，90°满额、20°以下不计，0~0.85。
        // cornerFalloff：拐角影响半径 mm，间距按余弦窗平滑恢复；越小过渡越急。
        // 两者任一 <=0 = 不改点距（旧行为）。建议 0.7 / 8（点距 4mm 时）。
        public double cornerStepGain;
        public double cornerFalloff;
        // 圆角半径系数 / 圆角弧步长系数：与 C++ SprayTrajParams 末尾两个字段对齐。
        public double cornerRoundFactor;
        public double cornerArcStepFactor;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct SprayTrajPoint
    {
        public double x, y, z;
        public double i, j, k;
        public double speed;
        public int spray;
        // 换面标记：0=普通点（**换行也算 0** —— 行末掉头是正常连续喷涂，不标色）；
        // 1=**换面**短接（spray=1 但不算布行，查看器画橙色）。
        // 换面才有关枪/不关枪这个需要区分的语义，关枪的那种走 spray=0 画蓝色。
        // 占的是结构体末尾对齐填充，sizeof 仍是 64，与 C++ 侧一致。
        public int kind;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct SprayTrajPlane
    {
        public double nx, ny, nz;   // 喷距法向（轨迹按它抬升）
        public double cx, cy, cz;
        public int count;
        // 面级法向诊断：与 C++ SprayTrajPlane 逐字段对应，顺序不能改
        public double n0x, n0y, n0z;   // 射线自由空间判出的真实法向（可喷侧）
        public double angZ;            // 与 +Z 夹角 0~180
        public double tiltDeg;         // 仰角 90-angZ，-90~90
        public double freePlus;        // +n 侧自由距离 mm（-1 = 量程内无命中）
        public double freeMinus;       // -n 侧自由距离 mm
        public int side;               // +1 正向 / -1 反向 / 0 竖直
        public int isInner;            // 1 = 内壁
        public int sideSrc;            // 1=射线 2=兜底 3=强制
        public double ux, uy, uz;
        public double vx, vy, vz;
        public double minU, maxU;
        public double minV, maxV;
        // 单层壳 / 薄壁双层：1=单层(只有一层点) 2=双层(内外壁都在数据里) 0=未判定
        public int layerCnt;
        public double layerThick;      // 沿法向 2%~98% 分位跨度 mm
        // 规则化重建面片：轮廓矢量化 + 矩形吸附 + 三角化后的网格
        public int polyVertCount;                       // 顶点数
        public int polyTriCount;                        // 三角形数
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 1152)]   // 384 顶点 × 3
        public double[] polyVerts;
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 2304)]   // 768 三角形 × 3
        public int[] polyTris;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct SprayTrajResult
    {
        public IntPtr points;   // SprayTrajPoint*
        public int count;
        public float tilt_reduction;
        public double plane_rms;
        public double normal_x, normal_y, normal_z;
        public double plane_cx, plane_cy, plane_cz;
        public double seg_len_mean;
        public double seg_len_max;
        public int rows;
        public int input_points;
        public int removed_points;
        public int inlier_points;
        public int plane_count;
        public float actual_row_spacing;
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 16)]
        public SprayTrajPlane[] planes;
        public IntPtr error;    // const char*
    }

    // ---------------------------------------------------------------- 机器人安全层
    //
    // robot_safety.h 的 C ABI 镜像。职责边界：spray_traj 保证"喷得对不对"，
    // robot_safety 保证"机器人能不能安全执行"（可达 / 关节限位 / 枪体与连杆碰撞 / 自碰撞 / 喷角）。
    // 两者编在同一个 DLL 里，互不依赖：不调用 robot_safety_check 时行为与以前完全一致。

    [StructLayout(LayoutKind.Sequential)]
    public struct RobotSafetyParams
    {
        public double standoff;         // 喷距 mm（必须与生成轨迹时一致）
        public double safety;           // 间隙告警阈值 mm（P1，软约束）
        public double hardClearance;    // 绝对安全距离 mm（硬约束）：平滑姿态低于它才回退；0=只要不穿透
        public double search;           // 判定带 mm（超过只报下界）
        public double toolLen;          // 法兰 → 喷嘴 mm
        public double tiltNonUpDeg;     // α=90°（竖直侧壁）时的倾角；实际 = 它 × α/90°（α 为法向与 +Z 夹角）
        public double upThresholdDeg;   // 已不参与倾角决策（倾角按法向线性给），保留仅为 ABI 稳定
        public double tiltMaxDeg;       // 倾角上限
        public double tiltStepDeg;      // 倾角搜索步长
        public double tiltRateDeg;      // 每点倾角最大变化
        public double maxSprayAngleDeg; // 工艺喷角上限
        public double jointMarginMin;   // 关节限位余量下限
        public double condMax;          // 归一化雅可比条件数上限
        public double transitLiftMax;   // 过渡点最大抬升量
        public double voxelMm;          // 点云体素降采样边长（0 = 不降采样）
        public int    linkStride;       // 连杆碰撞抽样步长
        public int    includeBase;      // 1=查底座段
        public int    fixTransit;       // 1=允许过渡点抬升
        public int    azFallback;       // 1=允许换倾斜方位兜底
        // 0 = 不要求可达：只查几何（喷距/倾角/枪体碰撞），不解 IK、不查连杆与自碰撞；
        // 1 = 完整口径（默认）。**这个槽位原来是没用上的 maxCloudPoints**，改名复用，
        // 所以 sizeof 仍是 152、ABI 没动。语义见 robot_safety.h。
        public int    requireReach;
        public int    threads;          // 并行线程数（1=单线程，结果可复现）
        public int    azMode;           // 进刀侧策略：0=按机器人站位逐行择优（默认）；1=只用「向上」
        // **位掩码**（与 robot_safety.h 的 RS_POSE_* 一致；旧调用方传 0/1，行为不变）：
        //   bit0 = 单次逆解：姿态解析定（面内轻量择优 ≤500 次采样），每点 1~2 次 IK，不逐点搜救；
        //   bit1 = 倾角逐点连续：tilt = tiltNonUpDeg × δ/90（δ=法向与 +Z 夹角），不做面级常量。
        // 占的是结构体尾部原来的 4 字节对齐填充，sizeof 仍是 152、ABI 没动。
        public int    fastPose;
        // 平放面倾角方向（基座系）：0=不指定（旧口径）；+1=往基座 +X 倾；−1=往基座 −X 倾。
        // 安全层在基座系里算，基座 +Z 竖直向上；只有基座位姿已知时才生效。
        public double tiltSideX;
        // 倾角基准轴：决定 tilt = tiltNonUpDeg × α/90 里的 α（枪朝哪算"正对"）。
        // 0=自动(基座 ±X，历史口径) 1/2=基座 ±X 3/4=基座 ±Y 5=重力向上 6=基座→工件(推荐)。
        // 必须与 robot_safety.h 的 RobotSafetyParams 末尾同序，否则 ABI 错位。
        public int    tiltRefMode;
    }

    public enum RobotSafetyModel
    {
        Vs087 = 0,
        CgxiG20 = 1,
        CgxiG20Bent = 2,
        CgxiG9 = 3,
        CgxiG9Bent = 4,
    }

    public static class RobotSafetyPose
    {
        public const int Fast = 1 << 0;
        public const int PerPoint = 1 << 1;
        public const int GeometryFirst = 1 << 3;
        public const int ReachAssist = 1 << 4;
        public const int ShapeShift = 1 << 5;
        public const int UsePlannedAxis = 1 << 6;
    }

    // 违规位（与 RS_VIOL_* 一致）
    public static class RobotSafetyRule
    {
        public const uint IkFail = 1u << 0;
        public const uint Collision = 1u << 1;
        public const uint Clearance = 1u << 2;
        public const uint SelfCollision = 1u << 3;
        public const uint JointLimit = 1u << 4;
        public const uint SprayAngle = 1u << 5;
        public const uint NearSingular = 1u << 6;
        public const uint TiltJump = 1u << 7;   // 相邻枪轴 3D 夹角跳变（不只比倾角）
        public const uint LinkHit = 1u << 8;    // 连杆/关节/底座撞点云
        public const uint ToolHit = 1u << 9;    // 枪体/细管/喷嘴撞点云
        public const uint StepJump = 1u << 10;  // 相邻 TCP 步长跳变（跨行/跨换段也查）
        // Collision 是旧版汇总位，本层已由 LinkHit/ToolHit 细分，不再置位（保留位序不破坏兼容）
    }

    // 最近碰撞部位编码（与 RS_SEG_* 一致）
    public static class SegKind
    {
        public const int Grip = 0, Pipe = 1, Nozzle = 2, Link = 3, Joint = 4, BaseCol = 5, BaseNeck = 6;

        public static string Name(int kind, int j0, int j1) => kind switch
        {
            Grip => "工具握把",
            Pipe => "工具细管",
            Nozzle => "喷嘴",
            Link => $"连杆J{j0}-J{j1}",
            Joint => $"关节J{j0}",
            BaseCol => "底座立柱",
            BaseNeck => "底座颈",
            _ => "—",
        };
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct RobotSafetyPoint
    {
        public double x, y, z;       // 修正后 TCP
        public double i, j, k;       // 修正后枪轴朝向（指向工件）
        public double speed;
        public double tiltDeg;       // 实际喷角（相对**原始**面法向）
        public double clearanceMm;   // 最小表面距离（负 = 穿透）
        public double selfGapMm;     // 自碰撞最小间隙（负 = 干涉）
        public double marginDeg;     // 关节限位最小余量（负 = 超限）
        public double standoffErrMm; // 喷距守恒偏差
        public double liftedMm;      // 过渡点抬升量
        public double cond;          // 归一化雅可比条件数
        public double clearanceToolMm;   // 仅枪体（握把/细管/喷嘴）的最小表面距离
        public double clearanceLinkMm;   // 仅连杆/关节/底座的最小表面距离
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 6)]
        public double[] theta;       // 关节角（度）
        public int    spray;
        // 过渡标记（0=布行本体；1=换行/短换面过渡，枪没关），由 C++ 原样透传。
        // 只影响配色，不参与任何安全判据或开关枪语义。
        public int    kind;
        public int    ikOk;
        public int    reverted;
        public uint   violation;
        public int    worstKind;     // 全局最近部位（RS_SEG_*），-1 = 无位姿
        public int    worstJ0, worstJ1;
        public int    linkKind;      // 连杆/关节里最近的那一段
        public int    linkJ0, linkJ1;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct RobotMotionLimits
    {
        public double StraightSpeed, TurnSpeed;
        public double TcpAcceleration, TcpJerk, GunAxisSpeed;
        public double JointSpeed, JointAcceleration, JointJerk;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct RobotMotionPoint
    {
        public double Time, Speed, IncomingSpeedCap;
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 6)]
        public double[] JointVelocity;
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 6)]
        public double[] JointAccelerationAtPoint;
        public double JointSpeed, JointAcceleration, JointJerk;
        public uint Flags;

        public const uint StopForTurn = 1;
        public const uint JointUnchecked = 2;
        public const uint JointBranchJump = 4;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct RobotSafetyResult
    {
        public IntPtr points;        // RobotSafetyPoint*
        public int    count;
        public int    reachable;
        public int    tiltedPoints;
        public int    poseReverted;
        public int    violations;
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 11)]
        public int[]  byRule;
        public double minClearanceMm;      // 全部碰撞体
        public double minClearanceToolMm;  // 仅枪体
        public double minClearanceLinkMm;  // 仅连杆/关节/底座
        public double tiltMeanDeg;
        public double tiltP95Deg;
        public double tiltMaxDeg;
        public double standoffMaxErrMm;
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 16)]
        public double[] basePose;    // T_base_in_cloud（行主序）
        public int    baseAuto;
        public int    cloudPoints;
        public double cloudSpacingMm;
        public int    azRows;        // 方位角决策单元数（= 轨迹行数）
        public int    azStanceRows;  // 其中实际改用「站位侧」的行数（azMode=1 时恒为 0）
        public int    l0Issues;
        public int    aimMissPoints; // ABI 兼容字段，返回 0
        public double standoffMedianMm;
        public IntPtr error;         // const char*
    }

    // ---------------------------------------------------------------- 抖动评估（WB-001）
    // jitter_eval.h 的 C ABI 镜像（SPRAY_JITTER_ABI_VERSION = 1）。
    // 旧结构体 SprayTrajParams/Point/Result 布局不变；本组为版本化扩展入口。

    [StructLayout(LayoutKind.Sequential)]
    public struct SprayJitterEvalParams
    {
        public double cmdPeriodMs;          // 指令周期 T (ms)
        public double pointSpacingMm;       // 直段点距 d (mm)
        public double gain;                 // 加密深度 e (0..0.85)
        public double falloffMm;            // 过渡长度 f (mm)
        public double roundFactor;          // 圆角半径系数
        public double p99Target;            // 工程目标，默认 80
        public double p99Accept;            // 验收线，默认 90
        public double maxPeriodMs;          // 模型适用周期上限，默认 130
        public double minCornerSpacingMm;   // 拐角点距下限，默认 2.5
        public double periodStepMs;         // 周期步长，默认 1.0
        public double axisStepDeg;          // 姿态突变阈值，默认 3.0
        public double attitudeTotalDeg;     // 窗口累计姿态转角阈值，默认 60
        public double sharpTurnDeg;         // 尖角阈值，默认 30
        public double envelopeTolFrac;      // 包络偏差容差（|seg-expected|/d），默认 0.15
        public int    version;              // = 1
        public int    flags;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct SprayJitterCorner
    {
        public double centerArcMm;
        public double totalTurnDeg;
        public double angleWeight;
        public double radiusNominalMm;
        public double radiusEffectiveMm;
        public double gainEffective;
        public double falloffInputMm;
        public double falloffEffectiveMm;
        public double falloffRmsMm;
        public double straightSpacingMm;
        public double minSpacingMm;
        public double actualGain;
        public double vMmPerS;
        public double x1;
        public double x2;
        public double p99;
        public double rms;
        public double requiredPeriodMs;
        public double recommendedPeriodMs;
        public double recommendedP99;
        public double recommendedRms;
        public double speedCostRatio;
        public double axisTurnDeg;
        public double maxAxisStepDeg;
        public int    index;
        public int    firstPoint;
        public int    lastPoint;
        public int    centerPoint;
        public int    worstPoint;
        public int    overlap;
        public int    status;
        public int    reasons;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct SprayJitterReport
    {
        public IntPtr corners;              // SprayJitterCorner*，由 spray_jitter_free_report 释放
        public double cmdPeriodMs;
        public double recommendedPeriodMs;
        public double worstP99;
        public double worstRms;
        public double worstX1;
        public double worstX2;
        public double worstCenterArcMm;
        public double straightSpacingMm;
        public double measuredStraightSpacingMm;
        public double minSpacingMm;
        public double totalLengthMm;
        public double totalTimeMs;
        public double spanTimeMs;
        public double recommendedTotalTimeMs;
        public double speedCostRatio;
        public double maxEnvelopeDeviation;
        public double conflictArcMm;
        public int    version;
        public int    cornerCount;
        public int    worstCorner;
        public int    worstCenterPoint;
        public int    modelStatus;
        public int    feasibility;
        public int    conflictCorner;
        public int    pointCount;
        public int    unverifiedCount;
        public int    overlapCount;
        public int    flags;
    }

    public static class Native
    {
        const string Dll = "SprayTraj.dll";

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern SprayTrajParams spray_traj_default_params();

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern SprayTrajResult spray_traj_generate(
            [In] double[] xyz, int n, ref SprayTrajParams p);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern SprayTrajResult spray_traj_generate_tilted(
            [In] double[] xyz, int n, ref SprayTrajParams p, [In] double[] aimXYZ, double tiltK);

        /// <summary>
        /// 唯一规划入口：内部固定可喷侧=相机系 −Z、由 basePose+基准模式派生 aim、走倾斜生成。
        /// 查看器与 SprayVisionSimple 共用此函数，保证同一输入逐点一致。
        /// </summary>
        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern int spray_traj_plan_once_with_area(
            [In] double[] xyz, int n, ref SprayTrajParams p,
            [In] double[] basePose16, int aimRefMode, double tiltK, [In] double[]? conveyorDirBase,
            double minFaceArea, out SprayTrajResult result);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern void spray_traj_abi_sizes(out int parameters, out int plane, out int result);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern void spray_traj_free(ref SprayTrajResult res);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern void spray_traj_copy_face_ids(ref SprayTrajResult res, [Out] int[] faceIds);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern RobotSafetyParams robot_safety_default_params();

        /// <summary>对一条轨迹做可执行性校验 + 倾角修正。</summary>
        /// <param name="pts">轨迹点（spray_traj_generate 的输出）</param>
        /// <param name="cloudXyz">原始点云 xyz，必须与轨迹同坐标系</param>
        /// <param name="basePose16">T_base_in_cloud 4x4 行主序；null = 按工件质心自动假设</param>
        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern RobotSafetyResult robot_safety_check(
            [In] SprayTrajPoint[] pts, int n,
            [In] double[] cloudXyz, int cloudCount,
            [In] double[]? basePose16,
            ref RobotSafetyParams p);

        /// <summary>
        /// 同上，但显式给「重力向上」在**点云系**里的方向（不必归一化，函数内归一）。
        /// null 或零向量 ⇒ 退回点云 +Z，即 robot_safety_check 的行为。
        ///
        /// 为什么要这个：倾角口径里"朝上"是相对重力定义的，点云系 +Z 只在
        /// 「点云已经是机器人基座系（桌面正装采集）」时才等于重力向上。
        /// 相机系点云里 +Z 是光轴，用旧入口会把"朝上"判成"朝向相机"。
        /// </summary>
        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern RobotSafetyResult robot_safety_check_up(
            [In] SprayTrajPoint[] pts, int n,
            [In] double[] cloudXyz, int cloudCount,
            [In] double[]? basePose16,
            ref RobotSafetyParams p,
            [In] double[]? upCloud);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern RobotSafetyResult robot_safety_check_up_model(
            [In] SprayTrajPoint[] pts, int n, [In] double[] cloudXyz, int cloudCount,
            [In] double[]? basePose16, ref RobotSafetyParams p, [In] double[]? upCloud,
            RobotSafetyModel model);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern RobotSafetyResult robot_safety_check_g20_roll(
            [In] SprayTrajPoint[] pts, int n, [In] double[] cloudXyz, int cloudCount,
            [In] double[]? basePose16, ref RobotSafetyParams p, [In] double[]? upCloud, double rollDeg);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern RobotSafetyResult robot_safety_check_g20_bent(
            [In] SprayTrajPoint[] pts, int n, [In] double[] cloudXyz, int cloudCount,
            [In] double[]? basePose16, ref RobotSafetyParams p, [In] double[]? upCloud, double rollDeg);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern RobotSafetyResult robot_safety_check_rounded(
            [In] SprayTrajPoint[] pts, int n, [In] double[] cloudXyz, int cloudCount,
            [In] double[]? basePose16, ref RobotSafetyParams p, [In] double[]? upCloud,
            RobotSafetyModel model, double rollDeg, double cornerWindowMm, double outputSpacingMm);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern int robot_safety_plan_motion([In] RobotSafetyPoint[] points, int count,
            in RobotMotionLimits limits, [Out] RobotMotionPoint[] timed);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern int robot_safety_plan_motion(IntPtr points, int count,
            in RobotMotionLimits limits, [Out] RobotMotionPoint[] timed);

        /// <summary>设置/清除首点分支锚定用的参考关节（度，J1..J6）。传 null 清除。</summary>
        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern void robot_safety_set_first_seed([In] double[]? seed);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern void robot_safety_free(ref RobotSafetyResult res);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern IntPtr robot_safety_build_stamp();

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern IntPtr robot_safety_rule_name(uint bit);

        // ---------------------------------------------------------------- 抖动评估（WB-001）
        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern int spray_jitter_abi_version();

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern void spray_jitter_abi_sizes(out int evalParamsSize, out int cornerSize, out int reportSize);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern void spray_jitter_default_eval_params(ref SprayJitterEvalParams p);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern int spray_jitter_eval_v1(
            IntPtr pts, int n, ref SprayJitterEvalParams ep, out SprayJitterReport report);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern void spray_jitter_free_report(ref SprayJitterReport r);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern IntPtr spray_jitter_status_text(int status);

        [DllImport(Dll, CallingConvention = CallingConvention.Cdecl)]
        public static extern IntPtr spray_jitter_reason_text(int reasonBit);
    }
}
