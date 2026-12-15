// safety_driver.cpp —— 机器人安全层命令行驱动
//
// 用法：
//   spray_safety <traj.csv> <cloud.ply> <out.csv> [选项]
//
// 选项：
//   -standoff <mm>   喷距（必须与生成轨迹时一致，默认 100）
//   -safety <mm>     间隙告警阈值（P1，软约束，默认 20）
//   -hardclr <mm>    绝对安全距离/回退硬下限（默认 2；0=只要不穿透）
//   -search <mm>     判定带（默认 120；超过只报下界）
//   -tool <mm>       法兰→喷嘴（默认 150）
//   -tilt <deg>      δ=90°（竖直侧壁）时的倾角，其余按 δ/90 线性缩（默认 60）
//   -tiltmax <deg>   倾角上限（默认 60）
//   -rate <deg>      每点倾角最大变化（默认 3）
//   -sprayang <deg>  工艺喷角上限（默认 30）
//   -base <x> <y> <z> <rx> <ry> <rz>   基座位姿（mm / 度，ZYX 欧拉）；不给则自动假设
//   -reach <0|1>     是否需要"这台机器人可达"。1（默认）= 完整口径：可达 + 关节限位 +
//                    连杆碰撞 + 自碰撞；0 = 只查几何：喷距 + 倾角/喷角 + **枪体**碰撞。
//                    关掉后不解 IK（快一个量级），theta/ikOk 全 0，可达率按全部通过计。
//                    用于"点云本来就不是给这台机器人/这条站位用的"场合。
//   -fast <0|1>      姿态求解策略。0（默认）= 完整搜索：面级择优 + 倾角梯级 + 方位兜底 +
//                    S=32/96/400 三档抽样复核 + 逐点救援（每点平均 9.5 次 IK）。
//                    1 = 单次逆解：倾角取面内几何需求的最大值 + 「≤7 倾角 × 8 点」的
//                    轻量择优，每点 1~2 次 IK，不逐点搜救。碰撞/可达/关节/喷角判据一条不少。
//                    开口盒子 19082 点实测：30.8s → 1.59s（19×），可达率同为 99.3%；
//                    代价是深腔件 P0 报得更多（不再逐点找可避让的位姿），平面件逐值一致。
//   -quiet           只打印结论
//
// 退出码：0 = 无 P0（可执行）；1 = 有 P0（撞了 / 不可达）；2 = 参数或读文件错误
//
// 为什么单独一个 exe 而不是改 driver.cpp：driver.cpp 是轨迹生成的测试入口，
// 它的输出决定 9 个非曲面样本的 CSV 基线。安全层不能有一丝机会碰到那条链。

#include "robot_safety.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstddef>
#include <cstring>
#include <string>
#include <vector>

namespace {

// ---------------------------------------------------------------- PLY

struct PlyCloud {
    std::vector<double> xyz;
    int n = 0;
    std::string error;
};

bool readPly(const char* path, PlyCloud& out) {
    FILE* fp = fopen(path, "rb");
    if (!fp) {
        out.error = "打不开文件";
        return false;
    }
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    if (sz <= 0) {
        fclose(fp);
        out.error = "文件为空";
        return false;
    }
    std::string buf;
    buf.resize((size_t)sz);
    size_t got = fread(&buf[0], 1, (size_t)sz, fp);
    fclose(fp);
    buf.resize(got);

    bool ascii = false, binLE = false;
    long nVert = 0;
    size_t dataStart = 0;
    std::vector<std::pair<std::string, int> > props;   // (name, bytes)

    size_t pos = 0;
    while (pos < buf.size()) {
        size_t nl = buf.find('\n', pos);
        if (nl == std::string::npos) nl = buf.size();
        std::string line = buf.substr(pos, nl - pos);
        if (!line.empty() && line[line.size() - 1] == '\r') line.erase(line.size() - 1);
        if (line.rfind("format", 0) == 0) {
            ascii = line.find("ascii") != std::string::npos;
            binLE = line.find("binary_little_endian") != std::string::npos;
        } else if (line.rfind("element vertex", 0) == 0) {
            sscanf(line.c_str(), "element vertex %ld", &nVert);
        } else if (line.rfind("property", 0) == 0) {
            char type[64] = {0}, name[64] = {0};
            if (sscanf(line.c_str(), "property %63s %63s", type, name) == 2) {
                std::string ts(type);
                int bytes = 4;
                if (ts == "char" || ts == "uchar" || ts == "int8" || ts == "uint8") bytes = 1;
                else if (ts == "short" || ts == "ushort" || ts == "int16" || ts == "uint16") bytes = 2;
                else if (ts == "int" || ts == "uint" || ts == "int32" || ts == "uint32" || ts == "float" ||
                         ts == "float32") bytes = 4;
                else if (ts == "double" || ts == "float64") bytes = 8;
                props.push_back(std::make_pair(std::string(name), bytes));
            }
        } else if (line.rfind("end_header", 0) == 0) {
            dataStart = (nl < buf.size()) ? nl + 1 : buf.size();
            break;
        }
        pos = nl + 1;
    }
    if (nVert <= 0 || props.empty()) {
        out.error = "PLY 头解析失败（缺 vertex 或 property）";
        return false;
    }

    int ix = -1, iy = -1, iz = -1;
    for (size_t i = 0; i < props.size(); ++i) {
        if (props[i].first == "x") ix = (int)i;
        else if (props[i].first == "y") iy = (int)i;
        else if (props[i].first == "z") iz = (int)i;
    }
    if (ix < 0 || iy < 0 || iz < 0) {
        out.error = "PLY 缺 x/y/z 属性";
        return false;
    }

    out.xyz.reserve((size_t)nVert * 3);
    if (ascii) {
        const char* q = buf.data() + dataStart;
        const char* end = buf.data() + buf.size();
        int nProp = (int)props.size();
        while (q < end && out.n < nVert) {
            double v[3] = {0, 0, 0};
            bool ok = true;
            for (int k = 0; k < nProp; ++k) {
                while (q < end && (*q == ' ' || *q == '\t' || *q == '\r' || *q == '\n')) ++q;
                if (q >= end) {
                    ok = false;
                    break;
                }
                char* e2 = nullptr;
                double d = std::strtod(q, &e2);
                if (e2 == q) {
                    ok = false;
                    break;
                }
                if (k == ix) v[0] = d;
                else if (k == iy) v[1] = d;
                else if (k == iz) v[2] = d;
                q = e2;
            }
            if (!ok) break;
            out.xyz.push_back(v[0]);
            out.xyz.push_back(v[1]);
            out.xyz.push_back(v[2]);
            ++out.n;
            while (q < end && *q != '\n') ++q;
            if (q < end) ++q;
        }
    } else if (binLE) {
        int stride = 0;
        int off[3] = {0, 0, 0};
        for (int i = 0; i < (int)props.size(); ++i) {
            if (props[i].first == "x") off[0] = stride;
            else if (props[i].first == "y") off[1] = stride;
            else if (props[i].first == "z") off[2] = stride;
            stride += props[i].second;
        }
        // 记录坐标类型宽度（浮点也可能是 double）
        int w[3] = {4, 4, 4};
        for (int i = 0; i < (int)props.size(); ++i) {
            if (props[i].first == "x") w[0] = props[i].second;
            else if (props[i].first == "y") w[1] = props[i].second;
            else if (props[i].first == "z") w[2] = props[i].second;
        }
        const unsigned char* base = (const unsigned char*)buf.data() + dataStart;
        size_t avail = buf.size() - dataStart;
        for (long i = 0; i < nVert; ++i) {
            if ((size_t)(i * stride + stride) > avail) break;
            double v[3];
            for (int k = 0; k < 3; ++k) {
                const unsigned char* p = base + (size_t)i * stride + off[k];
                if (w[k] == 4) {
                    float f;
                    memcpy(&f, p, 4);
                    v[k] = f;
                } else if (w[k] == 8) {
                    double d;
                    memcpy(&d, p, 8);
                    v[k] = d;
                } else {
                    v[k] = 0.0;
                }
            }
            out.xyz.push_back(v[0]);
            out.xyz.push_back(v[1]);
            out.xyz.push_back(v[2]);
            ++out.n;
        }
    } else {
        out.error = "只支持 ascii / binary_little_endian PLY";
        return false;
    }

    if (out.n == 0) {
        out.error = "没读到任何点";
        return false;
    }
    return true;
}

// ---------------------------------------------------------------- 轨迹 CSV

struct TrajCsv {
    std::vector<SprayTrajPoint> pts;
    std::vector<std::string> header;
    std::vector<std::vector<std::string> > rawRows;   // 原始 token，用于原样带出额外列
    int kindColumn = -1;
    std::string error;
};

bool readTraj(const char* path, TrajCsv& out) {
    FILE* fp = fopen(path, "rb");
    if (!fp) {
        out.error = "打不开轨迹文件";
        return false;
    }
    std::string all;
    char chunk[65536];
    size_t got;
    while ((got = fread(chunk, 1, sizeof(chunk), fp)) > 0) all.append(chunk, got);
    fclose(fp);
    // 去 BOM
    if (all.size() >= 3 && (unsigned char)all[0] == 0xEF && (unsigned char)all[1] == 0xBB &&
        (unsigned char)all[2] == 0xBF)
        all.erase(0, 3);

    std::vector<std::string> lines;
    {
        size_t pos = 0;
        while (pos <= all.size()) {
            size_t nl = all.find('\n', pos);
            std::string ln = (nl == std::string::npos) ? all.substr(pos) : all.substr(pos, nl - pos);
            while (!ln.empty() && (ln[ln.size() - 1] == '\r' || ln[ln.size() - 1] == ' ')) ln.erase(ln.size() - 1);
            if (!ln.empty()) lines.push_back(ln);
            if (nl == std::string::npos) break;
            pos = nl + 1;
        }
    }
    if (lines.size() < 2) {
        out.error = "轨迹文件为空或只有表头";
        return false;
    }

    auto split = [](const std::string& s, char sep) {
        std::vector<std::string> v;
        size_t pos = 0;
        while (true) {
            size_t p = s.find(sep, pos);
            if (p == std::string::npos) {
                v.push_back(s.substr(pos));
                break;
            }
            v.push_back(s.substr(pos, p - pos));
            pos = p + 1;
        }
        return v;
    };

    out.header = split(lines[0], ',');
    for (auto& h : out.header) {
        size_t a = h.find_first_not_of(" \t");
        size_t b = h.find_last_not_of(" \t");
        h = (a == std::string::npos) ? std::string() : h.substr(a, b - a + 1);
    }
    int idx[9] = {-1, -1, -1, -1, -1, -1, -1, -1, -1};
    const char* want[9] = {"x", "y", "z", "i", "j", "k", "speed", "spray", "kind"};
    for (int w = 0; w < 9; ++w) {
        for (size_t c = 0; c < out.header.size(); ++c) {
            std::string h = out.header[c];
            for (auto& ch : h) ch = (char)tolower((unsigned char)ch);
            if (h == want[w]) {
                idx[w] = (int)c;
                break;
            }
        }
    }
    out.kindColumn = idx[8];
    for (int w = 0; w < 6; ++w) {
        if (idx[w] < 0) {
            out.error = std::string("轨迹缺列 ") + want[w];
            return false;
        }
    }

    for (size_t r = 1; r < lines.size(); ++r) {
        std::vector<std::string> tok = split(lines[r], ',');
        if (tok.size() < 6) continue;
        SprayTrajPoint p;
        memset(&p, 0, sizeof(p));
        p.x = atof(tok[idx[0]].c_str());
        p.y = atof(tok[idx[1]].c_str());
        p.z = atof(tok[idx[2]].c_str());
        p.i = atof(tok[idx[3]].c_str());
        p.j = atof(tok[idx[4]].c_str());
        p.k = atof(tok[idx[5]].c_str());
        p.speed = idx[6] >= 0 && idx[6] < (int)tok.size() ? atof(tok[idx[6]].c_str()) : 200.0;
        p.spray = idx[7] >= 0 && idx[7] < (int)tok.size() ? atoi(tok[idx[7]].c_str()) : 1;
        p.kind = idx[8] >= 0 && idx[8] < (int)tok.size() ? atoi(tok[idx[8]].c_str()) : 0;
        out.pts.push_back(p);
        out.rawRows.push_back(tok);
    }
    if (out.pts.empty()) {
        out.error = "轨迹没有数据行";
        return false;
    }
    return true;
}

// 最近碰撞部位名（与控制台/CSV 共用；robot_safety.cpp 内部同名函数不对外）
std::string segName(int kind, int j0, int j1) {
    char b[48];
    switch (kind) {
        case RS_SEG_GRIP: return "工具握把";
        case RS_SEG_PIPE: return "工具细管";
        case RS_SEG_BASE_COL: return "底座立柱";
        case RS_SEG_BASE_NECK: return "底座颈";
        case RS_SEG_JOINT: snprintf(b, sizeof(b), "关节J%d", j0); return b;
        case RS_SEG_LINK: snprintf(b, sizeof(b), "连杆J%d-J%d", j0, j1); return b;
        default: return "—";
    }
}

const char* violText(unsigned int v, std::string& buf) {
    buf.clear();
    for (int i = 0; i < RS_VIOL_COUNT; ++i) {
        if (v & (1u << i)) {
            const char* nm = robot_safety_rule_name(1u << i);
            if (!nm) continue;
            if (!buf.empty()) buf += "|";
            buf += nm;
        }
    }
    return buf.c_str();
}

}  // namespace

int main(int argc, char** argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    // --abi：打印结构体尺寸/偏移，供 C# 侧 Marshal.SizeOf 对照。
    // 跨语言 ABI 出错的表现是"字段全错位、数值离谱但不崩"，很难查，所以留一个自检入口。
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--abi")) {
            printf("RobotSafetyParams  size=%d\n", (int)sizeof(RobotSafetyParams));
            printf("RobotSafetyPoint   size=%d\n", (int)sizeof(RobotSafetyPoint));
            printf("RobotSafetyResult  size=%d\n", (int)sizeof(RobotSafetyResult));
            printf("  Point.x=%d tiltDeg=%d theta=%d spray=%d violation=%d\n",
                   (int)offsetof(RobotSafetyPoint, x), (int)offsetof(RobotSafetyPoint, tiltDeg),
                   (int)offsetof(RobotSafetyPoint, theta), (int)offsetof(RobotSafetyPoint, spray),
                   (int)offsetof(RobotSafetyPoint, violation));
            printf("  Res.byRule=%d basePose=%d error=%d\n", (int)offsetof(RobotSafetyResult, byRule),
                   (int)offsetof(RobotSafetyResult, basePose), (int)offsetof(RobotSafetyResult, error));
            // 新增字段的偏移也要报：C# 侧用 Marshal.OffsetOf 对这几个数，
            // 只对总尺寸不够（字段整体错位时总尺寸常常还是对的）。
            printf("  Res.azRows=%d azStanceRows=%d · Params.safety=%d hardClearance=%d azMode=%d\n",
                   (int)offsetof(RobotSafetyResult, azRows), (int)offsetof(RobotSafetyResult, azStanceRows),
                   (int)offsetof(RobotSafetyParams, safety), (int)offsetof(RobotSafetyParams, hardClearance),
                   (int)offsetof(RobotSafetyParams, azMode));
            return 0;
        }
    }
    if (argc < 4) {
        printf("用法: spray_safety <traj.csv> <cloud.ply> <out.csv> [选项]\n");
        printf("      -standoff -safety -hardclr -search -tool -tilt -tiltmax -rate -sprayang\n");
        printf("      -hardclr <mm>  绝对安全距离/回退硬下限（默认 2；0=只要不穿透）\n");
        printf("      -threads <n>  -stride <n>  -voxel <mm>  -azmode <0|1>  -base <x y z rx ry rz>\n");
        printf("      -model <VS-087|CGXi-G20|CGXi-G9|CGXi-G9-bent>  运动学和碰撞模型，默认 VS-087\n");
        printf("      -up <+X|-X|+Y|-Y|+Z|-Z | x y z>  点云系重力向上方向（默认 +Z=旧口径）。\n");
        printf("          点云是相机系时必须改：相机 +Z 是光轴不是重力，倾角『朝上』会判错方向。\n");
        printf("      -reach <0|1>   1=要求可达（完整口径，默认）；0=只查几何（不解 IK / 不查连杆自碰撞）\n");
        printf("      -fast <0|1>    1=单次逆解（姿态解析、每点 1 次 IK、不搜救不回退）\n");
        printf("      -tiltmode <0|1> 1=倾角逐点连续（tilt=系数×δ/90，δ=法向与重力向上夹角，系数见 -tilt）；\n");
        printf("                      0=面级常量（默认：一个面组锁一个倾角）\n");
        printf("      -tiltj5 <0|1>  1=逐点解析救 J5（倾角+方位由前臂方向反推，姿态逐点可变）；优先于 -tiltmode\n");
        printf("      -tiltref <auto|x|-x|y|-y|up|part>  倾角基准轴（决定 α 与 tilt=系数×α/90）：\n");
        printf("                      auto=基座 ±X（历史口径，前提是工件在基座 +X 前方，DENSO 布置）\n");
        printf("                      part=基座→工件（点云质心在基座系的水平投影，推荐现场用）\n");
        printf("                      up=重力向上；x/-x/y/-y=强制某根基座轴。缺基座位姿时只有 up 有效\n");
        printf("      -geometry-first <0|1>  保留喷涂 TCP，先规划枪轴，按 -reach 对最终位姿做运动学检查\n");
        printf("      -reach-assist <0|1>  在已知基座上，固定 TCP 并搜索枪轴方位，尝试修正不可达枪姿\n");
        printf("      -shape-shift <0|1>   允许整条 TCP 轨迹平移或等比缩放，并复核喷枪瞄准和机器人运动学\n");
        printf("      -quiet\n");
        printf("      -azmode 0 = 按机器人站位逐行择优进刀侧（默认）；1 = 只用「向上」（旧口径）\n");
        return 2;
    }
    const char* trajPath = argv[1];
    const char* cloudPath = argv[2];
    const char* outPath = argv[3];

    RobotSafetyParams p = robot_safety_default_params();
    int model = RS_MODEL_VS087;
    double basePose[16];
    bool hasBase = false;
    double up[3] = {0, 0, 1};   // 点云系重力向上；默认旧口径 +Z
    bool hasUp = false;
    bool quiet = false;
    bool reach = true;   // 是否要求"这台机器人够得着/不撞自己"（对应 p.requireReach）

    for (int i = 4; i < argc; ++i) {
        if (!strcmp(argv[i], "-model") && i + 1 < argc) {
            const char* name = argv[++i];
            if (!strcmp(name, "VS-087")) model = RS_MODEL_VS087;
            else if (!strcmp(name, "CGXi-G20") || !strcmp(name, "G20")) model = RS_MODEL_CGXI_G20;
            else if (!strcmp(name, "CGXi-G9") || !strcmp(name, "G9") || !strcmp(name, "R9-155S2-W")) model = RS_MODEL_CGXI_G9;
            else if (!strcmp(name, "CGXi-G9-bent") || !strcmp(name, "G9-bent")) model = RS_MODEL_CGXI_G9_BENT;
            else { printf("未知机型: %s\n", name); return 2; }
        }
        else if (!strcmp(argv[i], "-standoff") && i + 1 < argc) p.standoff = atof(argv[++i]);
        else if (!strcmp(argv[i], "-safety") && i + 1 < argc) p.safety = atof(argv[++i]);
        else if ((!strcmp(argv[i], "-hardclr") || !strcmp(argv[i], "-hard")) && i + 1 < argc) p.hardClearance = atof(argv[++i]);
        else if (!strcmp(argv[i], "-search") && i + 1 < argc) p.search = atof(argv[++i]);
        else if (!strcmp(argv[i], "-tool") && i + 1 < argc) p.toolLen = atof(argv[++i]);
        else if (!strcmp(argv[i], "-tilt") && i + 1 < argc) p.tiltNonUpDeg = atof(argv[++i]);
        else if (!strcmp(argv[i], "-tiltmax") && i + 1 < argc) p.tiltMaxDeg = atof(argv[++i]);
        else if (!strcmp(argv[i], "-rate") && i + 1 < argc) p.tiltRateDeg = atof(argv[++i]);
        else if (!strcmp(argv[i], "-sprayang") && i + 1 < argc) p.maxSprayAngleDeg = atof(argv[++i]);
        else if (!strcmp(argv[i], "-threads") && i + 1 < argc) p.threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-stride") && i + 1 < argc) p.linkStride = std::max(1, atoi(argv[++i]));
        else if (!strcmp(argv[i], "-voxel") && i + 1 < argc) p.voxelMm = atof(argv[++i]);
        else if (!strcmp(argv[i], "-azmode") && i + 1 < argc) p.azMode = atoi(argv[++i]);
        else if ((!strcmp(argv[i], "-reach") || !strcmp(argv[i], "-kin")) && i + 1 < argc) {
            // 0 = 不要求可达：只查几何（喷距/倾角/枪体），不解 IK、不查连杆与自碰撞。
            // 点云不是给当前机器人型号用时（臂展/站位都不对）就关掉它，别让可达率
            // 把"轨迹铺得对不对"盖过去。
            reach = atoi(argv[++i]) != 0;
        }
        else if (!strcmp(argv[i], "-quiet")) quiet = true;
        else if ((!strcmp(argv[i], "-fast") || !strcmp(argv[i], "-onepass")) && i + 1 < argc) {
            // 1 = 单次逆解：姿态纯解析（倾角按法向线性、方位向上），每点只解 1 次 IK，
            // 解不出就照实报不可达，不搜救、不回退、不做面级抽样择优。
            // 碰撞/可达/关节/喷角四类判据一条不少，只是不再为"挑一个更好解的倾角"反复试解。
            // 注意 fastPose 是位掩码，这里只动 bit0，不影响 -tiltmode 设的 bit1。
            if (atoi(argv[++i]) != 0) p.fastPose |= RS_POSE_FAST;
            else                     p.fastPose &= ~RS_POSE_FAST;
        }
        else if (!strcmp(argv[i], "-geometry-first") && i + 1 < argc) {
            if (atoi(argv[++i]) != 0) p.fastPose |= RS_POSE_GEOMETRY_FIRST;
            else                     p.fastPose &= ~RS_POSE_GEOMETRY_FIRST;
        }
        else if (!strcmp(argv[i], "-reach-assist") && i + 1 < argc) {
            if (atoi(argv[++i]) != 0) p.fastPose |= RS_POSE_REACH_ASSIST;
            else                     p.fastPose &= ~RS_POSE_REACH_ASSIST;
        }
        else if (!strcmp(argv[i], "-shape-shift") && i + 1 < argc) {
            if (atoi(argv[++i]) != 0) p.fastPose |= RS_POSE_SHAPE_SHIFT;
            else                     p.fastPose &= ~RS_POSE_SHAPE_SHIFT;
        }
        else if ((!strcmp(argv[i], "-tiltmode") || !strcmp(argv[i], "-tiltperp")) && i + 1 < argc) {
            // 1 = 倾角逐点连续：tilt = tiltNonUpDeg × δ/90，δ = 法向与 +Z（正位置）夹角，
            //     **不做面级常量**。法向连续 ⟹ 倾角连续，桶壁一圈不再被切成 0°/25° 两块。
            // 0 = 面级常量（默认，工艺要求"面内姿态恒定"的旧口径）。
            if (atoi(argv[++i]) != 0) p.fastPose |= RS_POSE_TILT_PERP;
            else                     p.fastPose &= ~RS_POSE_TILT_PERP;
        }
        else if ((!strcmp(argv[i], "-tiltj5") || !strcmp(argv[i], "-j5")) && i + 1 < argc) {
            // 1 = 逐点解析救 J5：倾角与方位都由「前臂方向 ⊕ 法向」反推，目标是让 |θ5|
            //     留够 jointMarginMin 余量。**姿态逐点可变**（取消面级常量）。
            // 推导与实测见 outputs/diag_关节限位_J5_2026-11-10.md。
            // 与 -tiltmode 可同时置位，本开关优先。
            if (atoi(argv[++i]) != 0) p.fastPose |= RS_POSE_TILT_J5;
            else                     p.fastPose &= ~RS_POSE_TILT_J5;
        }
        else if ((!strcmp(argv[i], "-tiltref") || !strcmp(argv[i], "-tiltbase")) && i + 1 < argc) {
            // 倾角基准轴：决定 α（法向与基准的夹角），进而决定 tilt = 系数×α/90。
            // 老默认是"基座 ±X"，前提是工件挂在基座 +X 前方（DENSO 工位布置）。
            // 换机型/换安装方位后该前提不成立，必须能显式指定。
            const char* v = argv[++i];
            if      (!strcmp(v, "auto")) p.tiltRefMode = 0;
            else if (!strcmp(v, "x")  || !strcmp(v, "+x")) p.tiltRefMode = 1;
            else if (!strcmp(v, "-x") || !strcmp(v, "nx")) p.tiltRefMode = 2;
            else if (!strcmp(v, "y")  || !strcmp(v, "+y")) p.tiltRefMode = 3;
            else if (!strcmp(v, "-y") || !strcmp(v, "ny")) p.tiltRefMode = 4;
            else if (!strcmp(v, "up") || !strcmp(v, "gravity")) p.tiltRefMode = 5;
            else if (!strcmp(v, "part") || !strcmp(v, "base2part")) p.tiltRefMode = 6;
            else { printf("未知倾角基准: %s（可选 auto|x|-x|y|-y|up|part）\n", v); return 2; }
        }
        else if (!strcmp(argv[i], "-base") && i + 6 < argc) {
            // 防呆：`-base "0 0 0 0 0 0"` 用引号包成一个参数时，后面 6 个 token 会变成
            // 后续的开关名（-model/-up/...），atof 全给 0，且把这些开关**吃掉**——
            // 表现为"机型回落到 VS-087、可达 0%"，非常难查。这里直接报错退出。
            bool num6 = true;
            for (int k = 1; k <= 6; ++k) {
                const char c0 = argv[i + k][0];
                if (!(c0 == '+' || c0 == '-' || c0 == '.' || (c0 >= '0' && c0 <= '9'))) { num6 = false; break; }
            }
            if (!num6) {
                printf("-base 需要 6 个**分开的**数字（x y z rx ry rz，后三个为度）："
                       "不要用引号包成一个参数，否则后续开关会被吞掉。\n");
                return 2;
            }
            double x = atof(argv[i + 1]), y = atof(argv[i + 2]), z = atof(argv[i + 3]);
            double rx = atof(argv[i + 4]) * 3.14159265358979323846 / 180.0;
            double ry = atof(argv[i + 5]) * 3.14159265358979323846 / 180.0;
            double rz = atof(argv[i + 6]) * 3.14159265358979323846 / 180.0;
            i += 6;
            // R = Rz·Ry·Rx（与 DENSO P 型数据姿态约定一致）
            double cz = cos(rz), sz_ = sin(rz), cy = cos(ry), sy_ = sin(ry), cx = cos(rx), sx = sin(rx);
            double R[3][3];
            R[0][0] = cz * cy;
            R[0][1] = cz * sy_ * sx - sz_ * cx;
            R[0][2] = cz * sy_ * cx + sz_ * sx;
            R[1][0] = sz_ * cy;
            R[1][1] = sz_ * sy_ * sx + cz * cx;
            R[1][2] = sz_ * sy_ * cx - cz * sx;
            R[2][0] = -sy_;
            R[2][1] = cy * sx;
            R[2][2] = cy * cx;
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) basePose[r * 4 + c] = R[r][c];
            }
            basePose[3] = basePose[7] = basePose[11] = 0.0;
            basePose[12] = basePose[13] = basePose[14] = 0.0;
            basePose[15] = 1.0;
            basePose[3] = x;
            basePose[7] = y;
            basePose[11] = z;
            hasBase = true;
        }
        // 重力向上方向（点云系）。不给 = 旧口径 (0,0,1)。
        // 支持简写 -up +Y / -Y / +X ... 和显式三分量 -up 0 -1 0。
        else if (!strcmp(argv[i], "-up") && i + 1 < argc) {
            std::string a = argv[i + 1];
            for (auto& ch : a) ch = (char)toupper((unsigned char)ch);
            bool named = true;
            if      (a == "+X") { up[0] =  1; up[1] = 0; up[2] = 0; i += 1; }
            else if (a == "-X") { up[0] = -1; up[1] = 0; up[2] = 0; i += 1; }
            else if (a == "+Y") { up[0] = 0; up[1] =  1; up[2] = 0; i += 1; }
            else if (a == "-Y") { up[0] = 0; up[1] = -1; up[2] = 0; i += 1; }
            else if (a == "+Z") { up[0] = 0; up[1] = 0; up[2] =  1; i += 1; }
            else if (a == "-Z") { up[0] = 0; up[1] = 0; up[2] = -1; i += 1; }
            else named = false;
            if (!named) {
                if (i + 3 >= argc) {
                    printf("-up 需要 3 个分量：-up x y z（或简写 -up +Y）\n");
                    return 2;
                }
                up[0] = atof(argv[i + 1]);
                up[1] = atof(argv[i + 2]);
                up[2] = atof(argv[i + 3]);
                i += 3;
            }
            hasUp = true;
        }
    }
    p.requireReach = reach ? 1 : 0;

    TrajCsv traj;
    if (!readTraj(trajPath, traj)) {
        printf("轨迹读取失败: %s (%s)\n", traj.error.c_str(), trajPath);
        return 2;
    }
    PlyCloud cloud;
    if (!readPly(cloudPath, cloud)) {
        printf("点云读取失败: %s (%s)\n", cloud.error.c_str(), cloudPath);
        return 2;
    }
    if (model == RS_MODEL_CGXI_G9_BENT) p.toolLen = RS_G9_TCP2_BARREL_MM;
    if (!quiet) {
        printf("轨迹 %d 点 · 点云 %d 点\n", (int)traj.pts.size(), cloud.n);
        printf("参数: standoff=%.1f safety=%.1f hardClearance=%.1f search=%.1f tool=%.1f tilt=%.1f/%.1f rate=%.1f sprayAngle<=%.1f\n",
               p.standoff, p.safety, p.hardClearance, p.search, p.toolLen, p.tiltNonUpDeg, p.tiltMaxDeg,
               p.tiltRateDeg, p.maxSprayAngleDeg);
        if (p.fastPose & RS_POSE_GEOMETRY_FIRST)
            printf("姿态规划: 几何优先，运动学仅复核已确定的位姿\n");
        {
            static const char* kRefName[] = {
                "自动(基座 ±X，历史口径)", "基座 +X", "基座 −X", "基座 +Y", "基座 −Y",
                "重力向上", "基座→工件(质心水平投影)" };
            printf("倾角基准: %s（tiltRefMode=%d；决定 α，进而决定 tilt=系数×α/90）\n",
                   kRefName[p.tiltRefMode], p.tiltRefMode);
        }
        printf("口径: reach=%d（1=几何+运动学；0=仅几何，不解 IK）· 姿态=%s · 倾角=%s\n",
               p.requireReach,
               (p.fastPose & RS_POSE_FAST) ? "单次逆解" : "搜索",
               (p.fastPose & RS_POSE_TILT_J5) ? "逐点解析救J5（姿态逐点可变）"
                                              : ((p.fastPose & RS_POSE_TILT_PERP)
                                                     ? "逐点连续（tilt=系数×δ/90，系数见 -tilt）"
                                                     : "面级常量"));
    }

    if (!quiet) printf("机型: %s\n", model == RS_MODEL_CGXI_G20 ? "CGXi-G20" :
                                       model == RS_MODEL_CGXI_G9_BENT ? "CGXi-G9-bent (TCP_2)" :
                                      model == RS_MODEL_CGXI_G9 ? "CGXi-G9" : "VS-087");
    RobotSafetyResult r = robot_safety_check_up_model(traj.pts.data(), (int)traj.pts.size(),
        cloud.xyz.data(), cloud.n, hasBase ? basePose : nullptr, &p, hasUp ? up : nullptr, model);
    if (r.error) {
        printf("失败: %s\n", r.error);
        robot_safety_free(&r);
        return 2;
    }

    // ---- 输出 CSV：前 8 列按 master 格式重写，中间额外列原样带出，新列追加
    FILE* fc = fopen(outPath, "w");
    if (!fc) {
        printf("写不了 %s\n", outPath);
        robot_safety_free(&r);
        return 2;
    }
    int nCols = (int)traj.header.size();
    // kind 显式写在 spray 后面：它是"过渡段但枪没关"的标记（换行/短换面），
    // 修正层要靠它画橙色。输入若已带 kind 列，就不要再从 c>=8 里重复带一遍。
    fprintf(fc, "X,Y,Z,I,J,K,speed,spray,kind");
    for (int c = 8; c < nCols; ++c) {
        if (c != traj.kindColumn) fprintf(fc, ",%s", traj.header[c].c_str());
    }
    fprintf(fc, ",tilt_deg,clearance_mm,clearance_tool_mm,clearance_link_mm,worst_part,link_part,"
                "self_gap_mm,margin_deg,standoff_err_mm,lifted_mm,cond,reverted,"
                "J1_deg,J2_deg,J3_deg,J4_deg,J5_deg,J6_deg,violation\n");
    std::string vbuf;
    const int nRaw = (int)traj.rawRows.size();
    for (int i = 0; i < r.count; ++i) {
        const RobotSafetyPoint& q = r.points[i];
        fprintf(fc, "%.3f,%.3f,%.3f,%.4f,%.4f,%.4f,%.1f,%d,%d", q.x, q.y, q.z, q.i, q.j, q.k, q.speed, q.spray, q.kind);
        // ⚠ 越界防护是必须的，不是保险：安全层会**插补点**（步长硬上限那段把大步切成
        // 小步），输出点数 r.count 因此常常大于输入行数 nRaw。这里原来直接写
        // traj.rawRows[i] —— 插补一发生就越界读，实测 p047 界面口径
        // （1212 点 → 输出 1217 点）8 次里崩 7 次（SIGSEGV），
        // 而且崩之前读到的是随机内存，会让"输出行数"在多次运行间抖动，
        // 对拍时被误判成算法不稳定。插补点没有对应的输入行，额外列留空。
        const std::vector<std::string>* tok = (i < nRaw) ? &traj.rawRows[i] : nullptr;
        for (int c = 8; c < nCols; ++c) {
            if (c != traj.kindColumn)
                fprintf(fc, ",%s", (tok && c < (int)tok->size()) ? (*tok)[c].c_str() : "");
        }
        // MSVC 的 %f 遇到 inf 会打出 "-1.#INF00"，CSV 直接不可解析；
        // 不可达点的 clearance 就是 -inf，这里必须显式写成 nan。
        auto num = [](double v, int prec, char* buf, size_t n) {
            if (!std::isfinite(v)) snprintf(buf, n, "nan");
            else snprintf(buf, n, "%.*f", prec, v);
            return buf;
        };
        char b1[32], b2[32], b3[32], b4[32], b5[32], b6[32], b7[32], b8[32], b9[32];
        fprintf(fc, ",%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%d,", num(q.tiltDeg, 2, b1, sizeof(b1)),
                num(q.clearanceMm, 2, b2, sizeof(b2)), num(q.clearanceToolMm, 2, b9, sizeof(b9)),
                num(q.clearanceLinkMm, 2, b8, sizeof(b8)), segName(q.worstKind, q.worstJ0, q.worstJ1).c_str(),
                segName(q.linkKind, q.linkJ0, q.linkJ1).c_str(),
                num(q.selfGapMm, 2, b3, sizeof(b3)),
                num(q.marginDeg, 2, b4, sizeof(b4)), num(q.standoffErrMm, 6, b5, sizeof(b5)),
                num(q.liftedMm, 1, b6, sizeof(b6)), num(q.cond, 1, b7, sizeof(b7)), q.reverted);
        for (int k = 0; k < 6; ++k) fprintf(fc, "%.3f,", q.theta[k]);
        fprintf(fc, "%s\n", violText(q.violation, vbuf));
    }
    fclose(fc);

    // 基座位姿落盘：对拍 DensoArmKine 时要用同一个 T_base_in_cloud，
    // 否则"两边间隙不一致"会被误判成算法差异。
    {
        std::string bp = std::string(outPath) + ".base.json";
        FILE* fj = fopen(bp.c_str(), "w");
        if (fj) {
            fprintf(fj, "{\n  \"T_base_in_cloud\": [\n");
            for (int row = 0; row < 4; ++row) {
                fprintf(fj, "    [%.9f, %.9f, %.9f, %.9f]%s\n", r.basePose[row * 4 + 0],
                        r.basePose[row * 4 + 1], r.basePose[row * 4 + 2], r.basePose[row * 4 + 3],
                        row < 3 ? "," : "");
            }
            fprintf(fj, "  ],\n  \"auto\": %d,\n  \"tool_len\": %.3f,\n  \"standoff\": %.3f,\n  \"search\": %.3f\n}\n",
                    r.baseAuto, p.toolLen, p.standoff, p.search);
            fclose(fj);
        }
    }

    // ---- 结论
    // 等级以 robot_safety.h 的 RS_VIOL_* 注释为唯一权威：
    //   P0 = IK_FAIL / COLLISION / SELF_COLLISION / LINK_HIT / TOOL_HIT
    //   P1 = CLEARANCE / JOINT_LIMIT / SPRAY_ANGLE
    //   P2 = NEAR_SINGULAR / TILT_JUMP
    // verdict 只由 P0/P1 决定 —— P2 是"注意"级，不升级结论。
    //
    // 这里原先用 r.violations > 0 判 WARNINGS，把 P2 也算进去了，于是出现
    // "界面 PASS、命令行 PASS_WITH_WARNINGS"的分歧（垃圾桶件 P2=33）。同时 P0
    // 是按类型累加、界面是按点去重（开口盒子 1112 vs 805）。现在统一成界面的口径：
    // 每个点取命中里的最高等级、只计一次；累加值另起一行给出，便于排查。
    static const int kLevel[RS_VIOL_COUNT] = {
        0,  // 0 IK_FAIL         P0
        0,  // 1 COLLISION       P0（细分后不再置位，保留以防将来启用）
        1,  // 2 CLEARANCE       P1
        0,  // 3 SELF_COLLISION  P0
        1,  // 4 JOINT_LIMIT     P1
        1,  // 5 SPRAY_ANGLE     P1
        2,  // 6 NEAR_SINGULAR   P2
        2,  // 7 TILT_JUMP       P2
        0,  // 8 LINK_HIT        P0
        0,  // 9 TOOL_HIT        P0
        2   // 10 STEP_JUMP      P2（相邻 TCP 步长，跨行/跨换段也查）
    };
    int acc[3] = {0, 0, 0};      // 按类型累加（同一点可进多个桶）
    for (int b = 0; b < RS_VIOL_COUNT; ++b) {
        const char* nm = robot_safety_rule_name(1u << b);
        int lv = kLevel[b];
        acc[lv] += r.byRule[b];
        if (r.byRule[b] > 0 && !quiet) {
            printf("  %-15s %7d  [P%d]\n", nm ? nm : "?", r.byRule[b], lv);
        }
    }
    int pts[3] = {0, 0, 0};      // 按点去重：该点取命中的最高等级
    // 同时按「喷涂点 / 空移点」拆开数。空移段现在按点距铺满（每 4mm 一个 spray=0 点），
    // 于是它也被逐点判 IK/碰撞 —— 以前空移段只有几个拐点，这一层几乎等于没查。
    // 两类的含义完全不同，混在一个 P0 里会被误读成"喷涂变差了"：
    //   喷涂点 P0 = 这个位姿喷不了（要改工艺/姿态）；
    //   空移点 P0 = 这条路走不通（要改空移路径/站位，不动喷涂）。
    int ptsS[3] = {0, 0, 0}, ptsM[3] = {0, 0, 0};
    for (int i = 0; i < r.count; ++i) {
        unsigned int v = r.points[i].violation;
        if (!v) continue;
        int lv = 2;
        for (int b = 0; b < RS_VIOL_COUNT; ++b) {
            if ((v & (1u << b)) && kLevel[b] < lv) lv = kLevel[b];
        }
        ++pts[lv];
        if (r.points[i].spray) ++ptsS[lv]; else ++ptsM[lv];
    }
    const bool warnings = pts[1] > 0 || ((p.fastPose & RS_POSE_GEOMETRY_FIRST) && pts[2] > 0);
    const char* verdict = pts[0] > 0 ? "REJECT" : (warnings ? "PASS_WITH_WARNINGS" : "PASS");
    printf("结论: %s  (P0=%d)\n", verdict, pts[0]);
    printf("  按点去重 P0=%d P1=%d P2=%d · 按类型累加 P0=%d P1=%d P2=%d\n",
           pts[0], pts[1], pts[2], acc[0], acc[1], acc[2]);
    printf("  其中喷涂点 P0=%d P1=%d P2=%d · 空移点 P0=%d P1=%d P2=%d\n",
           ptsS[0], ptsS[1], ptsS[2], ptsM[0], ptsM[1], ptsM[2]);
    if (ptsS[0] == 0 && ptsM[0] > 0)
        printf("  注意: P0 全部来自空移段（喷涂位姿本身没问题），改空移路径/站位即可，"
               "不必重铺喷涂轨迹\n");
    printf("  口径: %s\n", reach
               ? "几何 + 运动学（可达/关节/连杆/自碰撞都查）"
               : "仅几何（不查运动学：不解 IK、不查连杆/关节/自碰撞；可达按全部通过计）");
    if (reach) {
        printf("  %d 点 · 可达 %d (%.1f%%) · 倾斜 %d 点 (均值 %.1f° p95 %.1f° 最大 %.1f°)\n", r.count,
               r.reachable, r.count ? 100.0 * r.reachable / r.count : 0.0, r.tiltedPoints, r.tiltMeanDeg,
               r.tiltP95Deg, r.tiltMaxDeg);
    } else {
        // 这里绝不能打"可达 100%"：没解过 IK，那个 100% 只是记账口径
        printf("  %d 点 · 可达 未检查 · 倾斜 %d 点 (均值 %.1f° p95 %.1f° 最大 %.1f°)\n", r.count,
               r.tiltedPoints, r.tiltMeanDeg, r.tiltP95Deg, r.tiltMaxDeg);
    }
    if (std::isfinite(r.minClearanceMm))
        printf("  最小表面距离 %.2fmm · 平滑回退 %d 点 · 喷距偏差 %.6fmm\n", r.minClearanceMm, r.poseReverted,
               r.standoffMaxErrMm);
    else
        printf("  最小表面距离 —（全部点都不可达）· 平滑回退 %d 点\n", r.poseReverted);

    // 枪体 / 连杆分开报：这两类撞车的处置完全不同（枪体撞→改喷距/角度；
    // 连杆撞→改站位或整条轨迹的姿态），混成一个数字现场没法判断。
    {
        char ct[32], cl[32];
        if (std::isfinite(r.minClearanceToolMm)) snprintf(ct, sizeof(ct), "%.2fmm", r.minClearanceToolMm);
        else snprintf(ct, sizeof(ct), "—");
        if (std::isfinite(r.minClearanceLinkMm)) snprintf(cl, sizeof(cl), "%.2fmm", r.minClearanceLinkMm);
        else snprintf(cl, sizeof(cl), "—");
        printf("  枪体最小表面距离 %s · 连杆最小表面距离 %s\n", ct, cl);
    }
    // 最危险连杆段（现场最关心：哪一段连杆几乎蹭到工件）
    if (reach) {
        double worst = 1e300;
        int wk = -1, wj0 = -1, wj1 = -1, wi = -1;
        for (int i = 0; i < r.count; ++i) {
            const RobotSafetyPoint& q = r.points[i];
            if (!std::isfinite(q.clearanceLinkMm)) continue;
            if (q.clearanceLinkMm < worst) { worst = q.clearanceLinkMm; wk = q.linkKind; wj0 = q.linkJ0; wj1 = q.linkJ1; wi = i; }
        }
        if (wi >= 0)
            printf("  连杆/关节最近：%s  %+.2fmm（idx %d）\n", segName(wk, wj0, wj1).c_str(), worst, wi);
    }
    // 进刀侧：这一行数字说明"姿势是被谁定的"——是重力（向上）还是机器人站位。
    {
        int rs = r.azRows > 0 ? r.azRows : 0;
        if (rs > 0)
            printf("  进刀侧：%d 行中 %d 行改用站位侧（其余沿法向上）%s\n", rs, r.azStanceRows,
                   p.azMode == 1 ? "  [已锁定为只向上]" : "");
        else
            printf("  进刀侧：单行轨迹，按站位侧择优\n");
    }
    if (reach && r.baseAuto) printf("  ⚠ 基座位姿为自动假设（未给 -base），可达率与连杆碰撞结论依赖它\n");
    if (r.l0Issues) printf("  ⚠ L0 输入层自检有 %d 项问题（详见 -standoff / 臂展），结论需谨慎\n", r.l0Issues);
    if (r.standoffMedianMm > 0) printf("  反推喷距中位数 %.2fmm（沿枪轴投影）\n", r.standoffMedianMm);
    printf("写出: %s\n", outPath);

    int rc = (pts[0] > 0) ? 1 : 0;
    robot_safety_free(&r);
    return rc;
}
