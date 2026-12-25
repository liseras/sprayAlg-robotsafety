#include <iterator>

#include "../SprayTrajCore/robot_safety.cpp"

namespace {

struct ControllerSample {
    double joints[6];
    V3 position;
    V3 rotationVectorDeg;
};

// 零 TCP 偏置的 cr_kineForward 输出，姿态是旋转向量（度）。
// 来源：SprayVisionSimple 51a9feb，tools/DensoArmKine/SelfTest.cs。
const ControllerSample kSamples[] = {
    {{0, 0, 0, 0, 0, 0}, {4.689199881407022, -263.30029372849015, 1665.9162923226456},
        {89.86652068313323, -0.3943897641927137, 1.0428224207462302}},
    {{10, 0, 0, 0, 0, 0}, {50.33957658375332, -258.4858996200865, 1665.9162923226456},
        {89.6770045704883, 7.4493030367419095, 8.900882095414131}},
    {{0, 10, 0, 0, 0, 0}, {-256.1133354198241, -263.3125034785837, 1643.963689176063},
        {89.53622239526511, -8.24828564415654, 8.885778833188198}},
    {{0, 0, 10, 0, 0, 0}, {-131.9883987389161, -262.6685624615549, 1654.3301299330712},
        {89.48861373634074, -8.237230248077996, 8.894443474978134}},
    {{0, 0, 0, 10, 0, 0}, {-15.694646441170184, -263.0958687006908, 1664.1525779311053},
        {89.43541916413102, -8.243489347120967, 8.88508985469669}},
    {{0, 0, 0, 0, 10, 0}, {23.171779033650548, -261.58645871048344, 1666.2101018532562},
        {89.51746528299145, 7.453431572973401, 8.89054380234757}},
    {{0, 0, 0, 0, 0, 10}, {4.689199881407022, -263.30029372849015, 1665.9162923226456},
        {89.60816726514706, -8.236117037173413, 8.900882095414133}},
    // 未用于拟合的混合姿态。
    {{145.97, 85.05, -5.61, 80.88, 91.89, -126.77}, {1335.0020689767744, -718.322286550578, 277.85570284575374},
        {81.29332349887996, -0.43748853221644923, 90.89024240909367}},
};

struct PositionSample {
    double joints[6];
    V3 position;
};

// 另一组未用于拟合的控制器 XYZ，原始记录保留到 0.001 mm。
// 来源：SprayVisionSimple 51a9feb，src/SprayVisionSimple.Tests/G9GeometryTests.cs。
const PositionSample kPositionSamples[] = {
    {{30, 0, 0, 0, 0, 0}, {135.711, -225.680, 1665.916}},
    {{90, 0, 0, 0, 0, 0}, {263.300, 4.689, 1665.916}},
    {{-60, 0, 0, 0, 0, 0}, {-225.680, -135.711, 1665.916}},
    {{0, 30, 0, 0, 0, 0}, {-746.708, -263.411, 1467.228}},
    {{0, 90, 0, 0, 0, 0}, {-1501.722, -264.133, 169.388}},
    {{0, -30, 0, 0, 0, 0}, {754.762, -263.414, 1462.287}},
    {{0, 0, 30, 0, 0, 0}, {-389.051, -261.607, 1561.552}},
    {{0, 0, 90, 0, 0, 0}, {-784.350, -260.930, 881.124}},
    {{0, 0, 0, 30, 0, 0}, {-54.014, -262.719, 1650.246}},
    {{0, 0, 0, 90, 0, 0}, {-112.800, -262.202, 1548.647}},
    {{0, 0, 0, -30, 0, 0}, {63.362, -263.904, 1650.134}},
    {{0, 0, 0, 0, 30, 0}, {57.858, -248.756, 1666.754}},
    {{0, 0, 0, 0, 90, 0}, {110.624, -156.249, 1667.520}},
    {{0, 0, 0, 0, -30, 0}, {-48.627, -249.308, 1665.053}},
    {{0, 0, 0, 0, 0, 30}, {4.689, -263.300, 1665.916}},
    {{0, 0, 0, 0, 0, 90}, {4.689, -263.300, 1665.916}},
    {{0, 0, 0, 45, 45, 0}, {-25.964, -230.636, 1685.339}},
    {{0, 30, 30, 0, 0, 0}, {-1035.514, -261.819, 1179.976}},
    {{0, 60, -20, 0, 0, 0}, {-1121.859, -264.942, 1128.339}},
    {{30, 45, 0, 0, 0, 0}, {-784.880, -757.464, 1229.640}},
};

double rotationErrorDeg(const M3& expected, const M3& actual) {
    return norm(matToRotvec(m3mul(expected, m3T(actual)))) * kRad;
}

bool checkIk(const V3& target, const M3& rotation, double toolLen, const double* seed,
             const SafetyModel& model = kG9) {
    const IkSol result = ik(target, rotation, toolLen, seed, model);
    if (!result.ok || overLimit(result.theta, model)) return false;
    FkOut check;
    fk(result.theta, toolLen, check, model);
    return norm(target - check.tcp.t) <= kIkValidPosMM &&
        rotationErrorDeg(rotation, check.tcp.R) <= kIkValidRotDeg;
}

}  // namespace

int main() {
    constexpr double toolLen = 453.08;
    double worstPosition = 0.0;
    double worstRotation = 0.0;
    for (const ControllerSample& sample : kSamples) {
        const M3 rotation = rotAxis(sample.rotationVectorDeg, norm(sample.rotationVectorDeg) * kDeg);
        FkOut pose;
        fk(sample.joints, toolLen, pose, kG9);
        worstPosition = std::max(worstPosition, norm(sample.position - pose.flange.t));
        worstRotation = std::max(worstRotation, rotationErrorDeg(rotation, pose.flange.R));
        const V3 tcp = sample.position + rotation.col(2) * toolLen;
        double seed[6];
        for (int i = 0; i < 6; ++i) seed[i] = sample.joints[i] + (i % 2 == 0 ? 2.0 : -2.0);
        if (!checkIk(tcp, rotation, toolLen, seed)) {
            std::fprintf(stderr, "Seeded IK did not recover a controller TCP sample\n");
            return 1;
        }

        const V3 tcp2Offset(8.37327, 416.703, 11.1597);
        const V3 tcp2Rotvec(-90.169, 0.396144, -1.2376);
        const V3 tcp2 = sample.position + m3mul(rotation, tcp2Offset);
        const M3 tcp2Rotation = m3mul(rotation, rotAxis(tcp2Rotvec, norm(tcp2Rotvec) * kDeg));
        fk(sample.joints, RS_G9_TCP2_BARREL_MM, pose, kG9Bent);
        const double neck = norm(pose.gunElbow - pose.flange.t);
        if (norm(tcp2 - pose.tcp.t) > 0.01 ||
            rotationErrorDeg(tcp2Rotation, pose.tcp.R) > 0.001 ||
            neck < 10.0 || neck > 15.0 ||
            !checkIk(tcp2, tcp2Rotation, RS_G9_TCP2_BARREL_MM, seed, kG9Bent)) {
            std::fprintf(stderr, "TCP_2 FK, neck geometry, or seeded IK mismatch\n");
            return 1;
        }
    }
    if (worstPosition > 0.01 || worstRotation > 0.001) return 1;
    for (const PositionSample& sample : kPositionSamples) {
        FkOut pose;
        fk(sample.joints, 0.0, pose, kG9);
        worstPosition = std::max(worstPosition, norm(sample.position - pose.flange.t));
    }
    std::printf("Controller flange FK: max %.6f mm across %zu positions, %.6f deg across %zu rotations\n",
                worstPosition, std::size(kSamples) + std::size(kPositionSamples),
                worstRotation, std::size(kSamples));
    std::printf("Calibrated TCP_2: FK and seeded IK matched across %zu poses\n", std::size(kSamples));
    if (worstPosition > 0.01) return 1;

    const auto& mixed = kSamples[7];
    const M3 rotation = rotAxis(mixed.rotationVectorDeg, norm(mixed.rotationVectorDeg) * kDeg);
    if (!checkIk(mixed.position, rotation, 0.0, nullptr)) {
        std::fprintf(stderr, "Unseeded IK did not recover the independent controller flange\n");
        return 1;
    }

    const double wrapped[6] = {359.9, 32, -52, 18, -60, -110};
    const double seed[6] = {-0.2, 32.2, -52.2, 17.8, -60.2, -110.2};
    FkOut pose;
    fk(wrapped, toolLen, pose, kG9);
    const IkSol periodic = ik(pose.tcp.t, pose.tcp.R, toolLen, seed, kG9);
    if (!periodic.ok || periodic.over || maxJointDelta(periodic.theta, seed) > 1.0) {
        std::fprintf(stderr, "IK changed turns for an equivalent nearby solution\n");
        return 1;
    }
    if (ik(V3(5000, 0, 300), M3::I(), toolLen, nullptr, kG9).ok) {
        std::fprintf(stderr, "IK accepted an out-of-reach target\n");
        return 1;
    }
    return 0;
}
