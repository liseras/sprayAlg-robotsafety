# -*- coding: utf-8 -*-
"""对拍：安全层 kG9 模型 vs DensoArmKine 更新后的 CGXiLibrary.cs（纯 Python）。"""
import math


def identity():
    return [[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]]


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def matvec(A, v):
    return [sum(A[i][k] * v[k] for k in range(3)) for i in range(3)]


def transpose(A):
    return [[A[j][i] for j in range(3)] for i in range(3)]


def rotvec_to_R(v):
    th = math.sqrt(sum(x * x for x in v))
    if th == 0:
        return identity()
    k = [x / th for x in v]
    K = [[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]]
    KK = matmul(K, K)
    s, c = math.sin(th * math.pi / 180), 1 - math.cos(th * math.pi / 180)
    return [[(1.0 if i == j else 0.0) + s * K[i][j] + c * KK[i][j] for j in range(3)] for i in range(3)]


def Rz(a):
    a = math.radians(a)
    c, s = math.cos(a), math.sin(a)
    return [[c, -s, 0], [s, c, 0], [0, 0, 1]]


def Ry(a):
    a = math.radians(a)
    c, s = math.cos(a), math.sin(a)
    return [[c, 0, s], [0, 1, 0], [-s, 0, c]]


def Rx(a):
    a = math.radians(a)
    c, s = math.cos(a), math.sin(a)
    return [[1, 0, 0], [0, c, -s], [0, s, c]]


def rot_angle_deg(R1, R2):
    tr = sum(sum(R1[i][k] * R2[i][k] for k in range(3)) for i in range(3))  # trace(R1 R2^T)
    return math.degrees(math.acos(max(-1.0, min(1.0, (tr - 1) / 2))))


def pose(R, t):
    return [list(R[i]) + [t[i]] for i in range(3)]


def mul4(A, B):
    C = []
    for i in range(3):
        row = []
        for j in range(4):
            v = sum(A[i][k] * B[k][j] for k in range(3))
            row.append(v + (A[i][3] if j == 3 else 0))
        C.append(row)
    return C


# ================= 数据 =================
safety = [  # 安全层 kG9Joints，控制器基座系 (ox, oy, oz, ax, ay, az)
    ("J1", 0.0, 0.0, 164.3, 0.0, 0.0, 1.0),
    ("J2", -0.252347291, -176.599945368, 0.098225626, 0.0, -0.999999845, 0.000556187),
    ("J3", 3.880156627, 135.983700313, 714.203250093, -0.004772783, -0.999987028, 0.001778794),
    ("J4", 3.195743623, -0.051830059, 669.766554185, -0.010092891, -0.999948787, 0.000746935),
    ("J5", -2.661815306, -116.134773783, 115.997786577, -0.015971378, 0.000828730, 0.999872106),
    ("J6", 0.527462228, -106.497444832, 1.550475842, 0.007188442, -0.999971417, 0.002343288),
]
dnso_cad = [  # DensoArmKine CGXiLibrary.cs，CAD 系
    ("J1", 0.0, 0.0, 164.3, 0.0, 0.0, 1.0),
    ("J2", 176.599945368, -0.252347291, 0.098225626, 0.999999845, 0.0, 0.000556187),
    ("J3", -135.983700313, 3.880156627, 714.203250093, 0.999987028, -0.004772783, 0.001778794),
    ("J4", 0.051830059, 3.195743623, 669.766554185, 0.999948787, -0.010092891, 0.000746935),
    ("J5", 116.134773783, -2.661815306, 115.997786577, -0.000828730, -0.015971378, 0.999872106),
    ("J6", 106.497444832, 0.527462228, 1.550475842, 0.999971417, 0.007188442, 0.002343288),
]

# ================= 1. 关节对拍 =================
# CAD = 控制器系 (x,y,z) -> (-y, x, z)，故 控制器 = (y_cad, -x_cad, z_cad)
maxerr = 0.0
for (n1, *v1), (n2, *v2) in zip(dnso_cad, safety):
    conv = (v1[1], -v1[0], v1[2], v1[4], -v1[3], v1[5])
    err = max(abs(a - b) for a, b in zip(conv, v2))
    maxerr = max(maxerr, err)
    print("%s: max|d| = %.9f" % (n1, err))
print("joints max err:", maxerr)

# ================= 2. 法兰安装旋转对拍 =================
R_ctrl = rotvec_to_R([89.86652068313323, -0.3943897641927137, 1.0428224207462302])
# DensoArmKine FlangeMount.RotDeg = {Z, Y, X} 度（旧值 {90,0,90} 即 Rz90·Rx90）
R_cad = matmul(Rz(89.865722239488), matmul(Ry(-0.914764835353), Rx(90.414015826975)))
M = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]  # 控制器 -> CAD
R_cad_from_ctrl = matmul(matmul(M, R_ctrl), transpose(M))
print("flange mount rotation diff (deg): %.6f" % rot_angle_deg(R_cad, R_cad_from_ctrl))

# ================= 3. TCP_2 对拍 =================
tip_want = [8.37327, 416.703, 11.1597]
Rtcp_want = rotvec_to_R([-90.169, 0.396144, -1.2376])

ox, oy = 0.805182347581, -0.015501242102
twist, bend, roll = -91.040442928288, 90.167537890900, 89.462994688848
neck, L = 12.378425900851, 416.789

Tcp = mul4(mul4(mul4(mul4(pose(Rz(twist), [ox, oy, 0.0]),
                          pose(identity(), [0.0, 0.0, neck])),
                     pose(Ry(-bend), [0.0, 0.0, 0.0])),
               pose(Rz(roll), [0.0, 0.0, 0.0])),
          pose(identity(), [0.0, 0.0, L]))
pdiff = math.sqrt(sum((Tcp[i][3] - tip_want[i]) ** 2 for i in range(3)))
print("TCP position diff (mm): %.6f" % pdiff)
print("TCP rotation diff (deg): %.6f" % rot_angle_deg([Tcp[i][:3] for i in range(3)], Rtcp_want))

fold_7 = [mul4(pose(Rz(twist), [ox, oy, 0.0]), pose(identity(), [0.0, 0.0, neck]))[i][3] for i in range(3)]
fold_safety = [tip_want[i] - matvec(Rtcp_want, [0, 0, 1])[i] * L for i in range(3)]
print("fold point 7-param:", ["%.4f" % x for x in fold_7])
print("fold point safety :", ["%.4f" % x for x in fold_safety])
print("fold diff (mm): %.4f" % math.sqrt(sum((a - b) ** 2 for a, b in zip(fold_7, fold_safety))))
