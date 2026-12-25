"""用导出的喷涂落点验证平面行距。先构建 Release 版 spray_driver.exe。"""

import csv
import math
import os
import subprocess
import tempfile
import unittest
from pathlib import Path


DRIVER = Path(__file__).resolve().parents[1] / "SprayTrajCore/build_rls/spray_driver.exe"


class RowSpacingTest(unittest.TestCase):
    def test_notch_keeps_both_sides_without_repeated_crossings(self):
        # 下缘弧形缺口切断一行。旧版反复横穿，总行程约 2340 mm。
        with tempfile.TemporaryDirectory() as tmp:
            points = [(x, y) for x in range(-270, 271, 3) for y in range(0, 412, 3)
                      if y > 160 * (1 - (x / 270) ** 2)]
            with (Path(tmp) / "notch.ply").open("w", encoding="ascii") as out:
                out.write(f"ply\nformat ascii 1.0\nelement vertex {len(points)}\n"
                          "property float x\nproperty float y\nproperty float z\nend_header\n")
                out.writelines(f"{x} {y} 0\n" for x, y in points)
            subprocess.run(
                [DRIVER, "notch.ply", "t.csv", "t.ply", "-up", "0,0,1",
                 "-row", "150", "-fanw", "150", "-so", "150", "-sdist", "150",
                 "-pt", "4", "-turnfactor", "0", "-minw", "18", "-gc", "20", "-xface", "400"],
                cwd=tmp, check=True, capture_output=True, timeout=60,
                env={**os.environ, "SPRAYTRAJ_CSV_KIND": "1"},
            )
            with (Path(tmp) / "t.csv").open(encoding="utf-8-sig") as src:
                rows = list(csv.DictReader(src))
            path = [tuple(float(r[k]) for k in "XYZ") for r in rows]
            # 关枪的段也计入，防止只把多余的开枪连接换成空移。
            self.assertLess(sum(math.dist(a, b) for a, b in zip(path, path[1:])), 1900)
            hits = [tuple(float(r[k]) + 150 * float(r[u]) for k, u in zip("XYZ", "IJK"))
                    for r in rows if r["spray"] == "1" and r["kind"] == "0"]
            for target in [(-260, 35, 0), (260, 35, 0), (0, 170, 0),
                           (-260, 400, 0), (260, 400, 0)]:
                self.assertLessEqual(min(math.dist(p, target) for p in hits), 75)

    def test_tail_follows_actual_conveyor_endpoint(self):
        # 新几何在确定整条轨迹的执行方向后才重采样尾段。用真实 DLL 入口覆盖两个方向。
        with tempfile.TemporaryDirectory() as tmp:
            self.write_panel(tmp)
            for dy in (1, -1):
                with self.subTest(conveyor_y=dy):
                    paths = []
                    for tail in (0, 1):
                        subprocess.run(
                            [DRIVER, "flat.ply", "t.csv", "t.ply", "-planonce", "4",
                             "-up", "0,0,-1", "-geom", "1", "-tail", str(tail),
                             "-conveyor", f"0,{dy},0", "-plantilt", "0",
                             "-row", "150", "-pt", "20", "-so", "150", "-gc", "20",
                             "-fanw", "150", "-sdist", "150", "-cround", "3",
                             "-cgain", "0.7", "-cfall", "80", "-cstep", "0.5", "-turnfactor", "0"],
                            cwd=tmp, check=True, capture_output=True, timeout=120,
                        )
                        with (Path(tmp) / "t.csv").open(encoding="utf-8-sig") as src:
                            paths.append([tuple(float(r[k]) for k in "XYZ") for r in csv.DictReader(src)])
                    plain, decel = paths
                    self.assertGreater((decel[0][1] - decel[-1][1]) * dy, 0)
                    self.assertEqual(plain[:10], decel[:10])
                    self.assertEqual(plain[-1], decel[-1])
                    lengths = [math.dist(a, b) for a, b in zip(decel[-10:], decel[-9:])]
                    self.assertEqual(len(lengths), 9)
                    self.assertTrue(all(a > b for a, b in zip(lengths, lengths[1:])))
                    self.assertAlmostEqual(lengths[0] / 3, lengths[-1], delta=0.01)

    @staticmethod
    def write_panel(tmp):
        # 500 mm 宽度无法被行距整除，能检测到按面宽重新均分的问题。
        with (Path(tmp) / "flat.ply").open("w", encoding="ascii") as out:
            out.write("ply\nformat ascii 1.0\nelement vertex 20301\n"
                      "property float x\nproperty float y\nproperty float z\nend_header\n")
            for x in range(0, 1001, 5):
                for y in range(0, 501, 5):
                    out.write(f"{x} {y} 0\n")

    def test_centered_pitch_independent_of_fan(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.write_panel(tmp)
            for pitch, fan in [(150, 150), (150, 60), (150, 180), (90, 60)]:
                with self.subTest(pitch=pitch, fan=fan):
                    subprocess.run(
                        [DRIVER, "flat.ply", "t.csv", "t.ply", "-up", "0,0,1",
                         "-row", str(pitch), "-fanw", str(fan), "-so", "150"],
                        cwd=tmp, check=True, capture_output=True, timeout=60,
                        env={**os.environ, "SPRAYTRAJ_CSV_KIND": "1"},
                    )
                    # 只看板中央的开枪直线段，避开两端的折返弧。
                    with (Path(tmp) / "t.csv").open(encoding="utf-8-sig") as src:
                        centers = {
                            round(float(r["Y"]) + 150 * float(r["J"]), 2)
                            for r in csv.DictReader(src)
                            if r["spray"] == "1" and r["kind"] == "0"
                            and abs(float(r["X"]) + 150 * float(r["I"]) - 500) < 200
                        }
                    margin = (500 % pitch) / 2
                    self.assertEqual(sorted(centers),
                                     [margin + i * pitch for i in range(500 // pitch + 1)])


if __name__ == "__main__":
    unittest.main()
