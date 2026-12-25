"""Check ideal box faces, missing end faces, and measured spray support."""

import argparse
import csv
import math
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile


def write_scan(path, sparse_bottom=False):
    rng = random.Random(42)
    points = []

    def wall(axis, position, width, height, missing):
        for u in range(0, width + 1, 4):
            for v in range(0, height + 1, 4):
                if missing(u, v):
                    continue
                p = [0.0, 0.0, 0.0]
                p[axis] = position + rng.uniform(-0.16, 0.16)
                a, b = [i for i in range(3) if i != axis]
                p[a], p[b] = u, v
                points.append(p)

    if sparse_bottom:
        for axis, upper, width in ((0, 360, 280), (1, 280, 360)):
            for position in (0, upper):
                wall(axis, position, width, 240, lambda u, v: False)
        # Floor has a central patch covering about a quarter of the inferred rectangle.
        wall(2, 0, 360, 280, lambda x, y: not (86 <= x <= 274 and 72 <= y <= 208))
    else:
        # Four measured walls of a 360 x 280 x 240 mm box.
        wall(0, 0, 280, 240, lambda y, z: (104 < y < 136 and 96 < z < 128)
             or (y > 228 and 142 < z < 214))
        wall(0, 360, 280, 240, lambda y, z: 84 < y < 172 and 72 < z < 164)
        # Front is under 60% coverage, with a small hole inside the measured strip.
        wall(1, 0, 360, 240, lambda x, z: x > 180 or (44 < x < 76 and 96 < z < 128))
        wall(2, 0, 360, 280, lambda x, y: False)

    with path.open("w", encoding="ascii") as out:
        out.write(f"ply\nformat ascii 1.0\nelement vertex {len(points)}\n"
                  "property float x\nproperty float y\nproperty float z\nend_header\n")
        for x, y, z in points:
            out.write(f"{x:.3f} {y:.3f} {z:.3f}\n")


def read_meshes(directory, name):
    meshes = []
    for path in directory.glob(f"{name}.ply.plane*.ply"):
        with path.open(encoding="ascii") as mesh:
            for line in mesh:
                if line.startswith("element vertex"):
                    vertices = int(line.split()[-1])
                elif line.startswith("element face"):
                    triangles = int(line.split()[-1])
                elif line.strip() == "end_header":
                    break
            coordinates = [tuple(map(float, next(mesh).split())) for _ in range(vertices)]
            faces = [tuple(map(int, next(mesh).split()[1:])) for _ in range(triangles)]
            meshes.append((coordinates, faces))
    return meshes


def covers(meshes, axis, offset, u, v, tolerance=0):
    a, b = [i for i in range(3) if i != axis]

    def side(p, q):
        return (q[a] - p[a]) * (v - p[b]) - (q[b] - p[b]) * (u - p[a])

    for coordinates, faces in meshes:
        if max(abs(p[axis] - offset) for p in coordinates) > 8:
            continue
        for i, j, k in faces:
            p, q, r = coordinates[i], coordinates[j], coordinates[k]
            signs = side(p, q), side(q, r), side(r, p)
            margins = [tolerance * math.hypot(right[a] - left[a], right[b] - left[b])
                       for left, right in ((p, q), (q, r), (r, p))]
            if all(s >= -m for s, m in zip(signs, margins)) or all(
                    s <= m for s, m in zip(signs, margins)):
                return True
    return False


def check_spray_footprint(directory, name, meshes, ideal):
    observed = {0: (0, 360), 1: (0,), 2: (0,)}
    count = 0
    with (directory / f"{name}.csv").open(encoding="ascii", newline="") as traj:
        for point in csv.DictReader(traj):
            if point["spray"] != "1":
                continue
            direction = [float(point[k]) for k in "IJK"]
            landing = [float(point[k]) + 100 * d for k, d in zip("XYZ", direction)]
            axis = max(range(3), key=lambda i: abs(direction[i]))
            offset = min(observed[axis], key=lambda p: abs(landing[axis] - p))
            assert abs(landing[axis] - offset) < 8, "spray directed at an unobserved wall"
            u, v = [landing[i] for i in range(3) if i != axis]
            # The ideal rectangle uses robust common edges. It can trim a few mm
            # of the measured edge that remains usable in the spray footprint.
            tolerance = 8.0 if ideal else 0.2
            assert covers(meshes, axis, offset, u, v, tolerance=tolerance), "spray outside mesh support"
            assert not (axis == 0 and offset == 0 and u > 244 and 158 < v < 198), "spray over notch"
            assert not (axis == 0 and offset == 360 and 100 < u < 156 and 88 < v < 148), (
                "spray over large missing patch"
            )
            assert not (axis == 1 and 52 < u < 68 and 104 < v < 120), "spray over low-coverage hole"
            count += 1
    assert count > 0, "no spray points generated"


def run_case(exe, directory, scan, limit, name):
    log = directory / f"{name}.log"
    with log.open("wb") as output:
        subprocess.run(
            [str(exe), str(scan), f"{name}.csv", f"{name}.ply", "-flat", "20",
             "-fill", str(limit), "-up", "0,0,1", "-row", "60", "-minw", "18"],
            cwd=directory, stdout=output, stderr=subprocess.STDOUT, check=True)
    return log.read_text(encoding="utf-8", errors="replace"), read_meshes(directory, name)


def check(exe, directory):
    scan = directory / "observed.ply"
    write_scan(scan)
    for limit, name in [(0, "unfilled"), (300, "filled")]:
        log, meshes = run_case(exe, directory, scan, limit, name)
        try:
            assert "实测壁 4/6；其余方向留空" in log
            assert covers(meshes, 0, 0, 70, 72), "lost measured left-wall surface"
            assert covers(meshes, 0, 0, 120, 112) == bool(limit), "small-hole completion"
            assert covers(meshes, 0, 0, 254, 178) == bool(limit), "left rectangle is incomplete"
            assert covers(meshes, 0, 360, 128, 118) == bool(limit), "right rectangle is incomplete"
            assert covers(meshes, 1, 0, 110, 74), "lost measured low-coverage wall"
            assert not covers(meshes, 1, 0, 60, 112), "filled a hole on a low-coverage wall"
            assert not covers(meshes, 1, 280, 180, 110), "invented a back wall"
            assert not covers(meshes, 2, 240, 180, 140), "invented a top"
            check_spray_footprint(directory, name, meshes, ideal=bool(limit))
        except AssertionError:
            encoding = sys.stdout.encoding or "utf-8"
            print(log.encode(encoding, "backslashreplace").decode(encoding))
            raise

    scan = directory / "sparse-bottom.ply"
    write_scan(scan, sparse_bottom=True)
    log, meshes = run_case(exe, directory, scan, 300, "bottom")
    try:
        assert "实测壁 5/6；其余方向留空" in log, "bottom was not associated with the box"
        assert covers(meshes, 2, 0, 30, 30), "bottom not completed to the box edges"
        assert not covers(meshes, 2, 240, 180, 140), "invented a top"
        assert len(meshes) == 5 and all(len(verts) == 4 for verts, _ in meshes), "not five rectangles"
        rows = re.findall(r"\[traj\] 面(\d+): 补全面 (\d+) x (\d+) mm", log)
        floor = [face for face, w, h in rows if max(int(w), int(h)) >= 340 and min(int(w), int(h)) >= 260]
        assert floor, "common planner did not receive the full floor rectangle"
        assert any(f"[验收] 面{face} 无实测覆盖" in log for face in floor), "missing floor coverage validation"
        floor_spray = 0
        with (directory / "bottom.csv").open(encoding="ascii", newline="") as traj:
            for point in csv.DictReader(traj):
                if point["spray"] != "1" or abs(float(point["K"])) < 0.95:
                    continue
                x = float(point["X"]) + 100*float(point["I"])
                y = float(point["Y"]) + 100*float(point["J"])
                assert 74<=x<=286 and 60<=y<=220, "spray directed over unmeasured floor"
                floor_spray += 1
        assert floor_spray > 0, "no spray on the measured floor patch"
    except AssertionError:
        encoding = sys.stdout.encoding or "utf-8"
        print(log.encode(encoding, "backslashreplace").decode(encoding))
        raise
    print("Box completion check passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    if args.work_dir:
        args.work_dir.mkdir(parents=True, exist_ok=True)
        check(args.driver.resolve(), Path(tempfile.mkdtemp(prefix="box-", dir=args.work_dir.resolve())))
    else:
        with tempfile.TemporaryDirectory() as work_dir:
            check(args.driver.resolve(), Path(work_dir))
