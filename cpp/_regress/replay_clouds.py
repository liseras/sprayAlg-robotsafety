
"""复跑 150 mm 行距回归集，检查扫描结果和参考 CSV 是否一致。

python cpp/_regress/replay_clouds.py D:/Code/cloudepoint
可选 --case c152 --case c159 只检查指定案例。默认使用 build_release.bat 的输出。
轨迹差异需要对照工件复核，并不自动表示新算法更差。
"""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile


HERE = Path(__file__).resolve().parent
REPORT = HERE.parents[1] / "outputs/trajectory_review"
DRIVER = HERE.parent / "SprayTrajCore/build_rls/spray_driver.exe"


def read_cloud(root, name):
    disk, _, member = name.partition("!/")
    if member:
        with zipfile.ZipFile(root / disk, metadata_encoding="gbk") as archive:
            return archive.read(member)
    return (root / disk).read_bytes()


def xyz_to_ply(raw):
    rows = []
    for line in io.BytesIO(raw):
        if line.strip() and not line.lstrip().startswith(b"#"):
            rows.append(b" ".join(line.split()[:3]))
    header = (f"ply\nformat ascii 1.0\nelement vertex {len(rows)}\n"
              "property double x\nproperty double y\nproperty double z\nend_header\n")
    return header.encode() + b"\n".join(rows) + b"\n"


def replay(root, driver, case):
    raw = read_cloud(root, case["path"])
    if hashlib.sha256(raw).hexdigest() != case["sha256"]:
        return "输入文件已变化"
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        src = xyz_to_ply(raw) if case["path"].lower().endswith(".xyz") else raw
        (folder / "cloud.ply").write_bytes(src)
        result = subprocess.run(
            [driver, "cloud.ply", "path.csv", "path.ply", *case["args"]],
            cwd=tmp, env={**os.environ, "SPRAYTRAJ_CSV_KIND": "1"},
            capture_output=True, timeout=180,
        )
        log = (result.stdout + result.stderr).decode("utf-8", errors="replace")
        if "工艺行距=150.00mm" not in log:
            return "未确认规划行距"
        expected = case["trajectory_sha256"]
        if not expected:
            if result.returncode == 1 and "失败: " + case["failure"] in log:
                return None
            return "原来未生成的案例发生变化"
        if result.returncode:
            return "轨迹生成失败"
        if hashlib.sha256((folder / "path.csv").read_bytes()).hexdigest() != expected:
            return "导出轨迹发生变化"
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cloud_root", type=Path)
    parser.add_argument("--driver", type=Path, default=DRIVER)
    parser.add_argument("--case", action="append")
    options = parser.parse_args()
    cases = json.loads((REPORT / "回归案例.json").read_text(encoding="utf-8"))
    wanted = set(options.case or cases)
    if wanted - cases.keys():
        parser.error(f"找不到案例 {wanted - cases.keys()}")
    changes = 0
    for key in sorted(wanted):
        try:
            issue = replay(options.cloud_root, options.driver.resolve(), cases[key])
        except (OSError, KeyError, subprocess.TimeoutExpired, zipfile.BadZipFile) as exc:
            issue = str(exc)
        if issue:
            changes += 1
            print(key, cases[key]["path"], issue, flush=True)
    print(f"复跑 {len(wanted)} 个案例，其中 {changes} 个需要复核")
    raise SystemExit(int(changes != 0))


if __name__ == "__main__":
    main()
