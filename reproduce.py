"""Reproduce the GPR126 R1 results and run a separate robustness study."""
import argparse
import csv
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from importlib.metadata import version
from pathlib import Path

from repro.compare import check_figures, check_group, require, sha, verify_manifest

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "reference"
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
for key in THREADS:
    os.environ[key] = "1"


def new_output(path):
    """Keep source and reference files read-only and never reuse an old result directory."""
    path = path.resolve()
    if path.is_relative_to(ROOT) and not path.is_relative_to(ROOT / "runs"):
        raise ValueError("Choose a new path under runs/ or outside the package.")
    if path.exists():
        raise ValueError(f"Already exists: {path}. Use a new --out path.")
    path.mkdir(parents=True)
    return path


def execute(args, cwd):
    env = os.environ.copy()
    env.update(PYTHONUTF8="1", MPLBACKEND="Agg", MPLCONFIGDIR=str(cwd / ".matplotlib"))
    subprocess.run([sys.executable, "-B", *map(str, args)], cwd=cwd, env=env, check=True)


def check_paper(out_dir, figures):
    data = check_group(REFERENCE / "source_data", out_dir / "source_data", (".csv", ".json"),
                       exclude=("references.csv",))
    require(data["checked"] == 86, "Expected 76 result CSVs and 10 JSON files")
    tables = check_group(REFERENCE / "sections", out_dir / "sections", (".tex",))
    require(tables["checked"] == 2, "Expected two table bodies")
    details = {"source_data": data, "tables": tables}
    if figures:
        details["figures"] = check_figures(out_dir, ROOT / "docs" / "figure_index.csv")
    return details


def run_paper(output, figures, original=False):
    # Use a fresh copy to keep R1 scripts unchanged and to prove they do not read reference outputs.
    shutil.copytree(ROOT / "analysis", output / "analysis", ignore=shutil.ignore_patterns("__pycache__"))
    if original:
        for module in (ROOT / "repro" / "original_renderers").glob("*.py"):
            shutil.copyfile(module, output / "analysis" / module.name)
    args = ["analysis/run_all.py"]
    if not figures:
        args.append("--numbers-only")
    execute(args, output)
    return check_paper(output, figures)


def run_extension(output):
    ext = ROOT / "independent"
    inputs = output / "inputs"
    inputs.mkdir(parents=True)
    shutil.copyfile(ext / "verify.py", output / "verify.py")
    shutil.copyfile(ext / "manifest.csv", inputs / "manifest.csv")
    with (ext / "manifest.csv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = row["R1_relative_path"]
            src = (ROOT if key.startswith("analysis/") else REFERENCE) / key
            require(src.name == row["file"] and sha(src) == row["sha256"], f"Mismatch: {key}")
            shutil.copyfile(src, inputs / src.name)
    execute(["verify.py"], output)
    data = check_group(ext / "reference", output / "results", (".csv", ".json"))
    require(data["checked"] == 16, "Expected 16 independent check outputs")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("integrity", "demo", "numbers", "paper", "extension", "all"))
    parser.add_argument("--original-art", action="store_true",
                        help="Use the frozen 18 December R1 rendering modules for paper or all")
    parser.add_argument("--out", type=Path, help="New directory under runs/ or outside this package")
    args = parser.parse_args()
    if args.original_art and args.mode not in {"paper", "all"}:
        parser.error("--original-art is available for paper and all only.")
    if not __debug__:
        parser.error("Enable assertions. Omit -O and unset PYTHONOPTIMIZE.")
    if args.mode in {"integrity", "demo"} and args.out:
        parser.error("The integrity and demo commands do not create output directories.")
    start = time.perf_counter()
    count = verify_manifest(ROOT)
    print(f"PASS | {count} files match the distribution manifest.", flush=True)
    if args.mode == "integrity":
        return
    if sys.version_info[:2] != (3, 12):
        print("The reference interpreter is 64-bit Python 3.12.14.", file=sys.stderr)
    if args.mode == "demo":
        from repro.demo import run
        with tempfile.TemporaryDirectory(prefix="gpr126-") as scratch:
            run(shutil.copytree(ROOT / "analysis", Path(scratch) / "analysis"))
        print(f"Demo completed in {time.perf_counter()-start:.2f} s.")
        return
    run_name = args.mode + ("-original" if args.original_art else "")
    out = new_output(args.out or ROOT / "runs" / run_name)
    print(f"Run directory: {out}", flush=True)
    summary = {
        "mode": args.mode, "package_manifest_sha256": sha(ROOT / "MANIFEST.sha256"),
        "python": platform.python_version(), "os": platform.system(), "arch": platform.machine(),
        "dependencies": {n: version(n) for n in ("numpy", "scipy", "pandas", "matplotlib")},
    }
    if args.mode in {"paper", "numbers", "all"}:
        if args.mode != "numbers":
            summary["artwork"] = "original" if args.original_art else "redrawn"
        summary["paper"] = run_paper(out, args.mode != "numbers", args.original_art)
    if args.mode in {"extension", "all"}:
        summary["extension"] = run_extension(out / "independent")
    summary.update(status="PASS", elapsed_s=round(time.perf_counter() - start, 2))
    target = out / "run_summary.json"
    target.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"PASS | {args.mode} in {summary['elapsed_s']} s. Report: {target}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Reproduction failed: {exc}")
