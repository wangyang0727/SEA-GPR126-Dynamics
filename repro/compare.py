"""Compare scientific outputs without requiring identical platform-specific bytes."""
import csv
import hashlib
import json
import math
from itertools import zip_longest
from pathlib import Path

ABS_TOL = 1e-8
REL_TOL = 1e-8
ENV_KEYS = {"python", "scipy", "numpy", "pandas"}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def same_number(a, b):
    return math.isclose(a, b, abs_tol=ABS_TOL, rel_tol=REL_TOL)


def same_cell(a, b):
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    return math.isfinite(x) and math.isfinite(y) and same_number(x, y)


def check_csv(reference, generated):
    """Keep order, spelling, header, shape and missing values. Compare numbers as floats."""
    with reference.open(encoding="utf-8-sig", newline="") as a, \
            generated.open(encoding="utf-8-sig", newline="") as b:
        left, right = csv.reader(a), csv.reader(b)
        header = next(left)
        require(header == next(right, None), f"{reference.name}: different header")
        for idx, (x, y) in enumerate(zip_longest(left, right), 2):
            require(x is not None and y is not None, f"{reference.name}: row count at {idx}")
            require(len(x) == len(y) == len(header), f"{reference.name}: fields at {idx}")
            for i, (a1, b1) in enumerate(zip(x, y)):
                if not same_cell(a1, b1):
                    raise ValueError(f"{reference.name}:{idx} {header[i]} expected {a1!r}, got {b1!r}")


def walk(a, b, path=""):
    if isinstance(a, dict):
        require(isinstance(b, dict) and a.keys() == b.keys(), f"{path}: keys differ")
        for k, v in a.items():
            walk(v, b[k], path + "/" + k)
    elif isinstance(a, list):
        require(isinstance(b, list) and len(a) == len(b), f"{path}: list length")
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}/{i}")
    elif type(a) in (int, float):
        require(type(b) in (int, float) and same_number(a, b),
                f"{path}: expected {a!r}, got {b!r}")
    else:
        require(type(a) is type(b) and a == b, f"{path}: expected {a!r}, got {b!r}")


def compare_file(ref, gen):
    if ref.suffix == ".csv":
        check_csv(ref, gen)
    elif ref.suffix == ".json":
        a, b = [json.loads(p.read_text(encoding="utf-8")) for p in (ref, gen)]
        if ref.name == "joint_summary.json":
            for key in ENV_KEYS:
                require(key in b and isinstance(b[key], str), f"Missing environment key {key}")
                a.pop(key)
                b.pop(key)
        walk(a, b, ref.name)
    else:
        require(ref.read_text(encoding="utf-8") == gen.read_text(encoding="utf-8"),
                f"{ref.name}: text differs")


def check_group(reference, output, suffixes, exclude=()):
    """Check the complete expected file set. Reject a run with missing or extra tables."""
    def collect(folder):
        return {f.name for f in folder.iterdir()
                if f.is_file() and f.suffix in suffixes and f.name not in exclude}
    expected, actual = collect(reference), collect(output)
    require(expected and expected == actual,
            f"{reference.name}: missing {sorted(expected-actual)}, extra {sorted(actual-expected)}")
    changed = []
    for name in sorted(expected):
        ref, gen = reference / name, output / name
        if sha(ref) != sha(gen):
            compare_file(ref, gen)
            changed.append(name)
    return {"checked": len(expected), "identical_bytes": len(expected)-len(changed),
            "passed_portable_comparison": changed}


def check_figures(directory, list_file):
    """Confirm every requested figure has a PDF, SVG and inspection PNG."""
    from xml.etree import ElementTree as ET
    from PIL import Image
    with list_file.open(encoding="utf-8", newline="") as f:
        stems = {r["file_stem"] for r in csv.DictReader(f)}
    require(len(stems) == 16, "Invalid figure index")
    for subdir, ext in [("figures", "pdf"), ("figures", "svg"), ("checks/qa", "png")]:
        folder = directory / subdir
        found = {f.stem for f in folder.glob("Fig*." + ext)}
        require(found == stems, f"{ext}: differing stems {sorted(found ^ stems)}")
        for stem in sorted(stems):
            path = folder / (stem + "." + ext)
            require(path.stat().st_size > 2500, f"Truncated {path.name}")
            if ext == "pdf":
                data = path.read_bytes()
                require(data.startswith(b"%PDF-") and data.rstrip().endswith(b"%%EOF"),
                        f"Invalid PDF {stem}")
            elif ext == "svg":
                require(ET.parse(path).getroot().tag.endswith("}svg"), f"Invalid SVG {stem}")
            else:
                with Image.open(path) as im:
                    im.verify()
    return {"main": 7, "supplementary": 9, "formats": ["PDF", "SVG", "PNG"]}


def verify_manifest(root):
    lines = (root / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines()
    seen = set()
    for line in lines:
        expected, key = line.split("  ", 1)
        path = (root / key).resolve()
        require(root.resolve() in path.parents and key not in seen, f"Unsafe or duplicate {key}")
        require(path.is_file() and sha(path) == expected, "Missing or changed file: " + key)
        seen.add(key)
    required = {"analysis/run_all.py", "analysis/inputs/manifest.csv", "reproduce.py",
                "reference/source_data/F7_traces.csv", "independent/verify.py", "LICENSE"}
    require(required <= seen, "Incomplete package manifest")
    return len(seen)
