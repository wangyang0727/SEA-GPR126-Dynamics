"""Small positive and negative checks. Run from the distribution root."""
import ast
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from repro.compare import check_csv, check_group, same_cell, sha, verify_manifest, walk
from reproduce import new_output, REFERENCE, ROOT


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


class Distribution(unittest.TestCase):
    def test_integrity_and_inventory(self):
        self.assertGreater(verify_manifest(ROOT), 145)
        inventory = {line.split("  ", 1)[1] for line in
                     (ROOT / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines()}
        for directory in ("analysis", "docs", "examples", "reference", "repro", "independent"):
            for f in (ROOT / directory).rglob("*"):
                if f.is_file() and "__pycache__" not in f.parts and f.suffix != ".pyc":
                    self.assertIn(f.relative_to(ROOT).as_posix(), inventory)

    def test_inputs(self):
        table = rows(ROOT / "analysis/inputs/manifest.csv")
        self.assertEqual(len({r["filename"] for r in table}), 21)
        for r in table:
            p = ROOT / "analysis/inputs" / r["filename"]
            self.assertEqual(p.stat().st_size, int(r["bytes"]))
            self.assertEqual(sha(p), r["sha256"])
        ext = rows(ROOT / "independent/manifest.csv")
        self.assertEqual(len(ext), 6)
        for r in ext:
            rel = r["R1_relative_path"]
            f = (ROOT if rel.startswith("analysis/") else REFERENCE) / rel
            self.assertEqual(f.name, r["file"])
            self.assertEqual(f.stat().st_size, int(r["bytes"]))
            self.assertEqual(sha(f), r["sha256"])

    def test_figure_ids_files_and_functions(self):
        index = rows(ROOT / "docs/figure_index.csv")
        self.assertEqual([r["figure"] for r in index],
                         [str(i) for i in range(1, 8)] + [f"S{i}" for i in range(1, 10)])
        self.assertEqual(len({r["file_stem"] for r in index}), 16)
        sources = {"calculation_modules": ROOT / "analysis",
                   "primary_result_files": REFERENCE / "source_data",
                   "direct_inputs": ROOT / "analysis/inputs"}
        for r in index:
            self.assertTrue(r["file_stem"].startswith("Fig" + r["figure"] + "_"))
            for folder in (ROOT / "analysis", ROOT / "repro/original_renderers"):
                tree = ast.parse((folder / r["renderer"]).read_text(encoding="utf-8-sig"))
                self.assertIn(r["function"], {v.name for v in tree.body if isinstance(v, ast.FunctionDef)})
            for key, path in sources.items():
                for f in filter(None, r[key].split("|")):
                    self.assertTrue((path / f).is_file(), (r["figure"], key, f))

    def test_expected_results(self):
        src = REFERENCE / "source_data"
        self.assertEqual(len(list(src.glob("*.csv"))) - int((src / "references.csv").exists()), 76)
        self.assertEqual(len(list(src.glob("*.json"))), 10)
        self.assertEqual(len(list((REFERENCE / "sections").glob("*.tex"))), 2)
        self.assertEqual(len(list((ROOT / "independent/reference").glob("*.csv"))), 15)
        checks = json.loads((ROOT / "independent/reference/11_checks.json").read_text(encoding="utf-8"))
        self.assertEqual(checks["source_sha256_checked"], 6)
        self.assertLess(checks["max_30s_vs_R1_nM"], 1e-8)

    def test_six_demo_predictions(self):
        proc = subprocess.run([sys.executable, "-B", "reproduce.py", "demo"], cwd=ROOT, text=True,
                              capture_output=True)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("6 demo quantities reproduced", proc.stdout)
        for record in rows(ROOT / "examples/expected.csv"):
            self.assertIn(record["quantity"], proc.stdout)
            self.assertIn(record["column"], rows(REFERENCE / "source_data" / record["reference_table"])[0])


class ErrorDetection(unittest.TestCase):
    def test_protect_existing_and_source_directories(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "output"
            self.assertEqual(new_output(dest), dest.resolve())
            with self.assertRaises(ValueError):
                new_output(dest)
        with self.assertRaises(ValueError):
            new_output(ROOT / "reference")
        with self.assertRaises(ValueError):
            new_output(ROOT / "runs" / ".." / "analysis")

    def test_manifest_detects_corruption_and_unsafe_entries(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            record = root / "result.csv"
            record.write_bytes(b"example")
            manifest = root / "MANIFEST.sha256"
            manifest.write_text(sha(record) + "  result.csv\n", encoding="utf-8")
            record.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "Missing or changed"):
                verify_manifest(root)
            manifest.write_text(sha(record) + "  ../outside.csv\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Unsafe"):
                verify_manifest(root)

    def test_numeric_tolerance_and_types(self):
        self.assertTrue(same_cell("1.0000000001", "1"))
        self.assertFalse(same_cell("1.0001", "1"))
        self.assertFalse(same_cell("1", "NaN"))
        self.assertFalse(same_cell("inf", "0"))
        self.assertFalse(same_cell("", "0"))
        walk({"a": [1, 2]}, {"a": [1.0, 2]})
        for bad in ({"a": [1, 2, 0]}, {"a": [True, 2]}, {"a": [1, 2.2]}, {"b": [1, 2]}):
            with self.assertRaises(ValueError):
                walk({"a": [1, 2]}, bad)

    def test_csv_comparisons(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp) / "a", Path(tmp) / "b"
            a.mkdir()
            b.mkdir()
            src, out = a / "x.csv", b / "x.csv"
            src.write_bytes(b"t,c\n1,2\n2,3\n")
            for bad in (b"t,c\n1,2\n", b"c,t\n1,2\n2,3\n", b"t,c\n1,2\n2,3.1\n",
                        b"t,c\n1,2\n2,3,4\n", b"t,c\n1,2\n2,NaN\n"):
                out.write_bytes(bad)
                with self.assertRaises(ValueError):
                    check_csv(src, out)
            out.write_bytes(b"t,c\r\n1,2\r\n2,3.0\r\n")
            self.assertEqual(check_group(a, b, (".csv",))["passed_portable_comparison"], ["x.csv"])
            (b / "unwanted.csv").write_bytes(b"another output")
            with self.assertRaises(ValueError):
                check_group(a, b, (".csv",))


if __name__ == "__main__":
    unittest.main()
