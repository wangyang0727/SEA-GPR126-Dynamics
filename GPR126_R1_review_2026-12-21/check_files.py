"""Check the supplied SHA-256 inventory. No third-party packages required."""
from pathlib import Path
import hashlib

root = Path(__file__).resolve().parent
entries = (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
for line in entries:
    expected, relative = line.split("  ", 1)
    path = (root / relative).resolve()
    if root not in path.parents:
        raise ValueError(relative)
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit("Missing or changed file: " + relative)
print("Verified SHA-256 for", len(entries), "files.")
