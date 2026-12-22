"""Small data-driven check of the hold, the structural bound and a pulse contrast."""
from pathlib import Path
import csv
import json
import math
import sys

from repro.compare import require, same_number

ROOT = Path(__file__).resolve().parents[1]


def run(analysis_dir):
    # The two modules share exactly the same equations with the R1 figure pipeline.
    sys.path.insert(0, str(analysis_dir))
    import numpy as np
    from design import factor, pair, response, root_time
    from kinetics import G, H, L, gap, scalar
    from common import I, RT, KT, verified

    require(verified() == 21, "Input count mismatch")
    conditions = json.loads((ROOT / "examples" / "protocol.json").read_text(encoding="utf-8"))
    force, duration = conditions["force_pN"], conditions["duration_s"]
    require(0 < force <= 20 and duration > 0, "Invalid example force or duration")
    require(list(L) == conditions["low"] and list(H) == conditions["high"], "Protocol drift")
    p0 = float(pair(0, "speed", 1)[0])
    tau = float(pair(force, "speed", 1)[1])
    x0, g0 = np.loadtxt(I / "01_pmf_1d.csv", delimiter=",", skiprows=1).T
    lo, hi = conditions["support_nm"]
    x = np.unique(np.r_[lo, x0[(x0 > lo) & (x0 < hi)], 2.0, 8.5, hi])
    weights = (np.diff(x, prepend=x[0]) + np.diff(x, append=x[-1])) / 2
    log_density = np.log(weights) - np.interp(x, x0, g0) / RT

    def distribution(f):
        a = log_density + f * x / KT
        w = np.exp(a - np.max(a))
        return w / w.sum()

    baseline = distribution(0)
    before = np.r_[0.0, np.cumsum(baseline[::-1])[:-1]]
    label = np.clip((p0 - before) / baseline[::-1], 0.0, 1.0)[::-1]
    require(abs(baseline @ label - p0) < 1e-13, "Upper-tail baseline mismatch")
    upper = G * (distribution(force) @ label - p0) * factor(tau, duration)

    def wait(speed):
        p, trial_tau = pair(force, "speed", speed)
        return root_time(trial_tau, G * (p - p0), conditions["target_nM"])

    probe = (force, conditions["probe_s"])
    d0 = scalar([L, H]) - scalar([H, L])
    require(abs(d0 - gap()) < 1e-10, "Pulse propagation and determinant differ")
    result = {
        "bell_30s_nM": response(force, duration, "speed", 1.0),
        "fixed_baseline_upper_30s_nM": upper,
        "wait_at_half_speed_s": wait(0.5),
        "wait_at_double_speed_s": wait(2.0),
        "D0_nM_s": d0,
        "J15_nM_s": scalar([L, H, probe]) - scalar([H, L, probe]) - d0,
    }
    with (ROOT / "examples" / "expected.csv").open(encoding="utf-8", newline="") as f:
        expected = {r["quantity"]: float(r["expected"]) for r in csv.DictReader(f)}
    require(result.keys() == expected.keys(), "Demo result keys differ")
    for key, value in result.items():
        require(math.isfinite(value) and same_number(value, expected[key]),
                f"{key} differs from the reference value")
        print(f"  {key:32s} {value:14.8f}")
    print("PASS | 21 inputs verified, 6 demo quantities reproduced.")
    return result
