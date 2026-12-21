# SEA-GPR126-Dynamics
Calculate the effect of the folding and unfolding of SEA domain of GPR126

## R1 response and pulse checks · 21 December 2026

[Download the complete R1 ZIP](https://github.com/wangyang0727/SEA-GPR126-Dynamics/raw/main/GPR126_R1_review_checks.zip) · [SHA-256](SHA256SUMS) · [Browse the 32 files](GPR126_R1_review_2026-12-21/) · [中文审阅报告](GPR126_R1_review_2026-12-21/output/pdf/GPR126_R1_review_ZH.pdf) · [推导与复算说明](GPR126_R1_review_2026-12-21/复算说明.md)

How does the size of a cAMP response affect the ability to estimate a molecular relaxation time? The [R1 analysis](GPR126_R1_review_2026-12-21/verify.py) compares an illustrative Bell model with an upper bound derived from a tabulated SEA extension profile. It separates the probability of detecting a pulse contrast from the probability of estimating a relaxation time within 20% of its input value. The [noise curves](GPR126_R1_review_2026-12-21/results/03_noise_curves.csv) include a zero-signal control. The molecular rates and area noise are model assumptions.

From a clone, enter `GPR126_R1_review_2026-12-21`. If you downloaded the ZIP, start in the extracted directory containing `verify.py`. In a clean Python 3.12 environment, run

```sh
python -B check_files.py
python -m pip install -r requirements.txt
python -B verify.py
```

The [input manifest](GPR126_R1_review_2026-12-21/inputs/manifest.csv) records six source tables. The [run guide](GPR126_R1_review_2026-12-21/README.md) describes all 16 result files and the optional PDF build. The ZIP and browsable files preserve the original review snapshot, including the publication-status note written before this upload.

## Reproducibility package · 18 December 2026

[Download the complete ZIP](GPR126_review_2026-12-18.zip) · [SHA-256](SHA256SUMS) · [中文复算说明](GPR126_review/README.md) · [Review PDF in Chinese](GPR126_review/output/pdf/GPR126_两版审阅与七图取舍.pdf)

How do SEA unfolding and refolding kinetics change the force and duration required to elicit a given cAMP response? The [kinetics code](GPR126_review/audit_kinetics.py) compares changes in the rate ratio, the rate sum and a continuous piecewise Bell law. The [response windows](GPR126_review/results/windows.csv) use a 1 nM increase above zero-force equilibrium as a reference, with checks at 0.5 and 2 nM. The [pulse-order calculations](GPR126_review/results/pulse_order.csv) test whether reversing the same two loads changes the response.

![Predicted incremental cAMP across force and duration](GPR126_review/figures/windows.png)

### Reproduce the numerical results

Use the extracted ZIP or clone this repository. From either directory containing `GPR126_review`, run the following commands in a clean Python 3.12 environment.

```sh
cd GPR126_review
python -B verify_archive.py
python -m pip install numpy==2.3.5 scipy==1.18.1
python -B audit_kinetics.py --output recheck --project snapshot
python -B compare_runs.py results recheck
```

The integrity check covers 57 files plus a separate manifest. The comparison checks eight CSV tables and the numerical fields in `checks.json` with absolute and relative tolerances of 1e-8. To regenerate figures and the review PDF, see the [full instructions](GPR126_review/README.md) and [dependencies](GPR126_review/requirements.txt).

### Scope and provenance

The 0–20 pN range describes model tension on one receptor. The rates are design scenarios, and the concentration threshold is a comparison convention. The included [structural and simulation inputs](GPR126_review/snapshot/Communications_Physics_20261215/analysis/inputs/ATTRIBUTION.md) support reanalysis of delivered summaries. Replaying atomistic trajectories would require additional production files. Third-party inputs retain their original attribution and licensing terms.

The ZIP preserves the original internal review snapshot byte for byte. Its internal publication-status note describes the time of packaging. The same 58 files are available here for browsing.
