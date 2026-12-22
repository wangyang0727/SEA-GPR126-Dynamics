# Reproduction guide

## Setup and timing

Use the [quick start](../README.md) in a writable copy. The tested configuration is Windows 11, x86-64, CPython 3.12.14, NumPy 2.3.5, SciPy 1.18.1, pandas 3.0.1, and Matplotlib 3.10.9. The four direct dependencies are pinned in [requirements.txt](../requirements.txt). For the exact Windows wheel set, use `python -m pip install -r environment/requirements-win-py312.txt` in a new environment instead. The [full version list](../environment/requirements-win-py312.txt) includes Pillow for checking preview PNGs. Other operating systems may select different numerical libraries and fonts.

On a Ryzen 7 5800H with 16 GB RAM, installation took about 64 s with wheels and a working network connection. The demo took about 1.5 s. The reference calculation took about 36 s for numbers and 37 s for figures. Allow another 10 s for the optional independent calculation. Installation time depends on the connection. These are illustrative timings for one machine. The software uses a non-interactive Matplotlib backend and sets the BLAS and OpenMP thread counts to one. Arial is used where available and DejaVu Sans otherwise.

## Inspect the results

1. Start with `python -B reproduce.py demo`. [protocol.json](../examples/protocol.json) specifies the force, duration, reference threshold, energy support and pulse list. [expected.csv](../examples/expected.csv) records units, source columns and row selections for the six checks. The first two numbers use the same gain and force, with different equilibrium assumptions. The next two test a change of speed at a fixed equilibrium. The last two are signed differences of integrated cAMP, in nM s.
2. Run `python -B reproduce.py paper`. The driver copies [analysis](../analysis/) to an empty working directory. The published result tables stay outside that copy. The analysis verifies the 21 archived inputs, performs the numerical checks, and produces 76 CSV files, 10 JSON files, two LaTeX table bodies, and three image formats for each figure. The static citation index `references.csv` comes from the manuscript audit. No LaTeX compiler is needed here.
3. Read `runs/paper/run_summary.json`. The report identifies the package manifest, actual versions, elapsed time and every file that required a portable numerical comparison. The output names correspond to the [figure index](figure_index.csv). A vertical bar separates multiple filenames within a cell. Index entries identify principal files, with detailed panel descriptions in the [data guide](../reference/source_data/README.md).
4. Run `python -B reproduce.py paper --original-art` for the initial 18 December artwork in `runs/paper-original/`. Only four rendering modules change. The frozen R1 numbers, table validation and input manifests are shared. In `all` mode the [independent verification](../independent/README.md) lives under `runs/all/independent/`. This directory is separate from both the paper figures and the result tables.

## Acceptance criteria

The distribution manifest covers the standalone software payload, excluding the manifest itself. The driver refuses a missing or changed listed file. It also refuses to reuse a result directory. For a repeat, add `--out runs/repeat1` or use a fresh external directory. Never run with `-O` or `PYTHONOPTIMIZE`, which would disable scientific assertions.

- First, output filenames and byte hashes are compared with the frozen [reference](../reference/). A platform-specific byte difference triggers a second comparison.
- CSV headers, dimensions, ordering, text, units and missing-value markers must agree. Numeric cells use `math.isclose` with relative and absolute tolerance 1e-8. JSON keys and types are checked recursively. In `joint_summary.json` four software version strings may differ. The new environment is recorded. Table text must agree after newline normalization.
- For every figure the driver verifies filenames, a minimum file size, PDF signatures, an SVG root and PNG readability. Font substitution and PDF metadata can change the bytes. These checks complement visual inspection.
- In the manuscript calculation, analytical predictions are tested against numerical integrations, moment inequalities, force-balance identities and linear programs in [validate.py](../analysis/validate.py). The independent script adds a separate implementation for selected outputs. Reproducing a calculation does not validate the biological hypotheses or prove equilibration of the archived trajectories.

Run the distribution tests from the package root with `python -B -m unittest discover -s tests -v`. They check the inventories, script-to-figure links, example predictions, output protection and failure cases. Run `python -B reproduce.py all` for the full integration test.

## Randomness and new questions

The paired PMF resamples are precomputed inputs. Retain paired rows when estimating a secant. The landscape checks use seed 8163. The pulse algebra checks use seed 20261215. The R1 noise study uses 200,000 draws with seed 20261218. The [independent check](../independent/README.md) repeats that random stream as a control and also computes probabilities by numerical integration.

For a new hypothesis, start from a completed working copy, for example `runs/paper/analysis/`. Copy that analysis folder to a new directory outside the distribution and edit the copy. Run `python -B analysis/run_all.py` there. Adjust validators and output labels when changing assumptions. Keep the original reference tables, manifests and assessment thresholds for the published comparison. Archive the changed code, its inputs, units, environment and new outputs together under a distinct identifier.

If integrity checks fail after a Git checkout, confirm that the [Git attributes](../.gitattributes) were applied. An editor may have converted line endings. Restore the affected file from the same commit or extract the standalone ZIP afresh. A failed run leaves its partial output for diagnosis. After correcting the problem choose a new output path.
