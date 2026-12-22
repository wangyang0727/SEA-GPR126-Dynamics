# SEA-GPR126-Dynamics

**Equilibrium limits and kinetic tuning of force sensing in a model of GPR126**  
Yang Wang and Yanwei Wang · Research software 1.0.0 · 22 December 2026

At a fixed receptor tension, how long must a pulse last to raise cAMP by 1 nM? This package connects the archived SEA structures and extension profile to equilibrium bounds, then evaluates how changes in force-dependent switching alter the response window. The R1 prediction at 10 pN shifts from **18.59 to 10.29 s** when both model rates change from half to double speed at fixed equilibrium. The 1 nM contour is a comparison level. The analysis supplies no experimental detection limit.

[Download the self-contained ZIP](https://github.com/wangyang0727/SEA-GPR126-Dynamics/raw/main/SEA-GPR126-Dynamics-1.0.0.zip) · [Archive checksums](https://github.com/wangyang0727/SEA-GPR126-Dynamics/blob/main/SHA256SUMS) · [Figure index](docs/figure_index.csv) · [Citation](CITATION.cff) · [MIT software licence](LICENSE)

## Reproduce the paper

Unzip the software or clone the repository. Open a terminal in the directory containing `reproduce.py`. Install 64-bit CPython 3.12 and create a clean environment.

```sh
python -m venv .venv
```

Activate it with `.venv\Scripts\Activate.ps1` in PowerShell or `. .venv/bin/activate` in a POSIX shell. To avoid activation on Windows, substitute `.venv\Scripts\python.exe` for `python` in the next commands.

```sh
python -B reproduce.py integrity
python -m pip install -r requirements.txt
python -m pip check
python -B reproduce.py demo
python -B reproduce.py paper
```

The demo verifies 21 inputs and prints [six predictions](examples/expected.csv) for the [bundled protocol](examples/protocol.json). At 10 pN and 30 s the Bell example yields **2.425534 nM**. Under the shared-geometry constraint and fixed baseline, the corresponding upper bound is **0.045402 nM**. These two values refer to different model assumptions.

The paper run writes 7 main and 9 supplementary figures in PDF and SVG to `runs/paper/figures/`, previews to `runs/paper/checks/qa/`, results to `runs/paper/source_data/` and two table bodies to `runs/paper/sections/`. Inspect `runs/paper/run_summary.json` for versions and comparison counts. A successful run checks all 86 recalculated result files and both table bodies. Each run needs a fresh output directory. For example, repeat with `python -B reproduce.py paper --out runs/second`.

The reference environment is Windows 11 x86-64 with Python 3.12.14, a Ryzen 7 5800H and 16 GB RAM. Plan for about a minute to install packages on a fast connection, seconds for the demo and a few minutes for a full run. The analysis runs offline on a CPU after installation. It needs no GPU, LaTeX, network account or external simulation engine.

## Choose a calculation

| Command after `python -B reproduce.py` | Output |
| --- | --- |
| `integrity` | Check the [distribution hashes](MANIFEST.sha256) with the Python standard library |
| `demo` | Recalculate the six reference values in a temporary directory |
| `numbers` | Reproduce the R1 numbers and two tables without rendering |
| `paper` | Reproduce R1 with the redrawn figures |
| `paper --original-art` | Repeat the calculations with the four archived R1 rendering modules |
| `extension` | Run the separate [21 December numerical checks](independent/README.md) |
| `all` | Run the paper and the additional checks in separate output directories |

## Read and reuse

- [Reproduction guide](docs/reproduction.md) covers dependencies, timing, comparison rules, tests and new analyses. [Module guide](analysis/README.md) lists each calculation.
- [Figure guide](docs/figures.md) describes what each panel group tests. [Data guide](reference/source_data/README.md) links panels to the archived tables. [Input provenance](analysis/inputs/ATTRIBUTION.md) identifies structures, MD summaries and a digitized axon trace.
- [Citation and data use](docs/data-and-citation.md) distinguishes the software licence from rights in the inputs. [Changelog](CHANGELOG.md) describes version 1.0.0. Report reproducibility problems through [GitHub Issues](https://github.com/wangyang0727/SEA-GPR126-Dynamics/issues).

The 0–20 pN range applies to a model of one receptor. The simulation summaries have their own loading conditions. Reanalysis starts from the archived inputs. Repeating the atomistic sampling would also require full trajectories, run binaries and the complete production topology with its glycosidic linkage. Force-dependent rates, gain and noise in the worked examples remain hypotheses.

## Earlier review packages

The original [two-pulse review](https://github.com/wangyang0727/SEA-GPR126-Dynamics/tree/37317d57db19bfc1310a478aea3c124cf8eb27fd/GPR126_review) and [21 December checks](https://github.com/wangyang0727/SEA-GPR126-Dynamics/tree/37317d57db19bfc1310a478aea3c124cf8eb27fd/GPR126_R1_review_2026-12-21) remain available at their previous paths, including the [Chinese review](https://github.com/wangyang0727/SEA-GPR126-Dynamics/blob/37317d57db19bfc1310a478aea3c124cf8eb27fd/GPR126_R1_review_2026-12-21/output/pdf/GPR126_R1_review_ZH.pdf). Their working files are omitted from the standalone software ZIP.
