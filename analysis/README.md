# Supplementary Software 1

## Equilibrium limits and kinetic tuning of force sensing in a model of GPR126

Run from the package root with [the reproduction driver](../reproduce.py). It runs isolated copies of the original analysis scripts and checks the generated numbers against the R1 reference tables. See the [installation and run guide](../README.md).

The reference environment uses 64-bit CPython 3.12.14. Numerical libraries and plotting versions are pinned in `requirements.txt`. The code sets the major BLAS and OpenMP thread counts to one. All 21 input files are checked against byte lengths and SHA-256 digests. Leave assertions enabled. Use `python -B reproduce.py numbers` to skip figure rendering. Calculations run locally on the CPU after installation. Arial is used where installed, with DejaVu Sans as a fallback. Font substitution and changes in numerical libraries can affect binary hashes.

Under the selected output directory the paper run regenerates the numerical CSV and JSON files in `source_data/`, two LaTeX tables in `sections/`, 16 PDF/SVG pairs in `figures/` and inspection PNGs in `checks/qa/`. The supplied bibliography index is static. The document audit generated it separately. The arithmetic can be repeated without LaTeX. Input origins and limits are recorded in [the input inventory](inputs/ATTRIBUTION.md). See [the data guide](../reference/source_data/README.md) for panel assignments.

| Module | Calculation |
|---|---|
| `common.py` | Input integrity, physical constants, table output |
| `structure.py` and `context.py` | Atom pairs, elastic networks, anchor controls, preparation ordering, Supplementary Table 1 |
| `landscape.py` | Thermal gradients, paired interval statistics, exponential tilts, matched population slopes |
| `window_consistency.py` | Restraint reapplication and necessary moment tests for adjacent windows |
| `kinetics.py` | Analytic and numerical pulses, irregular histories, transport and recovery |
| `joint_tests.py` | Shared-geometry tests, minimax fit and certificate, fixed-baseline response limit, additional probes, noise and saturation |
| `design.py` | End-of-hold response windows and thresholds for the controlled changes and joined slopes |
| `smooth_control.py` | Smooth equilibrium realizations, rates, time courses and independent direct integrations |
| `robust_profile.py` | Minimum energy-correction span, dual bound, attainable weights and linear-programming cross-check |
| `threshold_table.py` | Supplementary Table 2 |
| `validate.py` | Force balance, linear programming, moment and derivative identities, direct pulse integration |
| `art.py`, `main_figures.py`, `supp_figures.py` and `response_figures.py` | Drawing and export of all seven main and nine supplementary figures |

The software reanalyses existing records. It does not launch atomistic simulations. The distributed protein coordinates omit the production glycosidic topology and solvent. New sampling requires independent simulation inputs. The Bell rates, model gain, timing parameters, noise scales and receptor-level waveform assignments are specified numerical examples.
