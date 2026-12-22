# Separate numerical checks of 21 December 2026

Run `python -B reproduce.py extension` from the [distribution root](../README.md). The driver reads the [six-file manifest](manifest.csv) and stages one PMF input and five R1 tables in `runs/extension/independent/inputs/`. The [independent implementation](verify.py) recomputes selected quantities without importing the paper's calculation modules. It uses the same research inputs and assumptions. The word independent refers to the implementation.

The script writes `results/` next to the staged inputs. The driver compares 15 CSV files and one JSON file with the [frozen outputs](reference/). In `all` mode the corresponding location is `runs/all/independent/`. The paper run never reads these calculations to construct figures, thresholds or manuscript tables.

| Outputs | Question |
| --- | --- |
| 01, 02, 10 | How do a constrained equilibrium and a Bell example differ under matched timing? |
| 03–05 | How do detection, admissible ratios and accurate time estimates depend on assumed noise? What happens with zero signal? |
| 06–07 | What can a single probe resolve across a grid of force pairs? |
| 08–09 | Which baseline occupancies and gains admit a threshold crossing? |
| 11 | How closely do the direct integrations and archived values agree? |
| 12–16 | How do design changes, profile variations and a fixed dose affect predictions? Does the optimization reproduce the bound? |

The random-stream check uses seed 20261218 and 200,000 draws. Numerical integration evaluates the model probabilities separately. Small differences between finite-draw and integrated probabilities are expected. These results supplement the original R1 calculations and have their own interpretation. The [earlier review](https://github.com/wangyang0727/SEA-GPR126-Dynamics/tree/37317d57db19bfc1310a478aea3c124cf8eb27fd/GPR126_R1_review_2026-12-21) contains the original review report.
