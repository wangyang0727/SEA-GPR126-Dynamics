# Input provenance

`manifest.csv` records the filename, origin, supplied name, SHA-256 and byte length of each of 21 inputs. Check the hashes before processing. Tables retain the precision, missing fields and column names of their source records. Stage-specific verdict labels are archival annotations and play no part in the calculations.

## Coordinates

- `6V55.pdb` is the deposited extracellular structure of zebrafish Gpr126/Adgrg6, [PDB 6V55](https://doi.org/10.2210/pdb6V55/pdb). The associated report is [Leon et al., Nature Communications 11, 194 (2020)](https://doi.org/10.1038/s41467-019-14040-1). The crystallographic chain and the computational constructs have different residue coverage.
- `loop_model_01_capped.pdb` through `loop_model_05_capped.pdb` are archived protein coordinate models of the 400–504 fragment with rebuilt residues 473–476 and reference Thr461. The elastic calculations use Cα coordinates of residues 400–504. These files carry neither the production glycan topology nor the solvent. They are insufficient as starting files for a historical replay.

## Project records

- The November 2026 SEA landscape export supplies the 200-bin energy profile, 12-probe joint resamples, block data, 114 umbrella windows, 113 neighbouring overlaps, two-dimensional metadynamics grid, contact slices, short-region time comparison and cumulative estimates. See files starting with 01 to 05, 08, 09, 11 and 12. The primary calculation retains the archive records without imputing missing time blocks.
- The paired preparation and rapid-pulling archive supplies `07_structure_p1ab.csv`, `08b_tica_ab_separation.csv` and `11b_smd_per_trajectory.csv`. The per-centre A and B fractions and mean extensions are the source of Supplementary Table 1. The centred median peak forces are per-trajectory summaries, with ten trajectories per starting model.
- `08b_tica_ab_separation.csv` is retained for provenance. `smd_median_force_extension.csv` provides the median and quartiles in Supplementary Fig. 3h. A pointwise summary of traces is distinct from the per-run peaks in Supplementary Fig. 3g. `history_metrics.csv` supplies an earlier calculation as a cross-check of the periodic and irregular-input examples.

## Digitized experiment

`drg_digitized_2s.csv` was digitized from Fig. 6 in Robert J. Polackwich, Daniel Koch, Ryan McAllister, Herbert M. Geller and Jeffrey S. Urbach, [Traction force and tension fluctuations in growing axons](https://doi.org/10.3389/fncel.2015.00417), Frontiers in Cellular Neuroscience 9, 417 (2015). The published source is licensed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/).

The adaptation digitizes normalized tension, uses 91 samples of the first trace from 0 to 180 s, connects them linearly and maps the range to 2–12 pN as a hypothetical single-receptor force. The normalized curve supplies time dependence. The associated receptor force and all cAMP curves are model outputs. This record is independent of the SEA molecular simulations.

No license for an individual third-party input should be inferred from the availability of the project software.
