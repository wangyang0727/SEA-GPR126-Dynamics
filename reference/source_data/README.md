# Supplementary Data 1

## Equilibrium limits and kinetic tuning of force sensing in a model of GPR126

The tables in this directory give the reported numerical results. The archived inputs at the package root in `analysis/inputs/` are identified by [origin and use](../../analysis/inputs/ATTRIBUTION.md) and [SHA-256](../../analysis/inputs/manifest.csv). File stems below take the suffix `.csv` unless otherwise indicated. A star denotes a family of files.

The 24 preparation trajectories (one folded A and one low-contact B start per centre), the 114 umbrella-window inventory and the 30 rapid pulls are distinct sets of summaries. The 35 cross-range comparisons reuse 12 trajectories. No individual trajectory frames or production binaries are included. Original numerical precision, missing entries, and labels are retained in the input tables. Two rounded means can give a different last digit from the reported difference.

## Main figures

| Panels | Source data and interpretation |
|---|---|
| 1a–d | Panel a is a model diagram. `F1_F6_windows` and `F1_F5_F6_thresholds` supply hold maps and threshold cuts. Use the central setting for the reference. The input is receptor tension in pN, the output excess cAMP in nM at the end of a hold. |
| 2a–d | `F2_ectodomain_trace`, `F2_ca_coordinates`, `F2_contact_atoms`, `F2_backbone_screen` and `F2_perturbation`. The reference is loop model 1. The panel comparing stiffness changes uses factor 2, three cutoffs and five reconstructions. |
| 2e–i | `F2_pair_means`, `F2_cross_band`, `S2_deletion_bounds` and `S2_minimax`. Q, fb and fa denote native-contact, β and α fractions. Positions are mean projected extensions. The deletion test removes both preparations at each centre. |
| 3a,b | `F3_profile` and `F3_paired_secants` from inputs `01_pmf_1d` and `02_pmf_bootstrap_200`. The blue line is the magnitude of the smoothed gradient. Each vertical bar gives one sample standard deviation of an absolute interval secant from 200 paired realizations at the same two probes. |
| 3c–f | Input `04_window_table`, `S4_restrained_means`, `joint_15_density` and `S4_moment_check`. Window counts are reported values. Reapplying the harmonic bias checks the proposed profile. The adjacent-pair test uses reported moments and does not require a PMF. |
| 4a–d | `F4_tilt`, `F4_midpoint_density`, `F4_spacing` and `S5_occupancy_bound`. The reference partition is 0.5, 2.0, 8.5 and 10.5 nm. The tilt force F is conjugate to the simulated axial coordinate. |
| 4e,f | `joint_01_local` and `joint_10_fixed_baseline_window`. The comparison stipulates the same ensemble and force coordinate for the candidate rates and the tabulated profile. Panel f uses the optimal label at a prescribed zero-force occupancy of 1/501. |
| 5a–f | `F5_F6_curves`, `F5_kinetic_slices`, `F5_F6_time_contours` and `F1_F5_F6_thresholds`. The ratio family varies equilibrium occupancy at fixed rate sum. The speed family multiplies both rates at fixed ratio. |
| 6a–h | `F5_F6_curves`, `F1_F6_windows`, `F5_F6_time_contours` and `F1_F5_F6_thresholds`. The eps family has a common forward rate at both endpoints. A missing time coordinate can indicate an unreachable level. The plotted panels also have finite axis limits. |
| 7a–f | `F7_rate_clocks`, `F7_traces`, `F7_force_contrasts` and `signaling_summary.json`. Areas use all recovery, including the analytical tail. |
| 7g–i | `F7_duration_probe`, `joint_07_full_area` and `joint_09_noise`. One pair of no-probe controls is shared across probe durations. The successful fraction uses all noise trials as the denominator. |

## Supplementary figures, tables and additional calculations

| Item | Sources |
|---|---|
| S1 | `F2_cross_strand_response`, `F2_elastic_sensitivity`, `F2_anchor_interface` and `S1_*`. Structural controls also use `F2_response_edges`, `F2_rung_distances` and `F2_flanking_contacts`. |
| S2 and Table 1 | `F2_pair_means`, `F2_cross_band`, `F2_interpolation` and `S2_*`. Additional single-preparation order checks are in `joint_05_preparation`. |
| S3 | `F3_*`, `S3_block_differences`, inputs `05_overlap_adjacent`, `12_three_batch_verdict`, `09_q_profiles`, `11b_smd_per_trajectory` and `smd_median_force_extension`. The median of individual maxima differs from the maximum of the pointwise median. |
| S4 | `S4_restrained_means` and `S4_moment_check`. `joint_06_*` repeats the principal checks. |
| S5 | `F4_tilt` and `S5_*`. These include changes to the partition, support and numerical quadrature. |
| S6 and Table 2 | `S6_bell_controls` and `S6_hold_maps` start fully folded. Table 2 uses zero-force equilibrium and `F1_F5_F6_thresholds`. The three thresholds are 0.5, 1 and 2 nM. |
| S7 | `S7_*` and `drg_digitized_2s`. A published normalized tension trace is mapped to a hypothetical receptor input. The transport calculation is illustrative. |
| S8 | `joint_01_*` through `joint_04_*`, `joint_10_*`, `joint_11_*`, `joint_14_*` and `S8_smooth_*`. The translated distributions and smooth laws are constructed equilibrium examples. `S8_profile_sensitivity_threshold` and `S8_profile_witness` give primal and dual certificates for the minimum correction span. The span is a deterministic distance to compatibility. |
| S9 | `joint_08_extra_probe`, `joint_09_noise` and `joint_13_saturating_readout`. The imposed Gaussian errors and saturation scenarios are hypothetical. |

`joint_02_finite` uses total variation. `joint_04_grid_labels` defines one label reused at every tested force. `joint_12_design_windows` independently checks the main design thresholds. `validation_pulses` and `verification.json` document the pulse and other numerical checks. `*_summary.json` and `profile_robustness.json` contain summary statistics. `references.csv` maps each document's citation numbers to titles and DOIs. Numbering restarts in the supplement.

## Units and conditions

Time is in seconds for signalling and ns for the archived molecular trajectories. PMF energy is in kJ/mol. Divide its signed derivative by RT at 310 K for the gradient in thermal units per nm. For a gradient in kJ mol⁻¹ nm⁻¹ the corresponding holding force is G′/0.602214076 pN. The thermodynamic mean force has the opposite sign. A tilt crossover, a gradient and a moving-spring maximum are distinct quantities. The 0–20 pN model range applies to receptor tension and does not truncate the molecular simulations. The illustrative Bell rates do not constitute a native SEA calibration.
