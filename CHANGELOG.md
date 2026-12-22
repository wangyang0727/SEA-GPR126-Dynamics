# Changelog

## 1.0.0 · 22 December 2026

First consolidated software package for the Communications Physics R1 manuscript. The version identifies the software, independently of the publication status of the paper.

- The driver verifies the 21 inputs, reproduces the paper in a fresh directory, and compares computed tables with the R1 source data.
- The revised rendering modules export seven main and nine supplementary plates. Use `--original-art` to run the four archived R1 plotting modules on the same values. The thirteen calculation and orchestration modules are unchanged.
- The independent 21 December verification uses its own input inventory and output directory. Its control analyses remain separate from the R1 figures.
- The distribution includes a minimal example, regression tests, figure-to-file index, tested versions, input provenance and citation metadata.

The repository retains both historical review packages, their ZIPs and their original links. The small standalone software ZIP omits those duplicate snapshots.
