# Citation, scope and data use

## Cite the software

Wang, Y. (Yang) and Wang, Y. (Yanwei). *SEA-GPR126-Dynamics. Equilibrium limits and kinetic tuning of force sensing in a model of GPR126*. Research software, version 1.0.0 (2026). [GitHub repository](https://github.com/wangyang0727/SEA-GPR126-Dynamics).

For a machine-readable citation see [CITATION.cff](../CITATION.cff). Record the Git commit (`git rev-parse HEAD` from a clone), or the SHA-256 of the downloaded ZIP from the [archive checksums](https://github.com/wangyang0727/SEA-GPR126-Dynamics/blob/main/SHA256SUMS), along with the run command and `run_summary.json`. Cite the article separately when it is available. A software version and a Git commit identify this distribution. Neither is an archival DOI.

## Inputs and scope

The [input inventory](../analysis/inputs/manifest.csv) and [attribution notes](../analysis/inputs/ATTRIBUTION.md) document the 21 records. Cite the original sources when reusing their data.

- The coordinate deposition [PDB 6V55](https://doi.org/10.2210/pdb6V55/pdb) is described by [Leon et al.](https://doi.org/10.1038/s41467-019-14040-1). Refer to the [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies) for the coordinate archive. The five reconstructed fragment models are separate project inputs.
- [Polackwich et al.](https://doi.org/10.3389/fncel.2015.00417), Fig. 6, supplied a normalized axon-tension time course under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [adaptation record](../analysis/inputs/ATTRIBUTION.md) describes digitization and time sampling. The hypothetical force assigned to a receptor is a modelling choice.
- The project tables support reanalysis of the available PMF, bootstrap values, umbrella summaries, contact fractions and rapid pulling. This package includes no production solvent system, complete glycosidic topology, run binaries or frame-level simulation trajectories. The summary data do not establish convergence of unsampled degrees of freedom.
- The paper uses effective two-state rates, a signalling model and illustrative noise. A positive model response or successful numerical inversion does not establish the sensitivity of an experimental assay.

## Rights and maintenance

The [MIT licence](../LICENSE) covers the project software. The uploaded data retain their own terms and attribution. The software licence grants no additional rights in third-party inputs or in the manuscript. The plotting code generates its own artwork. No external gallery pictures, fonts or reference notebooks are bundled.

Please report issues in the [public tracker](https://github.com/wangyang0727/SEA-GPR126-Dynamics/issues) with the version, platform, command, first failing file and relevant error text. Remove private paths and credentials before posting. The package organization follows [Nature's guidance on publishing research code](https://media.nature.com/full/nature-cms/documents/GuidelinesCodePublication.pdf).
