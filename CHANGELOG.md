# Changelog

All notable changes to this repository are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
Version 0.1.0 was never tagged. It stands for everything before 0.2.0.

## [0.2.0] - 2026-12-23

The whole workflow of `eonRuns` ran to its end once for this version, for all 24
systems with `device: cpu`. Runs on a GPU, the complete case studies and the complete
parameter studies are not part of it. `eonRuns/readme.org` has the details.

### Added

- Static handover for all systems of the Baker set: a band relaxes loosely, then a
  dimer finishes the search alone. `snakemake static_handover` in `eonRuns` makes the
  runs and compares force calls, barriers and saddle points with CI-NEB and OCI-NEB
  in `results/static_handover/summary.csv`.
- `paths.paper_imgs` in `eonRuns/config/general_config.yml`, the directory of the
  figures under the names that the paper uses
- Option `--device` of the two parameter studies with optuna
- `scripts/build_nwchem.sh`, which the task `mknwchem` calls
- Rule `all_analysis`, which the task `analysis` calls
- Task `bayescomp`, which installs the R package that no conda channel has
- Tests of the scripts and of the workflow graphs (`pixi run -e eon test`)
- `CITATION.cff` and the complete text of the license

### Changed

- `eon.device` sets the device of every run. The rules used `cuda` whatever it said,
  so nothing ran without a GPU.
- A plot that cannot be drawn stops the workflow. An empty image took its place
  before.
- The landscapes are computed from the current run. They showed the data in the cache
  of an earlier run when there was one.
- `regen_all_figures.py`, `gen_supplementary.py` and `gen_baker_2d.py` write to
  `eonRuns/imgs/paper` unless told otherwise, and end with an error when a plot fails
- The case study `static_switchover` uses the scripts of the static handover, with the
  same settings and the same start of the dimer as before
- The environments have current parsers and plot tools. rgpycrumbs stays below 1.12,
  which does not rotate the structures of a landscape onto each other when they have
  a cell.

### Removed

- `scripts/parse_static_mmf.py`. `scripts/parse_static_total.py` gives the same values
  and those of the band.

### Fixed

- `snakemake` stopped with a `MissingInputException`, because no rule made the aligned
  end points
- `parse_results.py` and `parse_optbench.py` ended in a `ValueError` with current
  polars, and `parse_optbench.py` found no force calls in the output of current eOn
- A new band removes the iterations of an earlier one. The plots showed both.
- The rules `all_neb_plots` and `minimize_endpoints` asked for files that no rule
  makes
- The plots of the case studies used options that the plot command no longer has
- `brms_reanalysis.R`, `gen_supplementary.py`, `regen_all_figures.py`, two sympy
  scripts and the initial paths of the Baker set named directories of one machine. The
  entries of each `ipath.dat` are relative to `eonRuns` now.
- The rule `archive` failed when no parameter study had been made
- Both parameter studies stopped before they wrote their best parameters and drew
  their figures, because the environments had no scikit-learn
- `regen_plots.nu` makes the directories that it writes to
- The label of `15_hocl` is HCOCl, formyl chloride
- Commands in the readmes that named wrong directories, or a text that eOn no longer
  writes
