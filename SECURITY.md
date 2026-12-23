# Security Policy

## Reporting a vulnerability

Email the maintainer at [rgoswami@ieee.org](mailto:rgoswami@ieee.org) with a
description, a way to reproduce the problem, the affected version or commit, and
the expected impact. Do not open a public issue for security matters.

## Supported versions

Security fixes land on `main` and ship in the next `vX.Y.Z` tag. Upgrade to the
latest tag before reporting.

## Scope

In scope: the rules in `eonRuns/workflow/` and `case_studies/`, the programs in
`scripts/`, also when they read a configuration or structures from somebody else,
and the versions in `pixi.lock`.

Out of scope: the copies in `subrepos/`, and defects of eOn, NWChem, Snakemake,
the plotting packages and the models, which belong to those projects. A model is
code that runs on your machine, so load only models that you trust.
