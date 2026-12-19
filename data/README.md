# Data

`processed/features_all.tsv` is the analysis table used by the benchmark: 918 target-indication pairs with the Phase II -> III outcome (`y`) and all public feature blocks.

It was built from public sources:

- Minikel et al. 2024 genetic-support release: https://github.com/ericminikel/genetic_support (cohort, Open Targets Genetics, OMIM, Genebass and PICCOLO evidence).
- Open Targets Platform release 26.12 (target constraint, target class / tractability, genetic associations by data source).
- STRING v12.0 human protein links and Reactome pathway gene sets (network features).

The scripts that rebuild the table from these sources are `scripts/01_build_cohort.py`, `scripts/02_features_minikel.py`, `scripts/03_features_external.py`, `scripts/04_features_network.py` and `scripts/04b_network_features.py`. They expect the raw downloads under `data/genetic_support/` and `data/external/`, which are not redistributed here because of their size. Reproducing the benchmark itself only requires the included `processed/features_all.tsv`.

Please observe the licenses of the original sources (the Minikel et al. release is distributed under CC BY 4.0).
