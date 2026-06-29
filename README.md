# spatial-simplex-bym2

Code and data accompanying a PhD methodology paper on **spatial simplex
regression for bounded areal outcomes**. The model embeds a BYM2 Gaussian
Markov random field within a Bayesian hierarchical simplex regression
framework, estimated via Hamiltonian Monte Carlo in Stan, to model continuous
outcomes bounded on the open unit interval (0,1) — for example proportions,
rates, or coverage indicators — when observations are spatially clustered by
administrative area.

The repository provides everything needed to reproduce the simulation study
and the applied analysis of under-5 mortality rates across 54 African
countries reported in the paper, without reproducing the manuscript text
itself (see *Citation* below for how to find the published version).

This is a reproducibility companion repo, not the full PhD project archive.

---

## What's here

- `03_stan/` — the four Stan models used in the paper: the spatial simplex
  and spatial beta models fit to the Africa application
  (`*_bym2_africa.stan`), and their train/test variants used in the
  simulation study (`*_robust.stan`).
- `04_R/` — R scripts for the simulation study and the Africa application,
  run in numbered order (see *Reproducing the analysis* below). This is a
  code-only repository: no figures, tables, or other generated output are
  committed here. Running the scripts regenerates everything.
- `02_data/` — only the data that the scripts in `04_R/` cannot regenerate
  themselves: the World Bank indicator source files, the Africa
  under-5-mortality and spatial-adjacency inputs, and a small
  country-boundary shapefile. Intermediate and output files produced by the
  scripts (model-ready `.rds`/`.csv` files, simulated datasets) are not
  included; running `04_R/07_africa_data_prep.r` regenerates them.

## Reproducing the analysis

Scripts in `04_R/` are numbered and intended to be run in order. Each Stan
model in `03_stan/` is called from the correspondingly-named R script.
Model fitting requires `cmdstanr` or `rstan`.

- **Simulation study** (`03f`–`03t`): three DGP scenarios (spatial simplex,
  mild beta misspecification, severe beta misspecification) are each run
  under several configurations — standard, boundary-skewed, lower-boundary,
  heteroskedastic, contamination, and an irregular-graph (Africa-topology)
  variant — then combined and summarised. All scenarios use the same four
  generic, application-free covariates (see `03f_neutral_sim_core.r`) so
  that conclusions about model performance generalise beyond any single
  dataset. The simulation is computationally intensive; scripts are split
  by scenario so they can be run as independent jobs (e.g. separate HPC
  array tasks, parallel processes, or sequentially on one machine).
- **Africa application** (`07`–`09b`): `07_africa_data_prep.r` builds the
  analysis-ready dataset and Stan inputs from the raw/source files in
  `02_data/`; `08_africa_fit_models.r` and `08b_africa_hetero_fit.r` fit the
  spatial simplex, spatial beta, and heteroskedastic models; `09_africa_results.r`
  and `09b_africa_loo_diagnostics.r` produce model comparison and diagnostics.

## Data sources

- Under-5 mortality rate, GDP per capita, urbanisation, and related
  indicators: [World Bank Open Data](https://data.worldbank.org/), used
  under the World Bank's open data terms.
- Country boundaries: [Natural Earth](https://www.naturalearthdata.com/)
  (public domain).

## License

This repository uses two licenses, since a software license doesn't map
cleanly onto datasets:

- **Code** (`03_stan/`, `04_R/`) — [MIT License](LICENSE).
- **Data** (`02_data/`) — [CC BY 4.0](LICENSE-DATA.md), requires attribution.

Third-party source data (World Bank, Natural Earth) retain their original
terms; see `LICENSE-DATA.md` for details.

## Citation

A full citation for the published paper will be added here once available.
In the meantime, please cite this repository directly if you use the code
or data. A machine-readable citation is provided in `CITATION.cff`
(GitHub renders this as a "Cite this repository" button), or cite manually:

> Akeboi, O. (2026). *Spatial simplex regression for bounded areal outcomes*
> [Code and data]. https://github.com/Olamide-seyi/spatial-simplex-bym2

## Contact

Olamide Akeboi — olamide.akeboi@coronams.com
Department of Statistics, Federal University of Technology, Akure (FUTA) |
African Institute of Modelling and Analytics
