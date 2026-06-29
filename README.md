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
- `04_R/` — R scripts for data preparation, the simulation study, model
  fitting, model comparison, and figure generation, run in numbered order.
- `02_data/` — processed Africa under-5-mortality data and spatial adjacency
  structure, the World Bank indicator source files, synthetic data used to
  validate the simulation pipeline, and a small country-boundary shapefile.
- `05_results/` — the paper's figures and summary result tables. Raw
  per-replicate simulation output (tens of MB, ~6,400 replicate datasets) is
  not included here; the scripts in `04_R/` regenerate it.
- `hpc_jobs/` — SLURM submission scripts used to run the simulation study on
  a compute cluster.

## What's not here

- The manuscript itself (LaTeX source or PDF). Until the paper is published
  and the journal's self-archiving policy is confirmed, the typeset text
  isn't included here.
- Data from an earlier phase of this project (a cluster randomised trial in
  Oyo/Kwara States, Nigeria) — that involves human-subjects data and is out
  of scope for this repository.
- Large third-party boundary shapefiles (Natural Earth) not directly used by
  the analysis; see [naturalearthdata.com](https://www.naturalearthdata.com/)
  if you need them.

## Reproducing the analysis

Scripts in `04_R/` are numbered and intended to be run in order: data
preparation, simulation, model fitting, model comparison, then plotting.
Each Stan model in `03_stan/` is called from the correspondingly-named R
script. Model fitting requires `cmdstanr` or `rstan`; the simulation study
is computationally intensive and was originally run on an HPC cluster (see
`hpc_jobs/`).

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
