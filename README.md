# Mapping EV Charging Infrastructure as Drone Recharging Networks: A European Multi-City Spatial Analysis

Code and processed data for the article *Mapping EV Charging Infrastructure as Drone Recharging Networks: A European Multi-City Spatial Analysis*.

Spatial coverage analysis of public EV charging infrastructure as a candidate drone recharging network across five European cities. The repository contains the code and the processed results; the manuscript sources are not included.

## Layout

```
notebooks/     analysis notebooks, in execution order
scripts/       helper scripts (data retrieval, long-running jobs)
data/raw/      inputs (see data/raw/README.md — large third-party sets are not committed)
data/processed/ derived artefacts consumed by the notebooks and the manuscript
results/       tables and figures reported in the paper
```



## Reproducing the results

Run every command from the repository root.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python scripts/download_data.py            # verify the inputs against CHECKSUMS.sha256
python scripts/run_coverage_nb.py            # the notebook as a script: Tables 1, 4, 5, Figures 1-4, 6, 7,
                                           # set cover (setcover_results.json, setcover_curve.csv)
python scripts/policy_analysis.py   # radial profile, pad cost, connectivity (Figures 5 and 8)
python scripts/population_coverage.py  # coverage weighted by resident population (Table 3)
python scripts/independent_check.py # re-derives Table 1 by a separate code path
```

`scripts/run_coverage_nb.py` is generated from `notebooks/01_coverage_analysis.ipynb`
by `scripts/build_nb_script.py`, so the two cannot drift; the notebook can also be run
in Jupyter. Figures are written to `data/processed/coverage/`; the copies used in the paper are
in `results/`. The figure files keep the numbering of an earlier figure order: in the paper,
`fig7_radial_gaps.pdf` is Figure 5, `fig5_power_distribution.pdf` is Figure 6 and
`fig6_city_comparison.pdf` is Figure 7; the other five match. `policy_analysis.py` reads the set-cover outputs, so it runs after the
notebook; `population_coverage.py` reuses its station and polygon loading.

| Output (`data/processed/coverage/`) | Produced by | Used in the paper |
|---|---|---|
| `table1_summary.csv`, `table2_charging_times.csv`, `gap_analysis.csv` | notebook | Tables 1, 4 and 5 |
| `setcover_results.json`, `setcover_curve.csv` | notebook | Table 6, Figure 8 |
| `radial_coverage.csv`, `cost_benefit.csv`, `connectivity.csv` | `policy_analysis.py` | Section 4.4, Tables 2 and 6, Figure 5 |
| `population_coverage.csv`, `population_gaps.csv` | `population_coverage.py` | Section 4.5, Table 3 |
| `source_sensitivity.csv` | `source_sensitivity.py` | Table 7 |

Register sensitivity (Table 7): the same results with Open Charge Map added to
OpenStreetMap. The Open Charge Map snapshot is not redistributed (see
`data/raw/README.md`); fetch a current one with a free API key, or use the results already
in `data/processed/coverage/source_sensitivity.csv`:

```bash
OCM_API_KEY=<key> python scripts/fetch_ocm_snapshot.py
python scripts/source_sensitivity.py
```

## Data sources and licences

OpenStreetMap extracts are © OpenStreetMap contributors, ODbL. The population extracts
in `data/raw/population/` are taken from the Eurostat Census 2021 population grid,
© European Union, re-used with acknowledgement of the source; they are modified (cut to
the five cities and to five columns), as `data/raw/README.md` describes. Open Charge Map
data are used only for the register-sensitivity check and are not included. Third-party
datasets keep the licence of their original deposit; see `data/raw/README.md`
for the citation of each. The code in this repository is released under the MIT
licence (`LICENSE`); the processed data and figures produced by it are released
under CC BY 4.0.

## Citation

See `CITATION.cff`. Please cite the article, not only the repository.
