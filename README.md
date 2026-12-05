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

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python scripts/download_data.py          # verify inputs
jupyter lab                              # run the notebooks in numerical order
python scripts/paper3_policy_analysis.py # radial coverage profile and pad cost
```

Register sensitivity (Table 5 of the paper): the same results with Open Charge Map
added to OpenStreetMap. The Open Charge Map snapshot is not redistributed (see
`data/raw/README.md`); fetch a current one with a free API key, or use the
results already in `data/processed/paper3/source_sensitivity.csv`:

```bash
OCM_API_KEY=<key> python scripts/fetch_ocm_snapshot.py
python scripts/paper3_source_sensitivity.py
```

## Data sources and licences

OpenStreetMap extracts are © OpenStreetMap contributors, ODbL. Open Charge Map
data are used only for the register-sensitivity check and are not included. Third-party
datasets keep the licence of their original deposit; see `data/raw/README.md`
for the citation of each. The code in this repository is released under the MIT
licence (`LICENSE`); the processed data and figures produced by it are released
under CC BY 4.0.

## Citation

See `CITATION.cff`. Please cite the article, not only the repository.
