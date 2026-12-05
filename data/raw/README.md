# Raw data
This directory holds the inputs the notebooks read. It mixes two kinds of data, treated differently.

## Collected by the authors (versioned in this repository)
The OpenStreetMap extracts under `charging_stations/` and `osm/` are the outputs of our own Overpass queries for the study cities. They are small, they are what the notebooks actually consume, and they are committed here so that a clone reproduces the published numbers exactly rather than whatever OpenStreetMap returns today. OpenStreetMap data is © OpenStreetMap contributors, available under the Open Database License (ODbL).

## Third-party register used only for the sensitivity check (not redistributed)
`scripts/paper3_source_sensitivity.py` repeats the main results with a second register, Open Charge Map (OCM), retrieved on 4 December 2026 through its API (`scripts/fetch_ocm_snapshot.py`, which needs a free API key and writes `data/thirdparty/ocm/`). The snapshot is not included: OCM aggregates data under several licences, most of it CC BY 4.0 but part of it CC BY-NC-SA 3.0 or redistributed by agreement. The SHA-256 of the five files used in the paper are listed at the end of `CHECKSUMS.sha256`; a new download will differ from them because OCM changes over time, and the paper's figures are those in `data/processed/paper3/source_sensitivity.csv`.
