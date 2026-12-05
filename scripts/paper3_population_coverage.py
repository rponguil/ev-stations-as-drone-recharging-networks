#!/usr/bin/env python3
"""
Population-weighted coverage of the existing charging sites.

The area percentages of the paper weight every square kilometre equally, so a park and a
dense residential block count the same. This script weights them by resident population,
using the Eurostat Census 2021 population grid (1 km cells, EPSG:3035, version 3 of
22 January 2025 data, file dated 19 June 2026), extracted for the five cities into
data/raw/population/ by scripts/fetch_geostat_extracts.py.

Method
  * Main estimate, areal weighting: each cell's population is assumed uniform over the
    1 km cell; the population of a cell counted inside a region is T * (area of the cell
    inside the region) / 1 km2.
  * Control, centroid assignment: a cell counts entirely (or not at all) according to
    whether its centre lies in the region. The two estimates bracket the error of the
    uniform-density assumption at cell edges.
  * Regions: the analysis polygon (administrative polygon clipped to the queried disc,
    the denominator of all coverage figures of the paper), the administrative polygon,
    and the covered area, i.e. the union of discs of radius R around the deduplicated
    sites, intersected with the analysis polygon (the same construction as the area
    coverage, scripts/paper3_policy_analysis.py).
  * Cell code: CRS3035RES1000mN{y}E{x}, where (x, y) is the lower-left corner of the cell
    (INSPIRE / EEA reference grid convention).

Writes data/processed/paper3/population_coverage.csv and population_gaps.csv.
Run from the repository root:  python3 scripts/paper3_population_coverage.py
"""
import os, sys, re, json
import numpy as np, pandas as pd, geopandas as gpd
from shapely.geometry import box, Point
from shapely.ops import unary_union

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from paper3_policy_analysis import load_city, CITIES, OSM, OUT, PROJ  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, ".."))
POP = os.path.join(ROOT, "data", "raw", "population")
RADII_M = [1000, 2000, 3000]
R_GAPS = 2000          # radius at which the uncovered population is broken into components
CELL = 1000
CODE = re.compile(r"^CRS3035RES1000mN(\d+)E(\d+)$")


def load_grid(city):
    g = pd.read_csv(f"{POP}/geostat2021_v3_{city}.csv", dtype={"GRD_ID": str, "CNTR_ID": str})
    xy = g.GRD_ID.str.extract(CODE).astype(int)
    g["y"], g["x"] = xy[0], xy[1]
    bad = g[g["T"] < 0]
    if len(bad):        # -8888 confidential, -9999 not available
        raise SystemExit(f"{city}: {len(bad)} cells without a usable population value")
    geom = [box(x, y, x + CELL, y + CELL) for x, y in zip(g.x, g.y)]
    return gpd.GeoDataFrame(g, geometry=geom, crs=PROJ)


def pop_in(grid, region, cent):
    """Population of `region` by areal weighting and by centroid assignment."""
    if region.is_empty:
        return 0.0, 0
    sub = grid[grid.intersects(region)]
    areal = float((sub["T"] * sub.geometry.intersection(region).area / CELL ** 2).sum())
    cin = cent[sub.index].within(region)
    return areal, int(sub["T"][cin].sum())


def main():
    rows, gaps = [], []
    for city in CITIES:
        sites, poly, qc = load_city(city)
        poly_full = gpd.read_file(f"{OSM}/{city}_boundary.geojson").to_crs(PROJ).geometry.union_all()
        grid = load_grid(city)
        # the extract must contain the whole administrative polygon
        ext = box(grid.x.min(), grid.y.min(), grid.x.max() + CELL, grid.y.max() + CELL)
        assert ext.contains(poly_full), f"{city}: population extract does not cover the city"
        cent = grid.geometry.centroid

        full_a, full_c = pop_in(grid, poly_full, cent)
        ana_a, ana_c = pop_in(grid, poly, cent)
        in_full = grid[grid.intersects(poly_full)]
        row = {"city": city,
               "cells_intersecting_city": len(in_full),
               "cells_populated": int((in_full["T"] > 0).sum()),
               "pop_admin_areal": round(full_a), "pop_admin_centroid": full_c,
               "pop_analysis_areal": round(ana_a), "pop_analysis_centroid": ana_c,
               "pop_never_queried_areal": round(full_a - ana_a),
               "pct_pop_never_queried": round(100 * (full_a - ana_a) / full_a, 3),
               "analysis_area_km2": round(poly.area / 1e6, 3),
               "density_analysis_per_km2": round(ana_a / (poly.area / 1e6))}
        for R in RADII_M:
            covered = unary_union(sites.geometry.buffer(R)).intersection(poly)
            cov_a, cov_c = pop_in(grid, covered, cent)
            row[f"area_cov_R{R // 1000}km_pct"] = round(100 * covered.area / poly.area, 3)
            row[f"pop_cov_R{R // 1000}km_pct"] = round(100 * cov_a / ana_a, 3)
            row[f"pop_cov_R{R // 1000}km_centroid_pct"] = round(100 * cov_c / ana_c, 3)
            row[f"pop_uncov_R{R // 1000}km"] = round(ana_a - cov_a)
            if R == R_GAPS:
                gap = poly.difference(covered)
                parts = list(gap.geoms) if hasattr(gap, "geoms") else ([gap] if not gap.is_empty else [])
                comp = sorted(((p.area / 1e6, pop_in(grid, p, cent)[0]) for p in parts if p.area >= 1e4),
                              key=lambda t: -t[0])
                for k, (a, p) in enumerate(comp, 1):
                    gaps.append({"city": city, "rank_by_area": k, "area_km2": round(a, 2),
                                 "population": round(p), "density_per_km2": round(p / a) if a else 0})
        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT}/population_coverage.csv", index=False)
    pd.DataFrame(gaps).to_csv(f"{OUT}/population_gaps.csv", index=False)
    cols = ["city", "pop_analysis_areal", "pct_pop_never_queried",
            "area_cov_R1km_pct", "pop_cov_R1km_pct", "area_cov_R2km_pct", "pop_cov_R2km_pct",
            "pop_cov_R2km_centroid_pct", "pop_uncov_R2km", "area_cov_R3km_pct", "pop_cov_R3km_pct"]
    print(df[cols].to_string(index=False))
    print(f"saved {OUT}/population_coverage.csv and population_gaps.csv")


if __name__ == "__main__":
    main()
