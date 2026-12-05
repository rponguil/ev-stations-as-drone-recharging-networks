#!/usr/bin/env python3
"""
Paper 3 -- how much do the results depend on OpenStreetMap as the only register?

Re-runs the site count, the area coverage at R = 1 km and 2 km, the greedy set
cover and the pad cost per covered km2 on three station sets per city:
  OSM      the snapshot in data/raw/charging_stations/ (reproduces Table 1 and
           the set-cover and cost figures of the paper);
  OCM      the Open Charge Map snapshot in data/thirdparty/ocm/ (not
           redistributed; see scripts/fetch_ocm_snapshot.py);
  OSM+OCM  the union of both, merged with the same 50 m single-linkage rule.
Same rules as run_paper3_nb.py and paper3_policy_analysis.py: EPSG:3035,
analysis area = administrative polygon clipped to the query disk, 150 m grid,
R = 1 km, run until no site adds coverage, five grid origins, pad cost EUR 2,000-5,000
per site; pads and cost are reported at 90% of the maximum reach and at the maximum.

Writes data/processed/paper3/source_sensitivity.csv.
Run from the repository root:
    python3 scripts/paper3_source_sensitivity.py [--ocm-dir DIR]
DIR defaults to data/thirdparty/ocm (where fetch_ocm_snapshot.py writes).
"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd, geopandas as gpd
from shapely.geometry import Point
from shapely.ops import unary_union
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist

ROOT = Path(__file__).resolve().parents[1]
RAW, OCM = ROOT / "data" / "raw", ROOT / "data" / "thirdparty" / "ocm"
OUT = ROOT / "data" / "processed" / "paper3" / "source_sensitivity.csv"
PROJ, DEDUP, GRID, R_SC = "EPSG:3035", 50, 150, 1000
OFFSETS = [0.0, 0.2, 0.4, 0.6, 0.8]
PAD_LO, PAD_HI = 2000, 5000
CITIES = ["ghent", "amsterdam", "barcelona", "berlin", "lisbon"]


def dedup(xy):
    lab = fcluster(linkage(pdist(xy), method="single"), t=DEDUP, criterion="distance")
    return np.array([xy[lab == c].mean(axis=0) for c in sorted(set(lab))])


def project(lons, lats):
    g = gpd.GeoSeries(gpd.points_from_xy(lons, lats), crs="EPSG:4326").to_crs(PROJ)
    return np.array([(p.x, p.y) for p in g])


def greedy_setcover(poly, site_xy, offset_frac):
    """Cells added by each selected site, in order, until no site adds any; and the grid size."""
    minx, miny, maxx, maxy = poly.bounds
    off = offset_frac * GRID
    grid = np.array([(x, y) for x in np.arange(minx + off, maxx, GRID)
                     for y in np.arange(miny + off, maxy, GRID) if poly.contains(Point(x, y))])
    covers = [((grid[:, 0] - sx) ** 2 + (grid[:, 1] - sy) ** 2) <= R_SC ** 2 for sx, sy in site_xy]
    covered = np.zeros(len(grid), dtype=bool)
    gains, remaining = [], set(range(len(site_xy)))
    while remaining:
        best, gain = None, -1
        for i in remaining:
            g = np.sum(covers[i] & ~covered)
            if g > gain:
                best, gain = i, g
        if gain <= 0:
            break
        covered |= covers[best]
        gains.append(int(gain))
        remaining.discard(best)
    return gains, len(grid)


def pads_for_fraction(gains, frac):
    cum = np.cumsum(gains)
    return int(np.searchsorted(cum, frac * cum[-1]) + 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ocm-dir", default=str(OCM))
    ocm_dir = Path(ap.parse_args().ocm_dir)
    rows = []
    for city in CITIES:
        d = json.load(open(RAW / "charging_stations" / f"{city}_stations.json"))
        full = gpd.read_file(RAW / "osm" / f"{city}_boundary.geojson").to_crs(PROJ).geometry.union_all()
        qc = gpd.GeoSeries([Point(d["center_lon"], d["center_lat"])], crs="EPSG:4326").to_crs(PROJ).iloc[0]
        poly = full.intersection(qc.buffer(d["radius_m"]))
        area = poly.area / 1e6
        osm = dedup(project([s["lon"] for s in d["stations"]], [s["lat"] for s in d["stations"]]))
        pois = json.load(open(ocm_dir / f"{city}_ocm.json"))["pois"]
        ll = [(p["AddressInfo"]["Longitude"], p["AddressInfo"]["Latitude"]) for p in pois if p.get("AddressInfo")]
        ocm = dedup(project([a for a, _ in ll], [b for _, b in ll]))
        both = dedup(np.vstack([osm, ocm]))
        for name, xy in (("OSM", osm), ("OCM", ocm), ("OSM+OCM", both)):
            pts = [Point(x, y) for x, y in xy]
            inside = sum(poly.contains(p) for p in pts)
            cov = {r: 100 * unary_union([p.buffer(r) for p in pts]).intersection(poly).area / poly.area
                   for r in (1000, 2000)}
            runs = [greedy_setcover(poly, xy, f) for f in OFFSETS]
            pads = [len(g) for g, _ in runs]
            reach = [100 * sum(g) / n for g, n in runs]
            k90 = [pads_for_fraction(g, 0.9) for g, _ in runs]
            g0, n0 = runs[0]
            reach0 = reach[0]
            reach90_0 = 100 * np.cumsum(g0)[k90[0] - 1] / n0
            km2 = round(reach0, 1) / 100 * area        # rounded reach, as paper3_policy_analysis.py
            km2_90 = round(reach90_0, 1) / 100 * area
            rows.append({
                "city": city, "source": name, "sites_dedup": len(xy), "sites_in_city": inside,
                "density_per_km2": round(inside / (full.area / 1e6), 2),  # over the full admin area, as Table 1
                "cov_R1km_pct": round(cov[1000], 1), "cov_R2km_pct": round(cov[2000], 1),
                "pads_selected": len(g0), "pads_min": min(pads), "pads_max": max(pads),
                "pads_pct_min": round(100 * min(pads) / len(xy), 1),
                "pads_pct_max": round(100 * max(pads) / len(xy), 1),
                "reach_pct": round(reach0, 1),
                "reach_min": round(min(reach), 1), "reach_max": round(max(reach), 1),
                "cost_per_km2_EUR_lo": round(len(g0) * PAD_LO / km2),
                "cost_per_km2_EUR_hi": round(len(g0) * PAD_HI / km2),
                "pads90_selected": k90[0], "pads90_min": min(k90), "pads90_max": max(k90),
                "pads90_pct_min": round(100 * min(k90) / len(xy), 1),
                "pads90_pct_max": round(100 * max(k90) / len(xy), 1),
                "reach90_pct": round(reach90_0, 1),
                "cost90_per_km2_EUR_lo": round(k90[0] * PAD_LO / km2_90),
                "cost90_per_km2_EUR_hi": round(k90[0] * PAD_HI / km2_90),
            })
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
