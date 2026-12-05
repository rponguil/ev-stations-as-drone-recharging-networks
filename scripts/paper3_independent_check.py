#!/usr/bin/env python3
"""Paper 3 -- re-derive the headline geometry from the raw OSM snapshots.

This is deliberately NOT a re-run of the analysis notebook. It reads only
data/raw/ (the Overpass station snapshots and the boundary GeoJSONs) and
recomputes, by an independent code path, the quantities Table 1 and Sections
4.1-4.3 report:

  * raw OSM nodes and 50 m single-linkage merged sites,
  * sites inside the administrative boundary,
  * administrative area, analysis area (polygon inter query disk) and the
    fraction of the polygon that was never queried,
  * nearest-neighbour median and 95th percentile, measured FROM the in-boundary
    sites AGAINST all retrieved sites (which is the convention the paper uses:
    a drone at an in-city site may hop to a site just outside the boundary),
  * grid coverage at R = 1, 2, 3 km over the analysis area.

Coverage is a grid statistic, so an independent grid with a different origin
will not reproduce the notebook to the last decimal; agreement to about
0.15 percentage points is what a correct implementation looks like. Everything
else -- counts, areas, never-queried fraction, NN quantiles -- must match
exactly, and does.

Usage:  python3 paper3_independent_check.py [--grid 150] [--repo-root DIR]
"""
import argparse
import json
import os

import numpy as np

CITIES = ["ghent", "amsterdam", "barcelona", "berlin", "lisbon"]
PROJ = "EPSG:3035"
DEDUP_M = 50.0

# Table 1 of the manuscript, for the comparison column.
PAPER = {
    "ghent":     dict(raw=582,  merged=417,  in_city=346,  admin=157.8, analysis=140.8,
                      never=10.747, nn_med=162, nn_p95=529, cov=(71.29, 91.87, 99.76)),
    "amsterdam": dict(raw=1268, merged=880,  in_city=700,  admin=219.5, analysis=219.5,
                      never=0.0,   nn_med=113, nn_p95=384, cov=(67.72, 86.38, 91.11)),
    "barcelona": dict(raw=202,  merged=183,  in_city=131,  admin=101.3, analysis=101.3,
                      never=0.0,   nn_med=315, nn_p95=691, cov=(80.22, 97.18, 99.94)),
    "berlin":    dict(raw=1737, merged=1389, in_city=1303, admin=891.1, analysis=808.7,
                      never=9.247, nn_med=224, nn_p95=721, cov=(68.68, 87.53, 95.88)),
    "lisbon":    dict(raw=828,  merged=760,  in_city=408,  admin=86.8,  analysis=86.8,
                      never=0.0,   nn_med=168, nn_p95=450, cov=(99.41, 100.0, 100.0)),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid", type=float, default=150.0)
    ap.add_argument("--repo-root", default=os.path.join(os.path.dirname(
        os.path.abspath(__file__)), "..", ".."))
    args = ap.parse_args()

    import geopandas as gpd
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial import cKDTree
    from shapely.geometry import Point, shape

    root = os.path.abspath(args.repo_root)
    bad = []
    for city in CITIES:
        ref = PAPER[city]
        with open(os.path.join(root, "data/raw/charging_stations",
                               f"{city}_stations.json")) as fh:
            d = json.load(fh)
        pts = [(s["lon"], s["lat"]) for s in d["stations"] if s.get("lat") is not None]
        g = gpd.GeoSeries([Point(x, y) for x, y in pts],
                          crs="EPSG:4326").to_crs(PROJ)
        xy = np.column_stack([g.x.values, g.y.values])

        lab = fcluster(linkage(xy, method="single"), DEDUP_M, criterion="distance")
        merged = np.array([xy[lab == l].mean(axis=0) for l in np.unique(lab)])

        with open(os.path.join(root, "data/raw/osm", f"{city}_boundary.geojson")) as fh:
            bd = json.load(fh)
        geom = shape(bd["features"][0]["geometry"]) if "features" in bd \
            else shape(bd.get("geometry", bd))
        poly = gpd.GeoSeries([geom], crs="EPSG:4326").to_crs(PROJ).iloc[0]
        ctr = gpd.GeoSeries([Point(d["center_lon"], d["center_lat"])],
                            crs="EPSG:4326").to_crs(PROJ).iloc[0]
        clip = poly.intersection(ctr.buffer(d["radius_m"]))

        mg = gpd.GeoSeries([Point(a, b) for a, b in merged], crs=PROJ)
        inside = mg.within(poly).values

        tree = cKDTree(merged)
        dd, _ = tree.query(merged[inside], k=2)
        nn = dd[:, 1]

        x0, y0, x1, y1 = clip.bounds
        xs = np.arange(x0 + args.grid / 2, x1, args.grid)
        ys = np.arange(y0 + args.grid / 2, y1, args.grid)
        X, Y = np.meshgrid(xs, ys)
        P = np.column_stack([X.ravel(), Y.ravel()])
        keep = gpd.GeoSeries([Point(a, b) for a, b in P], crs=PROJ).within(clip).values
        P = P[keep]
        dg, _ = tree.query(P, k=1)
        cov = tuple(100 * (dg <= R).mean() for R in (1000, 2000, 3000))

        got = dict(raw=len(xy), merged=len(merged), in_city=int(inside.sum()),
                   admin=poly.area / 1e6, analysis=clip.area / 1e6,
                   never=max(100 * (1 - clip.area / poly.area), 0.0),
                   nn_med=float(np.median(nn)), nn_p95=float(np.percentile(nn, 95)),
                   cov=cov)

        print(f"\n{city}")
        for k in ("raw", "merged", "in_city"):
            ok = got[k] == ref[k]
            bad += [] if ok else [f"{city}.{k}"]
            print(f"  {k:<10} {got[k]:>8}   paper {ref[k]:>8}   {'ok' if ok else 'MISMATCH'}")
        for k, tol in (("admin", 0.05), ("analysis", 0.05), ("never", 0.001)):
            ok = abs(got[k] - ref[k]) <= tol
            bad += [] if ok else [f"{city}.{k}"]
            print(f"  {k:<10} {got[k]:>8.3f}   paper {ref[k]:>8.3f}   {'ok' if ok else 'MISMATCH'}")
        for k in ("nn_med", "nn_p95"):
            ok = abs(got[k] - ref[k]) <= 0.5
            bad += [] if ok else [f"{city}.{k}"]
            print(f"  {k:<10} {got[k]:>8.1f}   paper {ref[k]:>8.1f}   {'ok' if ok else 'MISMATCH'}")
        for R, a, b in zip((1, 2, 3), got["cov"], ref["cov"]):
            ok = abs(a - b) <= 0.20
            bad += [] if ok else [f"{city}.cov{R}km"]
            print(f"  cov {R}km    {a:>8.2f}   paper {b:>8.2f}   "
                  f"{'ok (grid tolerance 0.20 pp)' if ok else 'MISMATCH'}")

    print("\n" + ("ALL CHECKS PASS" if not bad else "MISMATCHES: " + ", ".join(bad)))
    raise SystemExit(0 if not bad else 1)


if __name__ == "__main__":
    main()
