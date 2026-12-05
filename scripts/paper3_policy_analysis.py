#!/usr/bin/env python3
"""
Paper 3 -- policy analyses that the coverage map alone does not support.

Two questions the coverage percentages leave open, both computable from the data
already in the repository:

  1. WHERE do the coverage gaps sit? A city-wide percentage says nothing about whether the
     uncovered area is a ring at the edge or holes in the middle, and the two imply
     completely different siting policies. We profile coverage against distance from the
     query centre, in 1 km annuli.

  2. WHAT would closing them cost, per city, against the alternative? The greedy set cover
     gives the number of pads needed to reach the maximum coverage available from existing
     stations; the residual gap is what new construction would have to cover. We cost both
     and report cost per covered square kilometre, which is the comparable unit.

Writes data/processed/paper3/radial_coverage.csv, cost_benefit.csv and fig7_radial_gaps.pdf.
Run from notebooks/:  python3 scripts/paper3_policy_analysis.py
"""
import json, os, math
import numpy as np, pandas as pd, geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.geometry import Point
from shapely.ops import unary_union

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CS   = os.path.join(ROOT, "data", "raw", "charging_stations")
OSM  = os.path.join(ROOT, "data", "raw", "osm")
OUT  = os.path.join(ROOT, "data", "processed", "paper3")
PROJ = "EPSG:3035"
CITIES = ["ghent", "amsterdam", "barcelona", "berlin", "lisbon"]
COLORS = ["#1565C0", "#2E7D32", "#C62828", "#6A1B9A", "#E65100"]
R_REF  = 2000          # metres, the reference recharging radius of the paper
DEDUP  = 50            # metres, the same single-linkage rule used throughout
ANNULUS = 1000         # metres

# Pad hardware cost per site, EUR (DC converter + weather enclosure), as in Sec. 6.3
PAD_LO, PAD_HI = 2000, 5000
# New station construction, EUR per site: grid connection, civils, permitting and hardware.
# Reported as a range because it is the one figure here not derived from our own data.
NEW_LO, NEW_HI = 25000, 60000


def dedup_cluster(gdf, radius_m):
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import pdist
    xy = np.array([(p.x, p.y) for p in gdf.geometry])
    lab = fcluster(linkage(pdist(xy), method="single"), t=radius_m, criterion="distance")
    pts = []
    for c in sorted(set(lab)):
        g = [i for i in range(len(gdf)) if lab[i] == c]
        pts.append(Point(float(np.mean(xy[g, 0])), float(np.mean(xy[g, 1]))))
    return gpd.GeoDataFrame(geometry=pts, crs=gdf.crs)


def load_city(city):
    d = json.load(open(f"{CS}/{city}_stations.json"))
    raw = gpd.GeoDataFrame(geometry=gpd.points_from_xy(
        [s["lon"] for s in d["stations"]], [s["lat"] for s in d["stations"]]),
        crs="EPSG:4326").to_crs(PROJ)
    sites = dedup_cluster(raw, DEDUP)
    poly_full = gpd.read_file(f"{OSM}/{city}_boundary.geojson").to_crs(PROJ).geometry.union_all()
    qc = gpd.GeoSeries([Point(d["center_lon"], d["center_lat"])], crs="EPSG:4326").to_crs(PROJ).iloc[0]
    poly = poly_full.intersection(qc.buffer(d["radius_m"]))
    return sites, poly, qc


def main():
    os.makedirs(OUT, exist_ok=True)

    # ------------------------------------------------ 1. radial coverage profile
    rows = []
    for city in CITIES:
        sites, poly, qc = load_city(city)
        covered = unary_union(sites.geometry.buffer(R_REF))
        rmax = int(math.ceil(max(qc.distance(Point(p)) for p in poly.exterior.coords)
                             if poly.geom_type == "Polygon" else
                             max(qc.distance(Point(p)) for g in poly.geoms for p in g.exterior.coords)))
        for r0 in range(0, rmax, ANNULUS):
            ring = qc.buffer(r0 + ANNULUS).difference(qc.buffer(r0)).intersection(poly)
            if ring.is_empty or ring.area < 1e4:      # skip slivers below 0.01 km2
                continue
            cov = ring.intersection(covered).area / ring.area
            rows.append({"city": city, "r_inner_km": r0 / 1000, "r_outer_km": (r0 + ANNULUS) / 1000,
                         "ring_area_km2": round(ring.area / 1e6, 3),
                         "coverage_pct": round(100 * cov, 1)})
    rad = pd.DataFrame(rows)
    rad.to_csv(f"{OUT}/radial_coverage.csv", index=False)
    print("=== coverage by 1 km annulus from the query centre, R = 2 km ===")
    for city in CITIES:
        s = rad[rad.city == city]
        inner = s[s.r_outer_km <= 4]; outer = s[s.r_inner_km >= 8]
        wi = np.average(inner.coverage_pct, weights=inner.ring_area_km2) if len(inner) else float("nan")
        wo = np.average(outer.coverage_pct, weights=outer.ring_area_km2) if len(outer) else float("nan")
        print(f"  {city:11s} inner 0-4 km: {wi:5.1f}%   beyond 8 km: {wo:5.1f}%   "
              f"(rings: {len(s)})")

    # ------------------------------------------------ 2. cost-benefit
    sc = json.load(open(f"{OUT}/setcover_results.json"))
    cov1 = {}
    rows = []
    for city in CITIES:
        sites, poly, qc = load_city(city)
        area = poly.area / 1e6
        c1 = unary_union(sites.geometry.buffer(1000)).intersection(poly).area / poly.area
        cov1[city] = c1
        s = sc[city]
        n_pads = s["n_sites_chosen"]
        reach = s["pct_grid_covered"] / 100.0
        km2_covered = reach * area
        km2_gap = (1.0 - reach) * area
        # A new pad at R = 1 km covers at most pi km2, and less where it overlaps or spills
        # outside the boundary. We use a deliberately generous pi km2 per new site, so the
        # new-construction figure below is a lower bound on what closing the gap would cost.
        n_new = math.ceil(km2_gap / (math.pi * 1.0))
        rows.append({
            "city": city, "analysis_area_km2": round(area, 1),
            "existing_sites": s["n_sites_total"], "pads_selected": n_pads,
            "pads_pct_of_sites": s["pct_sites_needed"],
            "reach_pct": s["pct_grid_covered"],
            "km2_covered": round(km2_covered, 1), "km2_residual_gap": round(km2_gap, 1),
            "colocation_cost_EUR_lo": n_pads * PAD_LO, "colocation_cost_EUR_hi": n_pads * PAD_HI,
            "cost_per_km2_EUR_lo": round(n_pads * PAD_LO / km2_covered),
            "cost_per_km2_EUR_hi": round(n_pads * PAD_HI / km2_covered),
            "new_sites_to_close_gap_lower_bound": n_new,
            "new_construction_EUR_lo": n_new * NEW_LO, "new_construction_EUR_hi": n_new * NEW_HI,
            "ratio_new_vs_colocation_lo": round(n_new * NEW_LO / max(n_pads * PAD_HI, 1), 1),
        })
    cb = pd.DataFrame(rows)
    cb.to_csv(f"{OUT}/cost_benefit.csv", index=False)
    print("\n=== cost of co-location against cost of closing the residual gap ===")
    print(cb[["city", "pads_selected", "reach_pct", "km2_covered", "km2_residual_gap",
              "cost_per_km2_EUR_lo", "cost_per_km2_EUR_hi",
              "new_sites_to_close_gap_lower_bound"]].to_string(index=False))

    # ------------------------------------------------ figure
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.4))
    ax = axes[0]
    for city, c in zip(CITIES, COLORS):
        s = rad[rad.city == city]
        ax.plot((s.r_inner_km + s.r_outer_km) / 2, s.coverage_pct, "o-", color=c,
                label=city.capitalize(), lw=1.8, ms=4)
    ax.axhline(100, ls=":", color="gray", lw=1)
    ax.set_xlabel("Distance from the query centre (km)")
    ax.set_ylabel(f"Area covered at $R$ = {R_REF/1000:.0f} km (%)")
    ax.set_title("(a) Coverage falls away with distance from the centre")
    ax.set_ylim(0, 105); ax.legend(fontsize=8); ax.grid(alpha=0.3)

    ax = axes[1]
    x = np.arange(len(cb)); w = 0.38
    ax.bar(x - w / 2, cb["cost_per_km2_EUR_lo"], w, color="#1565C0", label="co-location, low")
    ax.bar(x + w / 2, cb["cost_per_km2_EUR_hi"], w, color="#90CAF9", label="co-location, high")
    ax.set_xticks(x); ax.set_xticklabels([c.capitalize() for c in cb.city], rotation=15)
    ax.set_ylabel("EUR per covered km$^2$")
    ax.set_title("(b) What a covered square kilometre costs")
    ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(f"{OUT}/fig7_radial_gaps.pdf", dpi=150, bbox_inches="tight")
    print(f"\nsaved {OUT}/fig7_radial_gaps.pdf")


if __name__ == "__main__":
    main()
