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
     (run until no existing site adds coverage) gives the number of pads needed to reach the
     maximum coverage available from existing stations, and the number needed to reach 90%
     of that maximum; the residual gap is what new construction would have to cover. We cost
     both points and report cost per covered square kilometre, which is the comparable unit.

  3. ARE the stations a connected network? Coverage asks whether a point is within reach of
     some station; chaining stations asks whether the station graph is connected. Nearest-
     neighbour distances cannot answer that, so we count the connected components of the
     graph whose edges join sites at most d apart, for several hop limits d.

Reads data/processed/paper3/setcover_results.json and setcover_curve.csv (written by
scripts/run_paper3_nb.py). Writes radial_coverage.csv, cost_benefit.csv, connectivity.csv,
fig7_radial_gaps.pdf and fig8_setcover_curve.pdf to data/processed/paper3/.
Run from the repository root:  python3 scripts/paper3_policy_analysis.py
"""
import json, os, math
import numpy as np, pandas as pd, geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.geometry import Point
from shapely.ops import unary_union

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
CS   = os.path.join(ROOT, "data", "raw", "charging_stations")
OSM  = os.path.join(ROOT, "data", "raw", "osm")
OUT  = os.path.join(ROOT, "data", "processed", "paper3")
PROJ = "EPSG:3035"
CITIES = ["ghent", "amsterdam", "barcelona", "berlin", "lisbon"]
COLORS = ["#1565C0", "#2E7D32", "#C62828", "#6A1B9A", "#E65100"]
R_REF  = 2000          # metres, the reference recharging radius of the paper
DEDUP  = 50            # metres, the same single-linkage rule used throughout
ANNULUS = 1000         # metres

# Pad hardware cost per site, EUR (DC converter + weather enclosure): an assumption of the
# paper, reported as a range
PAD_LO, PAD_HI = 2000, 5000
# New station construction, EUR per site: grid connection, civils, permitting and hardware.
# Also an assumption, reported as a range.
NEW_LO, NEW_HI = 25000, 60000
HOPS_M = [1000, 2000, 2500, 4000]   # hop limits for the connectivity analysis, metres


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
    curve = pd.read_csv(f"{OUT}/setcover_curve.csv")
    rows = []
    for city in CITIES:
        sites, poly, qc = load_city(city)
        area = poly.area / 1e6
        s = sc[city]
        row = {"city": city, "analysis_area_km2": round(area, 1), "existing_sites": s["n_sites_total"]}
        # two points of the same greedy run (zero-offset grid): 90% of the maximum reach, and the maximum
        for tag, n_pads, reach_pct in (("r90", s["pads_reach90"], s["pct_grid_covered_reach90"]),
                                       ("max", s["n_sites_chosen"], s["pct_grid_covered"])):
            km2_covered = reach_pct / 100.0 * area
            row.update({
                f"pads_{tag}": n_pads,
                f"pads_pct_of_sites_{tag}": round(100 * n_pads / s["n_sites_total"], 1),
                f"reach_pct_{tag}": reach_pct,
                f"km2_covered_{tag}": round(km2_covered, 1),
                f"cost_per_km2_EUR_lo_{tag}": round(n_pads * PAD_LO / km2_covered),
                f"cost_per_km2_EUR_hi_{tag}": round(n_pads * PAD_HI / km2_covered),
            })
        # marginal cost of the last ten pads of the run to the maximum, per km2 they add
        c = curve[curve.city == city]
        last10_km2 = c.cells_added.tail(10).sum() * s["cell_km2"]
        row["last10_pads_km2_added"] = round(last10_km2, 4)
        row["last10_pads_EUR_per_km2_lo"] = round(10 * PAD_LO / last10_km2)
        # mean area added per pad, as a share of a full R = 1 km disc
        row["mean_km2_per_pad_max"] = round(row["km2_covered_max"] / row["pads_max"], 2)
        row["mean_pad_share_of_disc_pct"] = round(100 * row["mean_km2_per_pad_max"] / math.pi, 1)
        km2_gap = (1.0 - s["pct_grid_covered"] / 100.0) * area
        # A new pad at R = 1 km covers at most pi km2, and less where it overlaps or spills
        # outside the boundary. We use a deliberately generous pi km2 per new site, so the
        # new-construction figure below is a lower bound on what closing the gap would cost.
        n_new = math.ceil(km2_gap / (math.pi * 1.0))
        row.update({
            "km2_residual_gap": round(km2_gap, 1),
            "new_sites_to_close_gap_lower_bound": n_new,
            "new_construction_EUR_lo": n_new * NEW_LO, "new_construction_EUR_hi": n_new * NEW_HI,
            "new_construction_EUR_per_km2_lo": round(n_new * NEW_LO / km2_gap) if km2_gap > 0 else None,
            "new_site_EUR_per_km2_lo_full_disc": round(NEW_LO / math.pi),
        })
        rows.append(row)
    cb = pd.DataFrame(rows)
    cb.to_csv(f"{OUT}/cost_benefit.csv", index=False)
    print("\n=== cost of co-location (90% of maximum reach, and maximum) and of the residual gap ===")
    print(cb[["city", "pads_r90", "pads_pct_of_sites_r90", "reach_pct_r90", "cost_per_km2_EUR_lo_r90",
              "pads_max", "pads_pct_of_sites_max", "reach_pct_max", "cost_per_km2_EUR_lo_max",
              "last10_pads_EUR_per_km2_lo", "km2_residual_gap",
              "new_sites_to_close_gap_lower_bound"]].to_string(index=False))

    # ------------------------------------------------ 3. connectivity of the station graph
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    rows = []
    for city in CITIES:
        sites, poly, qc = load_city(city)
        xy = np.array([(p.x, p.y) for p in sites.geometry])
        tree, n = cKDTree(xy), len(xy)
        for d in HOPS_M:
            pairs = tree.query_pairs(d, output_type="ndarray")
            m = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
            k, lab = connected_components(m, directed=False)
            sizes = np.sort(np.bincount(lab))[::-1]
            rows.append({"city": city, "hop_limit_km": d / 1000, "sites": n, "components": int(k),
                         "largest_component_sites": int(sizes[0]),
                         "largest_component_pct": round(100 * sizes[0] / n, 1),
                         "second_component_sites": int(sizes[1]) if len(sizes) > 1 else 0,
                         "isolated_sites": int(np.sum(sizes == 1))})
    con = pd.DataFrame(rows)
    con.to_csv(f"{OUT}/connectivity.csv", index=False)
    print("\n=== connected components of the site graph (edges between sites at most d apart) ===")
    print(con.to_string(index=False))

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
    ax.bar(x - w / 2, cb["cost_per_km2_EUR_lo_r90"], w, color="#1565C0", label="to 90% of maximum reach")
    ax.bar(x + w / 2, cb["cost_per_km2_EUR_lo_max"], w, color="#90CAF9", label="to maximum reach")
    ax.set_xticks(x); ax.set_xticklabels([c.capitalize() for c in cb.city], rotation=15)
    ax.set_ylabel("EUR per covered km$^2$ (pad cost EUR 2,000)")
    ax.set_title("(b) What a covered square kilometre costs")
    ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(f"{OUT}/fig7_radial_gaps.pdf", dpi=150, bbox_inches="tight",
                metadata={"CreationDate": None})
    plt.close(fig)
    print(f"\nsaved {OUT}/fig7_radial_gaps.pdf")

    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for city, col in zip(CITIES, COLORS):
        c = curve[curve.city == city]
        n_sites = sc[city]["n_sites_total"]
        ax.plot(100 * c.pad_rank / n_sites, c.pct_of_final_reach, color=col, lw=1.8,
                label=f"{city.capitalize()} ({len(c)} pads)")
    ax.axhline(90, ls="--", color="gray", lw=1)
    ax.set_xlabel("Pads selected (% of the city's retrieved sites)")
    ax.set_ylabel("Reach (% of the maximum attainable)")
    ax.set_title("Greedy set cover at $R$ = 1 km")
    ax.set_ylim(0, 102); ax.legend(fontsize=8, loc="lower right"); ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(f"{OUT}/fig8_setcover_curve.pdf", dpi=150, bbox_inches="tight",
                metadata={"CreationDate": None})
    plt.close(fig)
    print(f"saved {OUT}/fig8_setcover_curve.pdf")


if __name__ == "__main__":
    main()
