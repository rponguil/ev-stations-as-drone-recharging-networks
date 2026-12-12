import os
os.chdir('notebooks')
import matplotlib
matplotlib.use('Agg')


import os, json, math
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Patch
from shapely.geometry import Point, MultiPolygon, box
from shapely.ops import unary_union
from scipy.spatial import KDTree
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist

BASE    = os.path.abspath("..")
CS_DIR  = f"{BASE}/data/raw/charging_stations"
OSM_DIR = f"{BASE}/data/raw/osm"
FIG_DIR = f"{BASE}/data/processed/coverage"
os.makedirs(FIG_DIR, exist_ok=True)

CITY_NAMES = ["ghent", "amsterdam", "barcelona", "berlin", "lisbon"]
COLORS     = ["#1565C0", "#2E7D32", "#C62828", "#6A1B9A", "#E65100"]

# EPSG:3035 (ETRS89-LAEA): equal-area, so metric buffers and areas are true ground
# values. A conformal projection such as EPSG:3857 is not (its metre equals
# cos(latitude) ground metres). EPSG:3035 is valid across continental Europe
# (all 5 study cities, 38.7-52.5 deg N, are within its valid domain).
PROJ_CRS = "EPSG:3035"

# Drone range values to test (metres)
RANGES_M = [500, 1000, 1500, 2000, 3000, 5000]

# Merge OSM nodes within this distance into one physical charging site
# (e.g. separate nodes per connector/bay at the same site).
DEDUP_RADIUS_M = 50

# Power threshold for "fast charging" (kW), applied only to
# stations with a genuine power tag -- never inferred from connector count.
FAST_KW_THRESHOLD = 22.0

# Circular query radius used to fetch stations from Overpass
# (Sec. 3.2 of the manuscript). Needed to determine which cities' true
# administrative polygon extends beyond what was actually queried.
QUERY_RADIUS_M = {"ghent": 12000, "barcelona": 12000, "lisbon": 12000,
                   "amsterdam": 15000, "berlin": 20000}

print("Setup complete.")
print(f"Output directory: {os.path.relpath(FIG_DIR, BASE)}")
print(f"PROJ_CRS = {PROJ_CRS} (equal-area)")


def extract_max_power_kw(tags):
    """Max charging power (kW) declared across any socket:*:output tag or the bare
    charging_station:output tag. Returns None if no power tag is present.
    The 'maxpower' tag is not used (it has 0 occurrences in the dataset, by a
    tag-frequency count over all 4617 raw nodes), and the 'capacity' tag is never read
    as a power value: it counts connectors (typically 1-4), not kilowatts."""
    best = None
    for k, v in tags.items():
        if (k.endswith(":output") or k == "charging_station:output") and v:
            s = str(v).lower().replace(",", ".")
            num = ""
            for ch in s:
                if ch.isdigit() or ch == ".":
                    num += ch
                elif num:
                    break
            if not num:
                continue
            try:
                val = float(num)
            except ValueError:
                continue
            if "w" in s and "kw" not in s:
                val = val / 1000.0
            if best is None or val > best:
                best = val
    return best


def n_connectors(tags):
    v = tags.get("capacity")
    if v is None:
        return None
    try:
        return int(str(v).split()[0])
    except ValueError:
        return None


def dedup_cluster(gdf, radius_m):
    """Merge OSM nodes within radius_m of each other (single linkage, transitive)
    into one physical site, keeping the maximum known power and connector count
    observed among the merged nodes.

    NaN HANDLING, and why it gets its own paragraph. `power_kw` and `n_conn` are
    float64 columns, so a node without the tag is stored as NaN, not as None. A
    filter written `[p for p in sub["power_kw"] if p is not None]` therefore keeps
    the NaNs, because `nan is not None` is True; and `max()` over a list whose
    first element is NaN returns NaN, because every comparison with NaN is False.
    The effect was silent and order-dependent: a site whose FIRST node lacked the
    tag but whose second declared 50 kW was recorded as having no declared power
    and dropped from both the tagged count and the fast-charge count, while the
    same site with its nodes in the other order was counted. The order came from
    the Overpass response and means nothing. Use pandas' own null test and a
    NaN-skipping max.
    """
    n = len(gdf)
    if n <= 1:
        gdf = gdf.copy()
        gdf["n_nodes_merged"] = 1
        gdf["is_fast_known"] = gdf["power_kw"].apply(lambda p: pd.notna(p) and p >= FAST_KW_THRESHOLD)
        gdf["is_multiconnector"] = gdf["n_conn"].apply(lambda c: pd.notna(c) and c > 2)
        return gdf
    xy = np.array([(p.x, p.y) for p in gdf.geometry])
    Z = linkage(pdist(xy), method="single")
    labels = fcluster(Z, t=radius_m, criterion="distance")
    gdf = gdf.copy()
    gdf["_cluster"] = labels
    rows = []
    n_clusters_with_power = 0
    n_clusters_with_conn  = 0
    for cl, sub in gdf.groupby("_cluster"):
        power_vals = [p for p in sub["power_kw"] if pd.notna(p)]
        conn_vals  = [c for c in sub["n_conn"]  if pd.notna(c)]
        n_clusters_with_power += bool(power_vals)
        n_clusters_with_conn  += bool(conn_vals)
        rows.append({
            "geometry": Point(sub.geometry.x.mean(), sub.geometry.y.mean()),
            "power_kw": max(power_vals) if power_vals else None,
            "n_conn":   max(conn_vals)  if conn_vals  else None,
            "n_nodes_merged": len(sub),
        })
    out = gpd.GeoDataFrame(rows, geometry="geometry", crs=gdf.crs)
    out["is_fast_known"]      = out["power_kw"].apply(lambda p: pd.notna(p) and p >= FAST_KW_THRESHOLD)
    out["is_multiconnector"]  = out["n_conn"].apply(lambda c: pd.notna(c) and c > 2)
    # Permanent guard against the NaN failure above returning by another route:
    # a merged site has a declared power exactly when at least one of its nodes
    # declares one, so these two counts must agree.
    assert int(out["power_kw"].notna().sum()) == n_clusters_with_power, (
        "power tag lost in merge", int(out["power_kw"].notna().sum()), n_clusters_with_power)
    assert int(out["n_conn"].notna().sum()) == n_clusters_with_conn, (
        "connector tag lost in merge", int(out["n_conn"].notna().sum()), n_clusters_with_conn)
    return out


city_gdfs        = {}   # dedup'd site GeoDataFrame per city (EPSG:3035)
city_bndry       = {}   # boundary GeoDataFrame per city (EPSG:3035)
city_poly_full   = {}   # true administrative polygon (shapely, EPSG:3035)
city_poly        = {}   # analysis polygon (= poly_full for 3 cities;
                         # clipped to the queried disk for Ghent & Berlin)
city_sites_in    = {}   # sites inside the administrative boundary (subset of
                        # city_gdfs; the query disk is centred on the city but
                        # is not the city -- see the comment below)
city_meta        = {}   # area, site counts, density, truncation, per city

for city in CITY_NAMES:
    with open(f"{CS_DIR}/{city}_stations.json") as f:
        d = json.load(f)
    raw = gpd.GeoDataFrame(
        d["stations"],
        geometry=gpd.points_from_xy(
            [s["lon"] for s in d["stations"]],
            [s["lat"] for s in d["stations"]]
        ),
        crs="EPSG:4326"
    ).to_crs(PROJ_CRS)
    raw["power_kw"] = raw["tags"].apply(extract_max_power_kw)
    raw["n_conn"]   = raw["tags"].apply(n_connectors)
    n_raw = len(raw)

    sites = dedup_cluster(raw, DEDUP_RADIUS_M)
    city_gdfs[city] = sites

    bndry = gpd.read_file(f"{OSM_DIR}/{city}_boundary.geojson").to_crs(PROJ_CRS)
    city_bndry[city] = bndry
    poly_full = bndry.geometry.union_all()
    city_poly_full[city] = poly_full
    area_full_km2 = poly_full.area / 1e6   # true equal-area polygon area (EPSG:3035)

    # The truncation disk is the disk that Overpass actually queried: its centre
    # is the query centre recorded in the stations file, not the administrative
    # polygon's centroid. The two differ by 2.32 km in Ghent and 2.07 km in
    # Berlin, so taking the centroid clips away area that was queried while
    # retaining area that was not.
    q_centre_geo  = Point(d["center_lon"], d["center_lat"])
    q_centre_proj = gpd.GeoSeries([q_centre_geo], crs="EPSG:4326").to_crs(PROJ_CRS).iloc[0]
    r_used        = d["radius_m"]
    assert r_used == QUERY_RADIUS_M[city], (city, r_used, QUERY_RADIUS_M[city])
    query_disk    = q_centre_proj.buffer(r_used)
    poly_clip     = poly_full.intersection(query_disk)
    area_clip_km2 = poly_clip.area / 1e6
    pct_excluded  = 100 * (area_full_km2 - area_clip_km2) / area_full_km2
    city_poly[city] = poly_clip

    # Permanent check that the truncation disk really is the disk that produced
    # these stations: every retrieved node must lie inside it. Overpass measures
    # its `around` radius geodesically while distances here are in EPSG:3035, so
    # a 2% tolerance is allowed. A wrong centre fails this by a wide margin --
    # the administrative centroid leaves 8 Ghent, 17 Berlin, 5 Amsterdam and 134
    # Lisbon nodes outside its own disk.
    d_query = raw.geometry.distance(q_centre_proj)
    n_outside = int((d_query > r_used * 1.02).sum())
    assert n_outside == 0, (city, f"{n_outside} retrieved stations lie outside the "
                                  f"clipping disk -- wrong centre or wrong radius")

    # Sites inside the administrative boundary. The query disk is centred on the
    # city but is not the city: 17.4% of Ghent's sites and 46.3% of Lisbon's fall
    # outside the municipal polygon. Coverage legitimately uses every retrieved
    # site -- a station just outside the boundary still covers area inside it --
    # but every per-city rate (density, fast-charging share, power-tag
    # completeness) must count only the sites that are in the city, or it divides
    # one city's stations by another city's area.
    sites_in = sites[sites.geometry.within(poly_full)].copy()
    city_sites_in[city] = sites_in

    # Farthest polygon vertex from the query centre, reported in Sec. 3.2 to
    # justify which cities need the restriction.
    max_vertex_km = max(
        q_centre_proj.distance(Point(pt))
        for g in (poly_full.geoms if poly_full.geom_type == "MultiPolygon" else [poly_full])
        for pt in g.exterior.coords
    ) / 1000

    city_meta[city] = {
        "area_km2": round(area_full_km2, 1),
        "area_analysis_km2": round(area_clip_km2, 1),
        "pct_area_never_queried": round(max(pct_excluded, 0.0), 3),
        "query_radius_km": r_used / 1000,
        "max_vertex_from_query_centre_km": round(max_vertex_km, 1),
        "n_raw_nodes": n_raw,
        "n_sites": len(sites),
        "n_sites_in_boundary": len(sites_in),
        "density_per_km2": round(len(sites_in) / area_full_km2, 2),
    }

    print(f"{city.capitalize():12s}: {n_raw:5d} raw nodes -> {len(sites):5d} sites (dedup) "
          f"-> {len(sites_in):5d} inside boundary "
          f"| area={area_full_km2:7.1f} km2 | never queried={pct_excluded:4.1f}% "
          f"| max vertex={max_vertex_km:5.1f} km "
          f"| density={len(sites_in)/area_full_km2:5.2f}/km2 "
          f"| power known (in city): {int(sites_in['power_kw'].notna().sum())}/{len(sites_in)}")


fig, axes = plt.subplots(1, 5, figsize=(22, 5))

for ax, city, color in zip(axes, CITY_NAMES, COLORS):
    gdf   = city_gdfs[city]
    bndry = city_bndry[city]

    bndry.boundary.plot(ax=ax, color="black", linewidth=0.8)
    known_slow = gdf[(gdf["is_fast_known"] == False)]
    known_fast = gdf[gdf["is_fast_known"] == True]
    known_slow.plot(ax=ax, color=color, markersize=3, alpha=0.5, label="Standard / unknown power")
    known_fast.plot(ax=ax, color="gold", markersize=8, alpha=0.9,
                     marker="*", label="Fast (known power >=22kW)")

    ax.set_title(f"{city.capitalize()}", fontsize=13, fontweight="bold")
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.tick_params(labelsize=6)
    ax.set_aspect("equal")
    n_total = len(gdf)
    n_fast  = int(gdf["is_fast_known"].sum())
    ax.text(0.03, 0.97, "n={}\nfast={}".format(n_total, n_fast),
            transform=ax.transAxes, va="top", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.7))

handles = [Patch(color=COLORS[0], label="Standard EV station / power unknown"),
           Patch(color="gold",     label="Fast-charging (known power >= 22 kW)")]
fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=10,
           bbox_to_anchor=(0.5, -0.04))

plt.suptitle("EV Charging Infrastructure (deduplicated sites) - 5 European Cities (OpenStreetMap, ODbL 1.0)",
             fontsize=13, y=1.01)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/fig1_station_maps.pdf", bbox_inches="tight", dpi=150)
plt.show()
print("Saved -> fig1_station_maps.pdf")


def coverage_fraction(sites_gdf, poly, radius_m):
    """Fraction (0-1) of `poly` within `radius_m` of at least one site.

    The numerator always uses every retrieved site, including those outside the
    administrative boundary: a station 300 m beyond the city limit does cover
    area inside it. Two denominators are reported:
      * city_poly[city]      -- administrative polygon intersected with the disk
                                that was actually queried (identical to the full
                                polygon for Amsterdam, Barcelona and Lisbon);
      * city_poly_full[city] -- full administrative polygon, in which the
                                never-queried strip of Ghent and Berlin counts
                                as uncovered.
    """
    buffers   = sites_gdf.geometry.buffer(radius_m)
    covered   = unary_union(buffers)
    intersect = covered.intersection(poly)
    return intersect.area / poly.area

coverage_results      = {}   # denominator: queried analysis polygon
coverage_results_full = {}   # denominator: full administrative polygon

print("Coverage over the queried analysis polygon (EPSG:3035):")
for city in CITY_NAMES:
    coverage_results[city] = {r: round(100*coverage_fraction(city_gdfs[city], city_poly[city], r), 2)
                              for r in RANGES_M}
    print(f"  {city.capitalize():12s} " + "  ".join(f"R={r}m:{coverage_results[city][r]:.1f}%" for r in RANGES_M))

print("\nCoverage over the full administrative polygon (never-queried area counted as gap):")
for city in CITY_NAMES:
    coverage_results_full[city] = {r: round(100*coverage_fraction(city_gdfs[city], city_poly_full[city], r), 2)
                                   for r in RANGES_M}
    print(f"  {city.capitalize():12s} " + "  ".join(f"R={r}m:{coverage_results_full[city][r]:.1f}%" for r in RANGES_M))

print("\nDone.")


fig, ax = plt.subplots(figsize=(8, 5))

for city, color in zip(CITY_NAMES, COLORS):
    vals = [coverage_results[city][r] for r in RANGES_M]
    ax.plot([r/1000 for r in RANGES_M], vals, "o-",
            color=color, label=city.capitalize(), linewidth=2, markersize=5)

ax.axvline(x=2.0, color="gray", linestyle="--", alpha=0.6, label="R = 2 km (reference)")
ax.axhline(y=95,  color="gray", linestyle=":",  alpha=0.6, label="95% coverage threshold")
ax.set_xlabel("Drone recharging range, R (km)", fontsize=12)
ax.set_ylabel("Analysis-area covered (%)", fontsize=12)
ax.set_title("EV Station Coverage vs Drone Range (EPSG:3035, deduplicated sites)", fontsize=12)
ax.legend(fontsize=10); ax.grid(True, alpha=0.3)
ax.set_xlim(0, RANGES_M[-1]/1000 + 0.3)
ax.set_ylim(0, 105)

plt.tight_layout()
plt.savefig(f"{FIG_DIR}/fig2_coverage_curves.pdf", bbox_inches="tight", dpi=150)
plt.show()
print("Saved -> fig2_coverage_curves.pdf")


R_REF = 2000   # metres

fig, axes = plt.subplots(1, 5, figsize=(22, 5))

for ax, city, color in zip(axes, CITY_NAMES, COLORS):
    gdf   = city_gdfs[city]
    poly  = city_poly[city]

    buffers   = unary_union(gdf.geometry.buffer(R_REF))
    covered   = buffers.intersection(poly)
    uncovered = poly.difference(buffers)

    gpd.GeoSeries([covered],   crs=PROJ_CRS).plot(ax=ax, color="#A5D6A7", alpha=0.8)
    gpd.GeoSeries([uncovered], crs=PROJ_CRS).plot(ax=ax, color="#FFCDD2", alpha=0.8)
    city_bndry[city].boundary.plot(ax=ax, color="black", linewidth=0.8)
    if city_meta[city]["pct_area_never_queried"] > 0:
        gpd.GeoSeries([city_poly_full[city].difference(poly)], crs=PROJ_CRS).plot(
            ax=ax, color="#9E9E9E", alpha=0.5, hatch="///")
    gdf.plot(ax=ax, color=color, markersize=2, alpha=0.6)

    pct = coverage_results[city][R_REF]
    ax.set_title(f"{city.capitalize()}", fontsize=13, fontweight="bold")
    txt = f"{pct:.1f}%\ncovered"
    if city_meta[city]["pct_area_never_queried"] > 0:
        txt += f"\n({city_meta[city]['pct_area_never_queried']:.1f}% grey =\nnever queried)"
    ax.text(0.03, 0.97, txt, transform=ax.transAxes,
            va="top", fontsize=8, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.8))
    ax.tick_params(labelsize=6)
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_aspect("equal")

handles = [Patch(color="#A5D6A7", label="Covered (within 2 km of an EV station)"),
           Patch(color="#FFCDD2", label="Gap area (no EV station within 2 km)"),
           Patch(color="#9E9E9E", alpha=0.5, hatch="///",
                 label="Outside the queried disk (Ghent, Berlin)")]
fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=9,
           bbox_to_anchor=(0.5, -0.06))

plt.suptitle("EV Station Coverage at R = 2 km Drone Range (EPSG:3035, deduplicated sites)",
             fontsize=13, y=1.01)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/fig3_coverage_maps_2km.pdf", bbox_inches="tight", dpi=150)
plt.show()
print("Saved -> fig3_coverage_maps_2km.pdf")


fig, axes = plt.subplots(1, 2, figsize=(13, 4))

# One distance per site *inside the city*, to its nearest neighbour among *all*
# retrieved sites. Restricting the neighbour set to the city as well would put a
# spurious long edge on every station near the boundary; restricting neither
# would report distances for stations that are not in the city at all.
nn_data = {}
for city, color in zip(CITY_NAMES, COLORS):
    all_xy = np.array([(p.x, p.y) for p in city_gdfs[city].geometry])
    in_xy  = np.array([(p.x, p.y) for p in city_sites_in[city].geometry])
    tree   = KDTree(all_xy)
    dists, _ = tree.query(in_xy, k=2)    # k=2: the site itself + nearest neighbour
    nn_dists = dists[:, 1] / 1000        # metres -> km (true metres, EPSG:3035)
    nn_data[city] = nn_dists

    sorted_d = np.sort(nn_dists)
    cdf = np.arange(1, len(sorted_d)+1) / len(sorted_d)
    axes[0].plot(sorted_d, cdf * 100, color=color, label=city.capitalize(), linewidth=2)

    axes[1].hist(nn_dists, bins=40, alpha=0.5, color=color, label=city.capitalize(),
                 density=True, range=(0, 3))

for ax in axes:
    ax.axvline(x=1.0, color="gray", linestyle="--", alpha=0.6, label="1 km" if ax==axes[0] else "")
    ax.axvline(x=2.0, color="gray", linestyle=":",  alpha=0.6, label="2 km" if ax==axes[0] else "")
    ax.set_xlabel("Nearest-neighbour distance (km)", fontsize=11)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9)

axes[0].set_ylabel("Cumulative sites (%)", fontsize=11)
axes[0].set_title("CDF of Inter-Station Distances (EPSG:3035, dedup'd)", fontsize=12)
axes[1].set_ylabel("Density", fontsize=11)
axes[1].set_title("Distribution of Nearest-Neighbour Distances", fontsize=12)

plt.tight_layout()
plt.savefig(f"{FIG_DIR}/fig4_nn_distances.pdf", bbox_inches="tight", dpi=150)
plt.show()
print("Saved -> fig4_nn_distances.pdf")

print("\nMedian / P95 nearest-neighbour distance per city:")
for city in CITY_NAMES:
    print(f"  {city.capitalize():12s}: median={np.median(nn_data[city])*1000:.0f} m   "
          f"p95={np.percentile(nn_data[city],95)*1000:.0f} m   "
          f"pct<=500m={100*np.mean(nn_data[city]<=0.5):.1f}%")


city_labels = [c.capitalize() for c in CITY_NAMES]

n_total   = [city_meta[c]["n_sites_in_boundary"] for c in CITY_NAMES]
n_fast    = [int(city_sites_in[c]["is_fast_known"].sum()) for c in CITY_NAMES]
cov_1km   = [coverage_results[c][1000] for c in CITY_NAMES]
cov_2km   = [coverage_results[c][2000] for c in CITY_NAMES]
density   = [city_meta[c]["density_per_km2"] for c in CITY_NAMES]
median_nn = [np.median(nn_data[c])*1000 for c in CITY_NAMES]

fig, axes = plt.subplots(2, 3, figsize=(16, 9))

def bar(ax, vals, title, ylabel, fmt="{:.0f}"):
    bars = ax.bar(city_labels, vals, color=COLORS, edgecolor="white", linewidth=0.5)
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=10)
    ax.tick_params(axis="x", rotation=15)
    ax.grid(axis="y", alpha=0.3)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, b.get_height() + max(vals)*0.01,
                fmt.format(v), ha="center", va="bottom", fontsize=9)

bar(axes[0,0], n_total,   "EV Sites Inside City Boundary",      "Count")
bar(axes[0,1], n_fast,    "Fast-Charging Sites (known >=22kW)", "Count")
bar(axes[0,2], density,   "Station Density (in-city sites)",    "Sites / km²", "{:.2f}")
bar(axes[1,0], cov_1km,   "Coverage at R = 1 km",        "Analysis area covered (%)", "{:.1f}")
bar(axes[1,1], cov_2km,   "Coverage at R = 2 km",        "Analysis area covered (%)", "{:.1f}")
bar(axes[1,2], median_nn, "Median Inter-Station Distance", "Distance (m)")

plt.suptitle("Cross-City EV Infrastructure Comparison for Drone Recharging",
             fontsize=13, y=1.01)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/fig6_city_comparison.pdf", bbox_inches="tight", dpi=150)
plt.show()
print("Saved -> fig6_city_comparison.pdf")


rows = []
for city in CITY_NAMES:
    meta    = city_meta[city]
    all_gdf = city_gdfs[city]        # every retrieved site (used for coverage)
    in_gdf  = city_sites_in[city]    # sites inside the administrative boundary
    n_in          = len(in_gdf)
    n_power_in    = int(in_gdf["power_kw"].notna().sum())
    n_fast_in     = int(in_gdf["is_fast_known"].sum())
    rows.append({
        "City":                 city.capitalize(),
        "Admin area (km2)":     meta["area_km2"],
        "Analysis area (km2)":  meta["area_analysis_km2"],
        "Never queried (%)":    meta["pct_area_never_queried"],
        "Raw OSM nodes":        meta["n_raw_nodes"],
        "Sites (dedup)":        meta["n_sites"],
        "Sites in city":        n_in,
        "Power tagged":         n_power_in,
        "Power tagged (%)":     round(100*n_power_in/n_in, 1),
        "Fast sites (>=22kW)":  n_fast_in,
        "Fast share (%)":       round(100*n_fast_in/n_power_in, 1) if n_power_in else float("nan"),
        "Density (/km2)":       meta["density_per_km2"],
        "Median NN (m)":        round(np.median(nn_data[city])*1000),
        "Cov. R=1km (%)":       coverage_results[city][1000],
        "Cov. R=2km (%)":       coverage_results[city][2000],
        "Cov. R=3km (%)":       coverage_results[city][3000],
        "Cov. R=2km full (%)":  coverage_results_full[city][2000],
    })

df_table = pd.DataFrame(rows)
print(df_table.to_string(index=False))
df_table.to_csv(f"{FIG_DIR}/table1_summary.csv", index=False)

# LaTeX export: statistics-as-rows / cities-as-columns (transposed relative to
# df_table) + \footnotesize. The natural cities-as-rows orientation has 17
# columns and overflows the elsarticle preprint text width; transposing to 6
# columns fits cleanly without shrinking numbers to an illegible size.
#
# Two denominators appear in this table and the footnote says which is which:
# every per-city *rate* (density, power-tag completeness, fast share) counts
# only the sites inside the administrative boundary, because the Overpass query
# disk is centred on the city but extends beyond it; every *coverage* figure
# uses all retrieved sites in the numerator, since a station just outside the
# boundary still covers area inside it.
stats_order = [
    ("Administrative area (km$^2$)",          "Admin area (km2)",    "%.1f"),
    ("Analysis area, queried (km$^2$)",       "Analysis area (km2)", "%.1f"),
    ("Area never queried (\%)",               "Never queried (%)",   "%.1f"),
    ("Raw OSM nodes retrieved",               "Raw OSM nodes",       "%d"),
    ("Sites after deduplication",             "Sites (dedup)",       "%d"),
    ("\quad of which inside the city",        "Sites in city",       "%d"),
    ("In-city sites with a power tag",        "Power tagged",        "%d"),
    ("\quad as \% of in-city sites",          "Power tagged (%)",    "%.1f"),
    ("Fast sites, $\geq$\,22\,kW",            "Fast sites (>=22kW)", "%d"),
    ("\quad as \% of power-tagged sites",     "Fast share (%)",      "%.1f"),
    ("Density (in-city sites/km$^2$)",        "Density (/km2)",      "%.2f"),
    ("Median NN distance (m)",                "Median NN (m)",       "%d"),
    ("Coverage $R=1$\,km (\%)",               "Cov. R=1km (%)",      "%.1f"),
    ("Coverage $R=2$\,km (\%)",               "Cov. R=2km (%)",      "%.1f"),
    ("Coverage $R=3$\,km (\%)",               "Cov. R=3km (%)",      "%.1f"),
    ("Coverage $R=2$\,km, full polygon (\%)", "Cov. R=2km full (%)", "%.1f"),
]

lines = []
lines.append("\\begin{table}[htbp]")
lines.append("\\caption{EV charging infrastructure and drone recharging coverage by city "
             "(deduplicated sites, EPSG:3035).}")
lines.append("\\label{tab:infrastructure_summary}")
lines.append("\\centering")
lines.append("\\footnotesize")
lines.append("\\begin{tabular}{l" + "r" * len(CITY_NAMES) + "}")
lines.append("\\toprule")
lines.append("Statistic & " + " & ".join(c.capitalize() for c in CITY_NAMES) + " \\\\")
lines.append("\\midrule")
for label, key, fmt in stats_order:
    vals = [fmt % df_table.loc[df_table["City"] == c.capitalize(), key].values[0] for c in CITY_NAMES]
    lines.append(f"{label} & " + " & ".join(vals) + " \\\\")
    if key in ("Never queried (%)", "Fast share (%)", "Median NN (m)"):
        lines.append("\\addlinespace")
lines.append("\\bottomrule")
lines.append("\\end{tabular}")
lines.append("")
lines.append("\\vspace{2pt}")
lines.append("\\begin{minipage}{\\linewidth}\\footnotesize")
lines.append("Two denominators appear in this table. Rates---density, power-tag "
             "completeness and fast-charging share---count only the sites that fall "
             "inside the administrative boundary, because the circular Overpass query "
             "is centred on the city but extends past it. Coverage rows use every "
             "retrieved site in the numerator, since a station just outside the "
             "boundary still covers area inside it, over the analysis area (the "
             "administrative polygon intersected with the queried disk); the last row "
             "gives coverage over the full administrative polygon, in which the "
             "never-queried strip of Ghent and Berlin receives no stations of its "
             "own and is covered only where stations inside the disk reach into it. "
             "The two "
             "coincide for Amsterdam, Barcelona and Lisbon, whose polygons lie entirely "
             "within their queried disk.")
lines.append("\\end{minipage}")
lines.append("\\end{table}")
latex = "\n".join(lines) + "\n"
with open(f"{FIG_DIR}/table1_summary.tex", "w") as f:
    f.write(latex)
print("\nLaTeX table saved -> table1_summary.tex")


GRID_SPACING_M = 150
R_SETCOVER = 1000
GRID_OFFSETS = [0.0, 0.2, 0.4, 0.6, 0.8]   # fractions of GRID_SPACING_M
REACH_FRACTIONS = [0.90, 0.95]             # points on the reach-pads curve reported besides the maximum

# Why the grid origin is swept.
#
# Greedy set cover on a dense network breaks a great many ties, and it breaks them
# by whichever candidate the loop happens to reach first. Move the evaluation grid
# by a few tens of metres and a different site wins a tie, and the chain of later
# choices changes with it. The COVERAGE the procedure reaches is stable -- it is a
# property of the station geometry -- but the NUMBER OF PADS is not, and the cost
# table is proportional to it. We therefore sweep five grid origins and report the range.
#
# Why the whole curve is kept.
#
# The greedy runs until no remaining site adds a single grid cell (no coverage target),
# and records the cells each selected pad adds. The last pads add very little: in some
# cities the final ten add one 150 m cell each. A pad count "to the maximum" is therefore
# dominated by a tail of near-useless pads, so we also report the number of pads needed
# to reach 90% and 95% of the maximum reach.

def greedy_setcover(poly, site_xy, offset_frac):
    minx, miny, maxx, maxy = poly.bounds
    off = offset_frac * GRID_SPACING_M
    xs = np.arange(minx + off, maxx, GRID_SPACING_M)
    ys = np.arange(miny + off, maxy, GRID_SPACING_M)
    grid_pts = [Point(x, y) for x in xs for y in ys]
    grid_pts = [p for p in grid_pts if poly.contains(p)]
    grid_xy = np.array([(p.x, p.y) for p in grid_pts])
    n_grid = len(grid_xy)
    if n_grid == 0:
        return None
    site_covers = []
    for sx, sy in site_xy:
        d2 = (grid_xy[:, 0]-sx)**2 + (grid_xy[:, 1]-sy)**2
        site_covers.append(d2 <= R_SETCOVER**2)
    covered = np.zeros(n_grid, dtype=bool)
    gains = []
    remaining = set(range(len(site_xy)))
    while remaining:
        best_site, best_gain = None, -1
        for i in remaining:
            gain = np.sum(site_covers[i] & ~covered)
            if gain > best_gain:
                best_gain = gain
                best_site = i
        if best_gain <= 0:
            break
        covered |= site_covers[best_site]
        gains.append(int(best_gain))
        remaining.discard(best_site)
    return gains, n_grid


def pads_for_fraction(gains, frac):
    """Smallest number of pads whose cumulative gain reaches frac of the final reach."""
    cum = np.cumsum(gains)
    return int(np.searchsorted(cum, frac * cum[-1]) + 1)


setcover_results = {}
curve_rows = []
for city in CITY_NAMES:
    # Same denominator as the coverage analysis (city_poly, i.e. clipped to the
    # queried disk for Ghent and Berlin). Running the set cover over the full
    # administrative polygon while reporting coverage over the clipped one mixes
    # two different areas: the never-queried strip holds no stations by
    # construction, so no subset of sites can ever cover it and the "% of sites
    # needed" is inflated for exactly the two cities that are truncated.
    poly = city_poly[city]
    gdf = city_gdfs[city]
    site_xy = np.array([(p.x, p.y) for p in gdf.geometry])
    n_sites = len(site_xy)

    runs = [greedy_setcover(poly, site_xy, f) for f in GRID_OFFSETS]
    runs = [r for r in runs if r is not None]
    pads = [len(g) for g, _ in runs]
    covs = [100*sum(g)/n for g, n in runs]
    gains0, n_grid = runs[0]

    res = {
        "n_sites_total": n_sites,
        "n_grid_points": n_grid,
        "grid_offsets_frac": GRID_OFFSETS,
        "stop_rule": "until no remaining site adds a grid cell",
        "n_sites_chosen": len(gains0),
        "n_sites_chosen_min": int(min(pads)),
        "n_sites_chosen_max": int(max(pads)),
        "pct_sites_needed": round(100*len(gains0)/n_sites, 1),
        "pct_sites_needed_min": round(100*min(pads)/n_sites, 1),
        "pct_sites_needed_max": round(100*max(pads)/n_sites, 1),
        "pct_grid_covered": round(covs[0], 1),
        "pct_grid_covered_min": round(min(covs), 1),
        "pct_grid_covered_max": round(max(covs), 1),
    }
    for fr in REACH_FRACTIONS:
        tag = f"{round(100*fr)}"
        k = [pads_for_fraction(g, fr) for g, _ in runs]
        cov_k = [100*np.cumsum(g)[kk-1]/n for (g, n), kk in zip(runs, k)]
        res[f"pads_reach{tag}"] = k[0]
        res[f"pads_reach{tag}_min"] = int(min(k))
        res[f"pads_reach{tag}_max"] = int(max(k))
        res[f"pct_sites_reach{tag}_min"] = round(100*min(k)/n_sites, 1)
        res[f"pct_sites_reach{tag}_max"] = round(100*max(k)/n_sites, 1)
        res[f"pct_grid_covered_reach{tag}"] = round(cov_k[0], 1)
    res["last10_pad_gains_cells"] = gains0[-10:]
    res["cell_km2"] = GRID_SPACING_M**2 / 1e6
    setcover_results[city] = res
    cum = np.cumsum(gains0)
    for j, (g, c) in enumerate(zip(gains0, cum), start=1):
        curve_rows.append({"city": city, "pad_rank": j, "cells_added": g,
                           "pct_analysis_area": round(100*c/n_grid, 3),
                           "pct_of_final_reach": round(100*c/cum[-1], 3)})
    print(f"{city.capitalize():12s}: {min(pads):4d}-{max(pads):<4d} of {n_sites:4d} sites "
          f"({100*min(pads)/n_sites:4.1f}-{100*max(pads)/n_sites:4.1f}%) across {len(runs)} grid origins, "
          f"reaching {min(covs):5.1f}-{max(covs):5.1f}% of the analysis area; "
          f"90% of that reach with {res['pads_reach90_min']}-{res['pads_reach90_max']} pads")

with open(f"{FIG_DIR}/setcover_results.json", "w") as f:
    json.dump(setcover_results, f, indent=2)
pd.DataFrame(curve_rows).to_csv(f"{FIG_DIR}/setcover_curve.csv", index=False)
print("\nSaved -> setcover_results.json, setcover_curve.csv")


R_GAP = 2000   # metres, the reference radius of Figure 3 and of Section 6.2

gap_rows = []
for city in CITY_NAMES:
    poly  = city_poly[city]
    gdf   = city_gdfs[city]
    served = unary_union([g.buffer(R_GAP) for g in gdf.geometry])
    gaps   = poly.difference(served)
    parts  = list(gaps.geoms) if hasattr(gaps, "geoms") else ([gaps] if not gaps.is_empty else [])
    parts.sort(key=lambda g: g.area, reverse=True)

    # Bearings are measured from the query centre, which is the point the Overpass
    # `around` disk is centred on and therefore the natural origin for "north-east
    # of the study area". Reported in geographic coordinates so a reader can put
    # them on a map.
    with open(f"{CS_DIR}/{city}_stations.json") as f:
        dmeta = json.load(f)
    q_geo  = Point(dmeta["center_lon"], dmeta["center_lat"])
    q_proj = gpd.GeoSeries([q_geo], crs="EPSG:4326").to_crs(PROJ_CRS).iloc[0]

    for rank, g in enumerate(parts[:5], start=1):
        c = g.centroid
        c_geo = gpd.GeoSeries([c], crs=PROJ_CRS).to_crs("EPSG:4326").iloc[0]
        dx, dy = c.x - q_proj.x, c.y - q_proj.y
        bearing = (math.degrees(math.atan2(dx, dy)) + 360.0) % 360.0   # 0 = north, clockwise
        gap_rows.append({
            "city": city, "rank": rank,
            "area_km2": round(g.area / 1e6, 2),
            "pct_of_city_gap": round(100 * g.area / gaps.area, 1) if gaps.area > 0 else None,
            "centroid_lat": round(c_geo.y, 4), "centroid_lon": round(c_geo.x, 4),
            "bearing_deg": round(bearing, 0),
            "distance_km": round(math.hypot(dx, dy) / 1000.0, 1),
        })

gap_df = pd.DataFrame(gap_rows)
gap_df.to_csv(f"{FIG_DIR}/gap_analysis.csv", index=False)
print(f"Coverage gaps at R = {R_GAP/1000:.0f} km over the analysis area, five largest per city:")
print(gap_df.to_string(index=False))
print("\nSaved -> gap_analysis.csv")


fig, axes = plt.subplots(1, 5, figsize=(22, 4))

power_bins = [0, 3.7, 7.4, 11, 22, 50, 150, 350]
power_labels = ["<=3.7kW\n(slow)", "3.7-7.4", "7.4-11", "11-22",
                "22-50\n(fast)", "50-150\n(rapid)", ">150kW\n(ultra)"]
power_colors = ["#BBDEFB","#64B5F6","#1E88E5","#0D47A1",
                "#FFA000","#E65100","#B71C1C"]

for ax, city, color in zip(axes, CITY_NAMES, COLORS):
    gdf = city_gdfs[city]
    known = gdf["power_kw"].dropna()   # genuine power tags only (see extract_max_power_kw)

    counts = []
    for lo, hi in zip(power_bins[:-1], power_bins[1:]):
        counts.append(((known >= lo) & (known < hi)).sum())

    bars = ax.bar(range(len(counts)), counts, color=power_colors, edgecolor="white")
    ax.set_xticks(range(len(power_labels)))
    ax.set_xticklabels(power_labels, fontsize=6.5, rotation=25)
    ax.set_title(f"{city.capitalize()}", fontsize=11, fontweight="bold")
    ax.set_ylabel("Sites" if city == "ghent" else "")
    ax.grid(axis="y", alpha=0.3)
    known_pct = len(known) / len(gdf) * 100
    ax.text(0.98, 0.97, f"Power data:\n{known_pct:.0f}% of sites",
            transform=ax.transAxes, ha="right", va="top", fontsize=7,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.7))

plt.suptitle("Charging Power Distribution at EV Sites (real power tags only)",
             fontsize=13, y=1.02)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/fig5_power_distribution.pdf", bbox_inches="tight", dpi=150)
plt.show()
print("Saved -> fig5_power_distribution.pdf")


BATT_TOPUP_WH  = 137.1      # 50% top-up
BATT_FULL_WH   = 274.2
P_BATT_MAX_W   = 383.9      # DJI TB60 charge-acceptance limit (see markdown above)

# The calibration window, and why the full-charge row is not an extrapolation of it.
#
# P_BATT_MAX_W comes from one DJI specification point: the BS60 charges two TB60
# packs from 20% to 90% in 30 minutes at 220-240 V, i.e. 191.9 Wh per pack in 0.5 h.
# The SAME specification sheet publishes the other point -- 60 minutes for a full
# charge at the same voltage -- and 274.2 Wh at 383.9 W would be 42.9 minutes, 28%
# faster than the manufacturer's own figure. The discrepancy is not an error in
# either number: above roughly 90% state of charge the pack enters constant-voltage
# taper and its current falls, so the average power over a full charge is well below
# the average over the 20-90% window. The linear model is calibrated in that window
# and is not valid outside it, so the table reports the manufacturer's measured
# figure for a full charge instead of extrapolating into the taper.
#
# Verified against DJI's Matrice 300 RTK support page (BS60 specifications):
#   220-240 V: 60 min full, 30 min 20%-90%, rated output 992 W
#   100-120 V: 70 min full, 40 min 20%-90%, rated output 750 W
# Two packs at 383.9 W draw 767.8 W, inside the 992 W the station supplies at
# 220-240 V. At 110-120 V the same window gives 287.9 W per pack and a 50% top-up
# of 28.6 minutes; the European figure is the one used throughout.
DJI_FULL_CHARGE_MIN_220V = 60.0
P_BATT_MAX_W_110V        = BATT_TOPUP_WH * 1.4 / (40.0/60.0)   # 191.9 Wh in 40 min

scenarios = [
    {"charger": "AC Slow (3.7 kW)",     "power_kw": 3.7,  "note": "Typical residential EV"},
    {"charger": "AC Fast (11 kW)",       "power_kw": 11.0, "note": "Public AC type 2"},
    {"charger": "AC Fast (22 kW)",       "power_kw": 22.0, "note": "Public AC fast"},
    {"charger": "DC Rapid (50 kW)",      "power_kw": 50.0, "note": "CCS/CHAdeMO rapid"},
    {"charger": "DC Ultra (150 kW)",     "power_kw": 150.0,"note": "DC ultra-rapid"},
]

rows = []
for s in scenarios:
    eff = 0.90
    p_charger_eff = s["power_kw"] * 1000 * eff
    p_eff = min(p_charger_eff, P_BATT_MAX_W)   # battery-limited, not charger-limited
    t_topup = BATT_TOPUP_WH / (p_eff / 3600) / 60
    t_20_90 = (BATT_TOPUP_WH * 1.4) / (p_eff / 3600) / 60      # the calibrated window
    rows.append({
        "Charger type":       s["charger"],
        "Power (kW)":         s["power_kw"],
        "Battery-limited":    p_charger_eff > P_BATT_MAX_W,
        "50% top-up (min)":   round(t_topup, 1),
        "20-90% (min)":       round(t_20_90, 1),
        "Full charge (min)":  DJI_FULL_CHARGE_MIN_220V,
        "Note":               s["note"],
    })

df_time = pd.DataFrame(rows)
print(df_time.to_string(index=False))
print(f"\nExtrapolating the calibrated power to a full charge would give "
      f"{BATT_FULL_WH/(P_BATT_MAX_W/3600)/60:.1f} min against the manufacturer's "
      f"{DJI_FULL_CHARGE_MIN_220V:.0f} min: the model is reported only inside its window.")
print(f"At 110-120 V the same window gives {P_BATT_MAX_W_110V:.1f} W per pack and a 50% top-up of "
      f"{BATT_TOPUP_WH/(P_BATT_MAX_W_110V/3600)/60:.1f} min.")
df_time.to_csv(f"{FIG_DIR}/table2_charging_times.csv", index=False)

df_time_out = df_time.drop(columns=["Battery-limited"])
latex_body = df_time_out.to_latex(index=False, float_format="%.1f", escape=True)
latex_t = (
    "\\begin{table}\n"
    "\\caption{Estimated drone recharging times for {DJI} Matrice 300 {RTK} (274.2\\,Wh battery) "
    "at EV charging stations. The 50\\% top-up and 20--90\\% columns are capped by the battery's "
    "own charge-acceptance limit (383.9\\,W at 220--240\\,V, derived from the {DJI} {BS60} "
    "specification) at 90\\% charging efficiency. The full-charge column is {DJI}'s own published "
    "figure, not an extrapolation: above $\\sim$90\\% state of charge the pack tapers under "
    "constant voltage and the linear model, calibrated on the 20--90\\% window, does not apply "
    "(extrapolating it would give 42.9\\,min against the manufacturer's 60).}\n"
    "\\label{tab:charging_times}\n"
    "\\footnotesize\n"
    + latex_body +
    "\\end{table}\n"
)
with open(f"{FIG_DIR}/table2_charging_times.tex", "w") as f:
    f.write(latex_t)
print("\nLaTeX table saved -> table2_charging_times.tex")
n_batt_limited = int(df_time["Battery-limited"].sum())
print(f"\nAll {n_batt_limited} of {len(df_time)} scenarios are battery-limited, not charger-limited: "
      f"charging time is essentially CONSTANT across charger power levels.")



print('COVERAGE_NB_DONE', flush=True)
