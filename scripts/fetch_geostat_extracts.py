#!/usr/bin/env python3
"""
Rebuild the five city extracts of the Eurostat Census 2021 population grid that
scripts/paper3_population_coverage.py reads (data/raw/population/).

Source: Eurostat, GISCO, "Census 2021 population grid", version 3 (data received
22 January 2025, labelled final; archive dated 19 June 2026),
  https://gisco-services.ec.europa.eu/census/2021/Eurostat_Census-GRID_2021_V3.zip
member Eurostat_Census-GRID_2021_V3/ESTAT_Census_2021_V3.csv (CRC-32 54cdc404,
339,625,996 bytes uncompressed). (c) European Union; re-use is authorised provided the
source is acknowledged (https://ec.europa.eu/eurostat/web/main/about-us/policies/copyright).

Modifications made to the source, as the licence requires them to be stated: only the
1 km cells whose lower-left corner lies in a rectangle around each city are kept, and
only the columns GRD_ID, T (total population), LAND_SURFACE, POPULATED and CNTR_ID
(multiple country codes joined with ';'); rows are sorted by GRD_ID.

The rectangles are in EPSG:3035 metres, [xmin, ymin, xmax, ymax], and contain each
city's administrative polygon with at least 1 km to spare (the coverage script asserts it).

Usage, from the repository root:
  python3 scripts/fetch_geostat_extracts.py            # downloads the archive (566 MB)
  python3 scripts/fetch_geostat_extracts.py --zip PATH # uses a local copy
Both write data/raw/population/geostat2021_v3_<city>.csv and compare their SHA-256 with
the values below, which are those of the files used in the paper.
"""
import argparse, hashlib, io, os, re, sys, tempfile, urllib.request, zipfile

URL = "https://gisco-services.ec.europa.eu/census/2021/Eurostat_Census-GRID_2021_V3.zip"
MEMBER = "Eurostat_Census-GRID_2021_V3/ESTAT_Census_2021_V3.csv"
MEMBER_CRC = 0x54CDC404
BBOX = {
    "ghent":     (3870000, 3114000, 3893000, 3140000),
    "amsterdam": (3961000, 3251000, 3988000, 3272000),
    "barcelona": (3654000, 2057000, 3671000, 2076000),
    "berlin":    (4530000, 3252000, 4578000, 3292000),
    "lisbon":    (2656000, 1943000, 2673000, 1956000),
}
SHA256 = {
    "ghent":     "52d2ca7a73f7defffcdf7fe90dc4018d2a25a5597a8f308e5b4246d4f400139f",
    "amsterdam": "69c9699a508d1f65f7c7d6d10dd98459145d940930bb42b8faf123595119ccc7",
    "barcelona": "23e72960ee78eb5d5cf26680ac4d1595921e2f1b99e9ba6aff90058378236c03",
    "berlin":    "e1709abe5338a05da0ba4b1dd18a81ec55bb1147894e5a44ad0544f48a391f5b",
    "lisbon":    "3f8e873a3f247f88bbc60b79cc1ac34a662fb730189989e14cec46a6509a0787",
}
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "data", "raw", "population")
CODE = re.compile(r'^"?CRS3035RES1000mN(\d+)E(\d+)')


def extract(zip_path):
    keep = {c: [] for c in BBOX}
    with zipfile.ZipFile(zip_path) as z:
        info = z.getinfo(MEMBER)
        if info.CRC != MEMBER_CRC:
            sys.exit(f"unexpected archive member (CRC {info.CRC:08x}); the source has changed")
        with z.open(MEMBER) as raw:            # zipfile verifies the CRC while reading
            lines = io.TextIOWrapper(raw, encoding="utf-8", newline="")
            header = next(lines).rstrip("\r\n").replace('"', "").split(",")
            iT, iL, iP, iC = (header.index(k) for k in ("T", "LAND_SURFACE", "POPULATED", "CNTR_ID"))
            for line in lines:
                line = line.rstrip("\n").replace("\r", "")
                m = CODE.match(line)
                if not m:
                    continue
                y, x = int(m.group(1)), int(m.group(2))
                for city, (x0, y0, x1, y1) in BBOX.items():
                    if x0 <= x < x1 and y0 <= y < y1:
                        a = line.split(",")
                        keep[city].append(",".join([a[0].replace('"', ""), a[iT], a[iL], a[iP],
                                                    ";".join(a[iC:]).replace('"', "")]))
    os.makedirs(OUT, exist_ok=True)
    ok = True
    for city, rows in keep.items():
        data = ("GRD_ID,T,LAND_SURFACE,POPULATED,CNTR_ID\n" + "\n".join(sorted(rows)) + "\n").encode()
        path = os.path.join(OUT, f"geostat2021_v3_{city}.csv")
        open(path, "wb").write(data)
        h = hashlib.sha256(data).hexdigest()
        same = h == SHA256[city]
        ok &= same
        print(f"{city:10s} {len(rows):5d} cells  sha256 {h[:16]}…  {'matches the paper' if same else 'DIFFERS'}")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", help="local copy of Eurostat_Census-GRID_2021_V3.zip")
    args = ap.parse_args()
    if args.zip:
        ok = extract(args.zip)
    else:
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "grid.zip")
            print(f"downloading {URL} ...")
            urllib.request.urlretrieve(URL, path)
            ok = extract(path)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
