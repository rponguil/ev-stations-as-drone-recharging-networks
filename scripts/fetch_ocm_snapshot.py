#!/usr/bin/env python3
"""
Download the Open Charge Map (OCM) snapshot used by the data-source sensitivity
check (scripts/paper3_source_sensitivity.py).

OCM is a second, independent register of EV charging points. It is NOT
redistributed here: part of it comes from providers whose licences do not allow
redistribution (e.g. CC BY-NC-SA 3.0, or redistribution by agreement). The
SHA-256 of the five files used in the paper are recorded at the end of
CHECKSUMS.sha256; a fresh download will differ from them, because OCM changes
over time, and the paper's numbers are those in
data/processed/paper3/source_sensitivity.csv.

The OCM API needs a free key (https://openchargemap.org/site/develop/api).
Usage:
    OCM_API_KEY=<key> python3 scripts/fetch_ocm_snapshot.py
Writes data/thirdparty/ocm/<city>_ocm.json, one per city, with the same query
centre and radius as the OpenStreetMap snapshot in data/raw/charging_stations/.
"""
import json, os, sys, time, urllib.request
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CITIES = ["ghent", "amsterdam", "barcelona", "berlin", "lisbon"]


def main():
    key = os.environ.get("OCM_API_KEY")
    if not key:
        sys.exit("set OCM_API_KEY (free key from https://openchargemap.org/site/develop/api)")
    out = ROOT / "data" / "thirdparty" / "ocm"
    out.mkdir(parents=True, exist_ok=True)
    for city in CITIES:
        d = json.load(open(ROOT / "data" / "raw" / "charging_stations" / f"{city}_stations.json"))
        url = ("https://api.openchargemap.io/v3/poi?output=json"
               f"&latitude={d['center_lat']}&longitude={d['center_lon']}"
               f"&distance={d['radius_m'] / 1000}&distanceunit=KM"
               "&maxresults=10000&compact=true&verbose=false")
        req = urllib.request.Request(url, headers={"X-API-Key": key, "User-Agent": "research-client"})
        pois = json.load(urllib.request.urlopen(req, timeout=120))
        json.dump({"city": d["city"], "source": "Open Charge Map API v3",
                   "retrieved": date.today().isoformat(), "center_lat": d["center_lat"],
                   "center_lon": d["center_lon"], "radius_m": d["radius_m"],
                   "count": len(pois), "pois": pois},
                  open(out / f"{city}_ocm.json", "w"))
        print(f"{d['city']:10s} {len(pois):5d} points -> {out / f'{city}_ocm.json'}")
        time.sleep(1)


if __name__ == "__main__":
    main()
