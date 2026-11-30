"""Every low over North America every 6 hours from ERA5 (one-off, by year).

The storm census both storm tools are built on: the same low finder as the notable storms
(storms_era5.find_lows) run on every analysis at 00, 06, 12 and 18 UTC.

    python scripts/storms_census.py --years 1940 1949 --out census
writes census/YYYY.json.gz: {"t": ["YYYYMMDDHH", ...], "lows": [[[lat, lon, p, depth], ...], ...]}
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import storms_era5 as e5                       # noqa: E402

LAST = "2026-11-22T18:00"                       # the public ERA5T copy runs about six days behind


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", nargs=2, type=int, required=True)
    ap.add_argument("--out", default="census")
    ap.add_argument("--threads", type=int, default=24)
    a = ap.parse_args()
    import xarray as xr                                    # noqa: PLC0415
    ds = xr.open_zarr(e5.ZARR, chunks=None, storage_options=dict(token="anon"))
    v = ds["mean_sea_level_pressure"]
    sl = dict(latitude=slice(*e5.LAT), longitude=slice(*e5.LON))
    lats = v.latitude.sel(latitude=slice(*e5.LAT)).values
    lons = v.longitude.sel(longitude=slice(*e5.LON)).values
    z = ds["geopotential_at_surface"]
    z = z.isel(time=0) if "time" in z.dims else z
    elev = np.asarray(z.sel(**sl).values) / 9.80665
    last = datetime.fromisoformat(LAST)
    os.makedirs(a.out, exist_ok=True)

    def grab(t):
        err = None
        for k in range(5):
            try:
                F = np.asarray(v.sel(time=t.strftime("%Y-%m-%dT%H:00"), **sl).values, np.float32) / 100.0
                return t, e5.find_lows(F, lats, lons, elev)
            except Exception as ex:                        # noqa: BLE001
                err = ex
                time.sleep(2 + 4 * k)
        print("  failed", t, err, flush=True)
        return t, None

    with ThreadPoolExecutor(a.threads) as pool:
        for y in range(a.years[0], a.years[1] + 1):
            t0 = time.time()
            times, t = [], datetime(y, 1, 1)
            while t.year == y and t <= last:
                times.append(t); t += timedelta(hours=6)
            if not times:
                continue
            keys, lows = [], []
            for tt, L in pool.map(grab, times):
                if L is not None:
                    keys.append(tt.strftime("%Y%m%d%H")); lows.append(L)
            with gzip.open(os.path.join(a.out, f"{y}.json.gz"), "wt") as f:
                json.dump({"t": keys, "lows": lows}, f, separators=(",", ":"))
            print(f"{y}: {len(keys)}/{len(times)} analyses, {sum(map(len, lows))} lows ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
