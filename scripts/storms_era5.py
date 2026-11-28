"""Low centres for notable storms before the WPC bulletins, from ERA5 (one-off).

For every event in storms_notable.csv that starts before the bulletins do, this
finds the low centres in ERA5 mean sea-level pressure every 3 hours from three
days before to two days after, in the same form as a WPC bulletin (lat, lon,
central pressure), plus each centre's depth below the pressure 750 km around it.
storms_build.py tracks them with the same code as the bulletins.

ERA5: Hersbach et al. (2020), Copernicus Climate Change Service; read from the
public analysis-ready copy on Google Cloud (gcp-public-data-arco-era5).

    python scripts/storms_era5.py --out static/storm-historic.json.gz
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import storms_depth as dep                    # noqa: E402

ZARR = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
LAT = (75.0, 12.0)              # domain, north to south
LON = (190.0, 335.0)            # 170°W → 25°W, as ERA5 longitudes (0–360)
FIRST_WPC = "2003-01-01"        # events from here on come from the WPC bulletins
SMOOTH = 2.0                    # grid points (0.25°) of Gaussian smoothing before finding minima
WIN = (9, 13)                   # a minimum is the lowest in this window (≈ ±1° lat, ±1.5° lon)
RING_TEST_KM = 300.0            # a centre must sit at least RING_RISE below the mean on this ring
RING_RISE = 1.5
MAX_P = 1016.0
MERGE_KM = 250.0                # two minima closer than this are one centre
MAX_ELEV_M = 1500.0             # sea-level pressure over high ground is not trusted


def hav(la1, lo1, la2, lo2):
    p1, p2 = np.radians(la1), np.radians(la2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lo2 - lo1) / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.minimum(1, a)))


def find_lows(F, lats, lons, elev):
    """F: hPa (lat × lon, lat descending). → [[lat, lon, p, depth], ...]"""
    S = ndimage.gaussian_filter(F, SMOOTH, mode="nearest")
    mn = ndimage.minimum_filter(S, size=WIN, mode="nearest")
    ys, xs = np.where((S == mn) & (S <= MAX_P + 2))
    dlat = abs(lats[1] - lats[0])
    full = np.full((int(round(180 / dlat)) + 1, int(round(360 / dlat))), np.nan, np.float32)
    # the depth ring needs the field around the centre: sample from the domain (NaN outside → ignored)
    i0 = int(round((90 - lats[0]) / dlat)); j0 = int(round(lons[0] / dlat))
    full[i0:i0 + F.shape[0], j0:j0 + F.shape[1]] = F
    cands = []
    for y, x in zip(ys, xs):
        if y < 2 or x < 2 or y > F.shape[0] - 3 or x > F.shape[1] - 3:
            continue
        if elev is not None and elev[y, x] > MAX_ELEV_M:
            continue
        # the sharpest pressure near the smoothed minimum
        y0, y1, x0, x1 = max(0, y - 2), min(F.shape[0], y + 3), max(0, x - 2), min(F.shape[1], x + 3)
        sub = F[y0:y1, x0:x1]
        k = np.unravel_index(np.argmin(sub), sub.shape)
        yy, xx = y0 + k[0], x0 + k[1]
        la, lo, p = float(lats[yy]), float(lons[xx]), float(F[yy, xx])
        if p > MAX_P:
            continue
        a, b = dep.ring(la, lo, RING_TEST_KM)
        ring = dep.sample(np.nan_to_num(full, nan=np.nanmean(F)), 90, dlat, dlat, a, b)
        if float(np.mean(ring)) < p + RING_RISE:
            continue
        a, b = dep.ring(la, lo, dep.RING_KM)
        ring = dep.sample(full, 90, dlat, dlat, a, b)
        d = float(np.nanmean(ring) - p) if np.isfinite(ring).mean() > 0.7 else None
        cands.append([la, lo - 360 if lo > 180 else lo, round(p, 1), None if d is None else round(d, 1)])
    cands.sort(key=lambda c: c[2])
    out = []
    for c in cands:
        if all(hav(c[0], c[1], o[0], o[1]) > MERGE_KM for o in out):
            out.append(c)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--events", default=os.path.join(os.path.dirname(__file__), "storms_notable.csv"))
    ap.add_argument("--out", default="static/storm-historic.json.gz")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    import xarray as xr                                    # noqa: PLC0415
    ds = xr.open_zarr(ZARR, chunks=None, storage_options=dict(token="anon"))
    v = ds["mean_sea_level_pressure"]
    sl = dict(latitude=slice(*LAT), longitude=slice(*LON))
    lats = v.latitude.sel(latitude=slice(*LAT)).values
    lons = v.longitude.sel(longitude=slice(*LON)).values
    elev = None
    if "geopotential_at_surface" in ds:
        z = ds["geopotential_at_surface"]
        z = z.isel(time=0) if "time" in z.dims else z
        elev = np.asarray(z.sel(**sl).values) / 9.80665
    events = [r for r in csv.DictReader(open(a.events)) if r["start"] < FIRST_WPC and (not a.only or r["start"] in a.only)]
    out = []
    t_all = time.time()

    def grab(t):
        for k in range(4):
            try:
                F = np.asarray(v.sel(time=t.strftime("%Y-%m-%dT%H:00"), **sl).values, np.float32) / 100.0
                return t, find_lows(F, lats, lons, elev)
            except Exception as e:                         # noqa: BLE001
                err = e
                time.sleep(2 + 3 * k)
        print("  failed", t, err, flush=True)
        return t, None

    with ThreadPoolExecutor(a.threads) as pool:
        for ev in events:
            s = datetime.fromisoformat(ev["start"]) - timedelta(days=3)
            e = datetime.fromisoformat(ev["end"]) + timedelta(days=2, hours=21)
            times = []
            t = s
            while t <= e:
                times.append(t); t += timedelta(hours=3)
            t0 = time.time()
            frames = [[tt.strftime("%Y%m%d%H"), lows] for tt, lows in pool.map(grab, times) if lows is not None]
            out.append({**ev, "frames": frames})
            print(f"{ev['start']} {ev['name']}: {len(frames)} analyses, {sum(len(f[1]) for f in frames)} lows ({time.time() - t0:.0f} s)", flush=True)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with gzip.open(a.out, "wt") as f:
        json.dump({"v": 1, "source": "ERA5 (ECMWF/Copernicus), gcp-public-data-arco-era5",
                   "method": {"smooth": SMOOTH, "win": WIN, "ringTestKm": RING_TEST_KM, "ringRise": RING_RISE,
                              "maxP": MAX_P, "mergeKm": MERGE_KM, "maxElevM": MAX_ELEV_M, "depthRingKm": dep.RING_KM},
                   "events": out}, f, separators=(",", ":"))
    print(f"wrote {len(out)} events ({time.time() - t_all:.0f} s)")


if __name__ == "__main__":
    main()
