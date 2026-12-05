#!/usr/bin/env python3
"""
water_vapor.py

Monthly ERA5 total column water vapour (TCWV) and 2 m temperature, area-
weighted over 60°S–60°N, 1979 to the latest published month. Feeds the
H₂O view of the ContextClimate Greenhouse Gas Tracker.

Source: Copernicus C3S, "ERA5 monthly averaged data on single levels from
1940 to present" (reanalysis-era5-single-levels-monthly-means), product
monthly_averaged_reanalysis, regridded by the CDS to 1°. The newest months
are ERA5T (preliminary).

Domain 60°S–60°N matches C3S's own water vapour indicator (Global Climate
Highlights), which reports anomalies as a percentage of the 1991–2020 mean.

Output: static/water-vapor.json (published at the site root by update.yml)

    {
      "start": "1979-01",              first month
      "tcwv":  [kg/m², ...],           one per month, 60S-60N cos-weighted
      "t2m":   [°C, ...],
      "clim_tcwv": [12 x kg/m²],       1991-2020 monthly means
      "clim_t2m":  [12 x °C],
      ...
    }

Needs CDSAPI_KEY (personal access token) in the environment.
Run:  python scripts/water_vapor.py --out static/water-vapor.json
      python scripts/water_vapor.py --nc a.nc b.nc   (reuse downloaded files)
"""

import argparse
import json
import os
import sys
import tempfile
import zipfile
from datetime import date, datetime, timezone
from pathlib import Path

import numpy as np

DATASET = "reanalysis-era5-single-levels-monthly-means"
FIRST_YEAR = 1979
BASE = (1991, 2020)
LAT_LIMIT = 60.0


def retrieve(client, years, months, target):
    req = {
        "product_type": ["monthly_averaged_reanalysis"],
        "variable": ["total_column_water_vapour", "2m_temperature"],
        "year": [str(y) for y in years],
        "month": [f"{m:02d}" for m in months],
        "time": ["00:00"],
        "grid": [1.0, 1.0],
        "data_format": "netcdf",
        "download_format": "unarchived",
    }
    client.retrieve(DATASET, req, target)


def open_files(paths):
    """Yield (time[np.datetime64], lat, tcwv[t,lat,lon], t2m[t,lat,lon]) per file.
    Handles a CDS zip (one .nc per variable) as well as a single .nc."""
    import xarray as xr
    for p in paths:
        p = Path(p)
        files = []
        if zipfile.is_zipfile(p):
            d = Path(tempfile.mkdtemp())
            with zipfile.ZipFile(p) as z:
                z.extractall(d)
            files = sorted(d.glob("*.nc"))
        else:
            files = [p]
        ds = xr.merge([xr.open_dataset(f) for f in files], compat="override")
        tname = "valid_time" if "valid_time" in ds.dims or "valid_time" in ds.coords else "time"
        latn = "latitude" if "latitude" in ds.coords else "lat"
        tc = ds["tcwv"]
        t2 = ds["t2m"]
        for extra in ("expver", "number"):
            if extra in tc.dims:
                tc = tc.max(extra)
                t2 = t2.max(extra)
        yield (ds[tname].values, ds[latn].values, tc.transpose(tname, latn, ...).values,
               t2.transpose(tname, latn, ...).values)


def weighted_mean(field, lat):
    """cos(lat)-weighted mean over |lat| <= 60 for each time step; NaNs skipped."""
    sel = np.abs(lat) <= LAT_LIMIT + 1e-6
    f = field[:, sel, :]
    w = np.cos(np.deg2rad(lat[sel]))[None, :, None] * np.ones_like(f)
    w = np.where(np.isfinite(f), w, 0.0)
    return np.nansum(np.where(np.isfinite(f), f, 0.0) * w, axis=(1, 2)) / w.sum(axis=(1, 2))


def build(paths):
    rows = {}
    for t, lat, tc, t2 in open_files(paths):
        mt = weighted_mean(tc, lat)
        mT = weighted_mean(t2, lat) - 273.15
        for i, tt in enumerate(t):
            mi = int(np.datetime64(tt, "M").astype(int))
            if np.isfinite(mt[i]) and np.isfinite(mT[i]):
                rows[(mi // 12 + 1970, mi % 12 + 1)] = (float(mt[i]), float(mT[i]))
    if not rows:
        raise SystemExit("no data parsed")
    keys = sorted(rows)
    y0, m0 = keys[0]
    if (y0, m0) != (FIRST_YEAR, 1):
        raise SystemExit(f"record starts {y0}-{m0:02d}, expected {FIRST_YEAR}-01")
    # contiguous months only: stop at the first gap
    series, (y, m) = [], (y0, m0)
    while (y, m) in rows:
        series.append(rows[(y, m)])
        y, m = (y + (m == 12), m % 12 + 1)
    last = (y - (m == 1), 12 if m == 1 else m - 1)
    n = len(series)
    tcwv = np.array([s[0] for s in series])
    t2m = np.array([s[1] for s in series])

    # sanity: plausible global values, complete baseline
    if not (20 < np.nanmin(tcwv) and np.nanmax(tcwv) < 40):
        raise SystemExit(f"TCWV out of range: {np.nanmin(tcwv):.2f}-{np.nanmax(tcwv):.2f}")
    if not (12 < np.nanmin(t2m) and np.nanmax(t2m) < 25):
        raise SystemExit(f"T2m out of range: {np.nanmin(t2m):.2f}-{np.nanmax(t2m):.2f}")
    if last < (BASE[1], 12):
        raise SystemExit("record does not cover the 1991-2020 baseline")

    clim_tc, clim_t = [], []
    for mo in range(12):
        idx = [i for i in range(n) if BASE[0] <= FIRST_YEAR + (i // 12) <= BASE[1] and i % 12 == mo]
        clim_tc.append(round(float(tcwv[idx].mean()), 4))
        clim_t.append(round(float(t2m[idx].mean()), 4))

    # annual anomaly check printed for the log (C3S reports 2024 at about +4.9 %)
    base_ann = np.mean([tcwv[i] for i in range(n) if BASE[0] <= FIRST_YEAR + i // 12 <= BASE[1]])
    for yr in (2016, 2023, 2024, 2025):
        k = (yr - FIRST_YEAR) * 12
        if k + 12 <= n:
            print(f"  {yr}: TCWV {100 * (tcwv[k:k + 12].mean() / base_ann - 1):+.2f}% vs 1991-2020")

    return {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "ECMWF ERA5 monthly averaged reanalysis on single levels (Copernicus C3S); latest months ERA5T",
        "dataset": DATASET,
        "domain": "60S-60N, cos(latitude)-weighted, 1 degree grid",
        "baseline": list(BASE),
        "start": f"{FIRST_YEAR}-01",
        "end": f"{last[0]}-{last[1]:02d}",
        "units": {"tcwv": "kg/m2", "t2m": "C"},
        "tcwv": [round(float(v), 4) for v in tcwv],
        "t2m": [round(float(v), 4) for v in t2m],
        "clim_tcwv": clim_tc,
        "clim_t2m": clim_t,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="static/water-vapor.json")
    ap.add_argument("--nc", nargs="*", help="use these downloaded files instead of the CDS")
    a = ap.parse_args()

    paths = a.nc
    if not paths:
        import cdsapi
        key = os.environ.get("CDSAPI_KEY")
        if not key:
            raise SystemExit("CDSAPI_KEY is not set")
        client = cdsapi.Client(url="https://cds.climate.copernicus.eu/api", key=key, quiet=True)
        tmp = Path(tempfile.mkdtemp())
        today = date.today()
        paths = []
        # every year before last in one request; last year and this year month by
        # month back from the newest, until the CDS has them all
        p = tmp / "past.nc"
        retrieve(client, range(FIRST_YEAR, today.year - 1), range(1, 13), str(p))
        paths.append(p)
        for yr, top in ((today.year - 1, 12), (today.year, today.month - 1)):
            for last_m in range(top, max(top - 3, 0), -1):
                p = tmp / f"y{yr}.nc"
                try:
                    retrieve(client, [yr], range(1, last_m + 1), str(p))
                    paths.append(p)
                    break
                except Exception as e:  # newest month not posted yet
                    print(f"{yr} through month {last_m}: {e}", file=sys.stderr)

    out = build(paths)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, separators=(",", ":")))
    print(f"wrote {a.out}: {out['start']} to {out['end']}, {len(out['tcwv'])} months")


if __name__ == "__main__":
    main()
