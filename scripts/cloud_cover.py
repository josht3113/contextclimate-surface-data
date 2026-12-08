#!/usr/bin/env python3
"""
cloud_cover.py

Monthly ERA5 cloud cover (total, low, mid, high), 1979 to the latest published
month, for the ContextClimate Global Cloud Cover tool.

Source: Copernicus C3S, "ERA5 monthly averaged data on single levels from
1940 to present" (reanalysis-era5-single-levels-monthly-means), product
monthly_averaged_reanalysis, regridded by the CDS to 1 degree. The newest
months are ERA5T (preliminary); the output records where ERA5T starts.

Outputs (static/cloud/, published at <pages>/cloud/ by update.yml):

  cloud-cover.json      metadata + area-weighted monthly series (%), per layer
                        and region, and their 1991-2020 monthly normals
  zonal-<L>.bin         int8, anomaly in 0.25 pp, [month][181 rows, 90N..90S]
  annual-<L>.bin        int8, anomaly in 0.25 pp, [complete year][91][180]
                        2-degree map, rows 90N..90S, cols 180W..178E
  clim-<L>.bin          uint8, cover in 0.5 %, [13][91][180]  (Jan..Dec, annual)
  monthly/<L>-<Y>.bin   int8, anomaly in 0.5 pp, [12][91][180], -128 = no data

  <L> is tcc, lcc, mcc or hcc. Anomalies are against the 1991-2020 mean of the
  same calendar month at that cell. int8 values are clipped to +-127.

Needs CDSAPI_KEY (personal access token) in the environment.
Run:  python scripts/cloud_cover.py --out static/cloud
      python scripts/cloud_cover.py --out static/cloud --nc a.nc b.nc lsm.nc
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
LAYERS = {  # short name -> CDS variable
    "tcc": "total_cloud_cover",
    "lcc": "low_cloud_cover",
    "mcc": "medium_cloud_cover",
    "hcc": "high_cloud_cover",
}
REGIONS = ["global", "land", "ocean", "nh", "sh", "tropics"]
MISSING = -128


# ---------------------------------------------------------------- retrieval

def retrieve(client, variables, years, months, target):
    req = {
        "product_type": ["monthly_averaged_reanalysis"],
        "variable": list(variables),
        "year": [str(y) for y in years],
        "month": [f"{m:02d}" for m in months],
        "time": ["00:00"],
        "grid": [1.0, 1.0],
        "data_format": "netcdf",
        "download_format": "unarchived",
    }
    client.retrieve(DATASET, req, target)


def download(tmp):
    import cdsapi
    key = os.environ.get("CDSAPI_KEY")
    if not key:
        raise SystemExit("CDSAPI_KEY is not set")
    client = cdsapi.Client(url="https://cds.climate.copernicus.eu/api", key=key, quiet=True)
    today = date.today()
    paths = []
    # land-sea mask (constant): one month is enough
    p = tmp / "lsm.nc"
    retrieve(client, ["land_sea_mask"], [2000], [1], str(p))
    paths.append(p)
    # every year before last, one request per layer (keeps each request small)
    for short, var in LAYERS.items():
        p = tmp / f"past-{short}.nc"
        retrieve(client, [var], range(FIRST_YEAR, today.year - 1), range(1, 13), str(p))
        paths.append(p)
    # last year and this year: month by month back from the newest until posted
    for yr, top in ((today.year - 1, 12), (today.year, today.month - 1)):
        for last_m in range(top, max(top - 3, 0), -1):
            p = tmp / f"y{yr}.nc"
            try:
                retrieve(client, LAYERS.values(), [yr], range(1, last_m + 1), str(p))
                paths.append(p)
                break
            except Exception as e:  # newest month not posted yet
                print(f"{yr} through month {last_m}: {e}", file=sys.stderr)
    return paths


# ---------------------------------------------------------------- reading

def nc_files(p):
    p = Path(p)
    if zipfile.is_zipfile(p):
        d = Path(tempfile.mkdtemp())
        with zipfile.ZipFile(p) as z:
            z.extractall(d)
        return sorted(d.glob("*.nc"))
    return [p]


def read_all(paths):
    """Returns lat (181,), lon (360,), lsm (181,360),
    fields {short: {month_index: 2-D array %}}, era5t set of month indices."""
    import xarray as xr
    lat = lon = lsm = None
    fields = {s: {} for s in LAYERS}
    era5t = set()
    for p in paths:
        for f in nc_files(p):
            ds = xr.open_dataset(f)
            latn = "latitude" if "latitude" in ds.coords else "lat"
            lonn = "longitude" if "longitude" in ds.coords else "lon"
            tname = "valid_time" if "valid_time" in ds.coords else "time"
            la, lo = ds[latn].values, ds[lonn].values
            if lat is None:
                lat, lon = la, lo
            elif la.shape != lat.shape or not np.allclose(la, lat) or not np.allclose(lo, lon):
                raise SystemExit(f"grid mismatch in {f}")
            if "lsm" in ds:
                lsm = ds["lsm"].transpose(..., latn, lonn).values.reshape(-1, len(la), len(lo))[0]
            times = ds[tname].values
            ev = None
            if "expver" in ds.coords or "expver" in ds:
                ev = np.atleast_1d(ds["expver"].values)
            for short in LAYERS:
                if short not in ds:
                    continue
                da = ds[short]
                if "expver" in da.dims:   # old-style files: take whichever expver has data
                    da = da.max("expver")
                arr = da.transpose(tname, latn, lonn).values * 100.0   # fraction -> %
                for i, t in enumerate(times):
                    mi = int(np.datetime64(t, "M").astype(int)) - (FIRST_YEAR - 1970) * 12
                    if mi < 0 or not np.isfinite(arr[i]).any():
                        continue
                    fields[short][mi] = arr[i].astype(np.float32)
                    if ev is not None and len(ev) == len(times) and str(ev[i]).strip() not in ("1", "0001"):
                        era5t.add(mi)
    if lat is None or lsm is None:
        raise SystemExit("missing grid or land-sea mask")
    if lat[0] < lat[-1]:      # want north -> south
        raise SystemExit("unexpected latitude order")
    return lat, lon, lsm, fields, era5t


# ---------------------------------------------------------------- products

def contiguous(fields):
    """Number of months present for every layer from month 0 with no gap."""
    n = 0
    while all(n in fields[s] for s in LAYERS):
        n += 1
    return n


def region_weights(lat, lsm):
    w = np.cos(np.deg2rad(lat))[:, None] * np.ones_like(lsm)
    w = np.clip(w, 0, None)
    half = lambda cond, edge: np.where(cond, 1.0, np.where(edge, 0.5, 0.0))[:, None]
    return {
        "global": w,
        "land": w * lsm,
        "ocean": w * (1.0 - lsm),
        "nh": w * half(lat > 0, np.isclose(lat, 0)),
        "sh": w * half(lat < 0, np.isclose(lat, 0)),
        "tropics": w * half(np.abs(lat) < 30, np.isclose(np.abs(lat), 30)),
    }


def to_map(f):
    """1-degree (181 x 360, lon 0..359) -> 2-degree (91 x 180, lon -180..178)
    with a 1-2-1 smoother in each direction before subsampling."""
    g = f.copy()
    # longitude (periodic)
    g = 0.25 * np.roll(g, 1, axis=1) + 0.5 * g + 0.25 * np.roll(g, -1, axis=1)
    # latitude (edges keep their own row)
    h = g.copy()
    h[1:-1] = 0.25 * g[:-2] + 0.5 * g[1:-1] + 0.25 * g[2:]
    sub = h[::2, ::2]                       # rows 90..-90, cols 0..358
    return np.roll(sub, 90, axis=1)         # cols -180..178


def q8(a, step):
    """float array -> int8 in `step` units, NaN -> MISSING, clipped to +-127."""
    out = np.round(a / step)
    out = np.where(np.isfinite(out), np.clip(out, -127, 127), MISSING)
    return out.astype(np.int8)


def build(paths, outdir):
    lat, lon, lsm, fields, era5t = read_all(paths)
    n = contiguous(fields)
    if n < (BASE[1] - FIRST_YEAR + 1) * 12:
        raise SystemExit(f"only {n} contiguous months; the 1991-2020 baseline is not covered")
    end_y, end_m = FIRST_YEAR + (n - 1) // 12, (n - 1) % 12 + 1
    lsm = np.clip(lsm, 0, 1)
    W = region_weights(lat, lsm)
    base_idx = [i for i in range(n) if BASE[0] <= FIRST_YEAR + i // 12 <= BASE[1]]
    n_full_years = n // 12
    cur_year_months = n % 12
    outdir = Path(outdir)
    (outdir / "monthly").mkdir(parents=True, exist_ok=True)

    series, clim_series, checks = {}, {}, {}
    for short in LAYERS:
        F = np.stack([fields[short][i] for i in range(n)])          # n x 181 x 360, %
        if not (-0.01 <= np.nanmin(F) and np.nanmax(F) <= 100.01):
            raise SystemExit(f"{short} out of 0-100: {np.nanmin(F):.4f}..{np.nanmax(F):.4f}")
        F = np.clip(F, 0.0, 100.0)
        # area-weighted series
        series[short], clim_series[short] = {}, {}
        for r in REGIONS:
            w = W[r]
            s = (F * w).sum(axis=(1, 2)) / w.sum()
            series[short][r] = [round(float(v), 3) for v in s]
            clim_series[short][r] = [
                round(float(np.mean([s[i] for i in base_idx if i % 12 == mo])), 4) for mo in range(12)]
        # cell climatology and anomalies
        clim = np.stack([F[[i for i in base_idx if i % 12 == mo]].mean(axis=0) for mo in range(12)])
        A = F - clim[np.arange(n) % 12]
        # zonal anomalies (1-degree rows)
        zon = A.mean(axis=2)                                        # n x 181
        (outdir / f"zonal-{short}.bin").write_bytes(q8(zon, 0.25).tobytes())
        # maps
        clim_maps = np.stack([to_map(clim[mo]) for mo in range(12)] + [to_map(clim.mean(axis=0))])
        cm = np.clip(np.round(clim_maps / 0.5), 0, 200).astype(np.uint8)
        (outdir / f"clim-{short}.bin").write_bytes(cm.tobytes())
        annual = []
        for y in range(n_full_years):
            annual.append(to_map(A[y * 12:(y + 1) * 12].mean(axis=0)))
        (outdir / f"annual-{short}.bin").write_bytes(q8(np.stack(annual), 0.25).tobytes())
        for y in range(n_full_years + (1 if cur_year_months else 0)):
            block = np.full((12, 91, 180), np.nan)
            for mo in range(12):
                i = y * 12 + mo
                if i < n:
                    block[mo] = to_map(A[i])
            (outdir / "monthly" / f"{short}-{FIRST_YEAR + y}.bin").write_bytes(q8(block, 0.5).tobytes())

        # log checks: global annual anomalies and a few trends
        g = np.array(series[short]["global"])
        gc = np.array(clim_series[short]["global"])
        ga = g - gc[np.arange(n) % 12]
        ann = {FIRST_YEAR + y: float(ga[y * 12:(y + 1) * 12].mean()) for y in range(n_full_years)}
        checks[short] = {"mean_1991_2020": float(np.mean(gc)), "annual_anom": ann}

    # stale previous-year monthly files from a longer earlier run can't exist; no cleanup needed

    # ----- validation printout (compare with Goessling et al. 2024, ERA5, Table 1:
    # vs 2001-2022, 2023 TC -0.89, LC -1.51; trend 2013-2022 TC -1.16, LC -1.27 %/decade)
    for short in ("tcc", "lcc"):
        ann = checks[short]["annual_anom"]
        ref = np.mean([ann[y] for y in range(2001, 2023) if y in ann])
        if 2023 in ann:
            print(f"  {short}: 1991-2020 mean {checks[short]['mean_1991_2020']:.2f}%, "
                  f"2023 vs 2001-2022 {ann[2023] - ref:+.2f} pp")
        ys = [y for y in range(2013, 2023) if y in ann]
        if len(ys) == 10:
            sl = np.polyfit(ys, [ann[y] for y in ys], 1)[0] * 10
            print(f"  {short}: trend 2013-2022 {sl:+.2f} pp/decade (annual means)")
    for short in LAYERS:
        ann = checks[short]["annual_anom"]
        print(f"  {short} annual anomalies: " + " ".join(f"{y}:{v:+.2f}" for y, v in ann.items()))

    era5t_from = None
    if era5t:
        k = min(i for i in era5t if i < n)
        era5t_from = f"{FIRST_YEAR + k // 12}-{k % 12 + 1:02d}"
    meta = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "ECMWF ERA5 monthly averaged reanalysis on single levels (Copernicus C3S)",
        "dataset": DATASET,
        "citation": ("Hersbach, H. et al. (2023): ERA5 monthly averaged data on single levels from 1940 "
                     "to present. Copernicus Climate Change Service (C3S) Climate Data Store. "
                     "doi:10.24381/cds.f17050d7"),
        "baseline": list(BASE),
        "start": f"{FIRST_YEAR}-01",
        "end": f"{end_y}-{end_m:02d}",
        "months": n,
        "era5t_from": era5t_from,
        "layers": list(LAYERS),
        "regions": REGIONS,
        "series": series,
        "clim": clim_series,
        "zonal": {"rows": len(lat), "lat0": float(lat[0]), "dlat": float(lat[1] - lat[0]),
                  "unit": 0.25, "file": "zonal-{L}.bin"},
        "map": {"rows": 91, "cols": 180, "lat0": 90.0, "dlat": -2.0, "lon0": -180.0, "dlon": 2.0,
                "annual": {"file": "annual-{L}.bin", "unit": 0.25, "years": [FIRST_YEAR, FIRST_YEAR + n_full_years - 1]},
                "clim": {"file": "clim-{L}.bin", "unit": 0.5},
                "monthly": {"file": "monthly/{L}-{Y}.bin", "unit": 0.5},
                "missing": MISSING},
    }
    (outdir / "cloud-cover.json").write_text(json.dumps(meta, separators=(",", ":")))
    print(f"wrote {outdir}: {meta['start']} to {meta['end']} ({n} months), ERA5T from {era5t_from}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="static/cloud")
    ap.add_argument("--nc", nargs="*", help="use these downloaded files (incl. land-sea mask) instead of the CDS")
    a = ap.parse_args()
    paths = a.nc or download(Path(tempfile.mkdtemp()))
    build(paths, a.out)


if __name__ == "__main__":
    main()
