"""Regrid ERA5 MSLP (ARCO zarr) to the EASE2 North 25 km grid used by CNECT and run
CNECT's own cyclone detection for one month (Crawford et al. 2021; code GPL-3,
github.com/alexcrawford0927/cyclonetracking, cloned at run time — not vendored here).

python prep.py grid ROOT              -> ROOT/Projections/EASE2_N0_25km_Projection_uv.nc
python prep.py month ROOT YYYY MM [last_iso]  -> stub nc + CycloneFields/CFYYYYMM.pkl
CNECT scripts dir must be on PYTHONPATH (CycloneModule_13_3)."""
import os, sys, datetime as dt, concurrent.futures as cfu, multiprocessing as mp
import numpy as np

ZARR = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
N, S = 720, 25000.0
STEP_H = 3
P = dict(minfield=80000, maxfield=200000, kSize=17, nanThresh=0.4, d_slp=750, d_dist=1000000,
         maxelev=1500., minlat=5, contint=200, mcctol=0.5, mccdist=1200000)  # published cycloneparams


def era5():
    import xarray as xr
    return xr.open_zarr(ZARR, chunks=None, storage_options=dict(token="anon"))


def regrid(a, lats, lons):
    from scipy.ndimage import map_coordinates
    a = np.concatenate([a, a[:, :1]], axis=1)              # wrap 360
    r = (90.0 - lats) / 0.25
    c = (np.mod(lons, 360.0)) / 0.25
    out = map_coordinates(a.astype(np.float64), [r, c], order=1, mode="nearest").astype(np.float32)
    out[lats < 0] = np.nan                                  # NH only, as C02
    return out


def hav(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2))
    h = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
    return 2 * 6371000 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def grid(root):
    import pyproj, netCDF4
    c = (np.arange(N) - (N - 1) / 2) * S
    X, Y = np.meshgrid(c, c)                               # row order as the published CSVs (row 561 = 33.8N 146.9E)
    tr = pyproj.Transformer.from_crs("EPSG:6931", "EPSG:4326", always_xy=True)
    lon, lat = tr.transform(X, Y)
    xd = np.empty_like(lat); yd = np.empty_like(lat)
    xd[:, :-1] = hav(lat[:, :-1], lon[:, :-1], lat[:, 1:], lon[:, 1:]); xd[:, -1] = xd[:, -2]
    yd[:-1, :] = hav(lat[:-1, :], lon[:-1, :], lat[1:, :], lon[1:, :]); yd[-1, :] = yd[-2, :]
    ds = era5()
    z = ds["geopotential_at_surface"]
    z = z.sel(time=np.datetime64("2000-01-01T00")) if "time" in z.dims else z   # ARCO is NaN before 1940
    zg = regrid(np.asarray(z.values, np.float32) / 9.80665, lat, lon)
    os.makedirs(f"{root}/Projections", exist_ok=True)
    f = netCDF4.Dataset(f"{root}/Projections/EASE2_N0_25km_Projection_uv.nc", "w")
    f.createDimension("y", N); f.createDimension("x", N)
    for k, v in dict(lat=lat, lon=lon, xDistance=xd, yDistance=yd, z=zg).items():
        f.createVariable(k, "f8" if k in ("lat", "lon") else "f4", ("y", "x"), zlib=True)[:] = v
    f.close()
    print("grid ok z", float(np.nanmin(zg)), float(np.nanmax(zg)), "nan frac", float(np.isnan(zg).mean()))
    assert np.isfinite(zg[lat > 5]).all()
    i = np.unravel_index(np.argmin(hav(lat, lon, 33.779, 146.871)), lat.shape)
    print("published row y=561 x=491 (33.78N 146.87E) -> ours y,x =", i)


_G = {}
def _init(root):
    import netCDF4
    g = netCDF4.Dataset(f"{root}/Projections/EASE2_N0_25km_Projection_uv.nc")
    lats, lons = g["lat"][:].data, g["lon"][:].data
    elev = g["z"][:].data
    _G.update(lats=lats, lons=lons, xd=g["xDistance"][:].data, yd=g["yDistance"][:].data,
              mask=np.where((elev > P["maxelev"]) | (lats < P["minlat"]), np.nan, 0))


def _detect(args):
    days, field = args
    import CycloneModule_13_3 as md
    G = _G
    field = np.where((field < P["minfield"]) | (field > P["maxfield"]), np.nan, field)
    cf = md.cyclonefield(days)
    cf.findCenters(field, G["mask"], P["kSize"], P["nanThresh"], P["d_slp"], P["d_dist"], G["yd"], G["xd"], G["lats"], G["lons"])
    cf.findAreas(field + G["mask"], P["contint"], P["mcctol"], P["mccdist"], G["lats"], G["lons"], P["kSize"])
    return cf


def month(root, y, m, last=None):
    import netCDF4, pandas as pd, time
    import CycloneModule_13_3 as md
    t0 = dt.datetime(y, m, 1); t1 = dt.datetime(y + (m == 12), m % 12 + 1, 1)
    times = []
    t = t0
    while t < t1:
        if last is None or t <= last: times.append(t)
        t += dt.timedelta(hours=STEP_H)
    _init(root)
    lats, lons = _G["lats"], _G["lons"]
    v = era5()["mean_sea_level_pressure"]
    clock = time.time()
    def get(t):
        for k in range(4):
            try: return regrid(np.asarray(v.sel(time=np.datetime64(t)).values, np.float32), lats, lons)
            except Exception as e: err = e; time.sleep(5)
        raise err
    with cfu.ThreadPoolExecutor(16) as ex:
        fields = list(ex.map(get, times))
    bad = [t.isoformat() for t, f in zip(times, fields) if np.isfinite(f[lats > 5]).mean() < 0.99]
    assert not bad, f"missing MSLP at {bad[:10]} ({len(bad)} times)"
    print(f"{y}-{m:02d}: fetched {len(times)} in {time.time()-clock:.0f}s", flush=True); clock = time.time()
    days = [md.daysBetweenDates([1900, 1, 1, 0, 0, 0], [t.year, t.month, t.day, t.hour, 0, 0]) for t in times]
    with mp.get_context("fork").Pool(os.cpu_count(), initializer=_init, initargs=(root,)) as pool:
        cfs = pool.map(_detect, list(zip(days, fields)), chunksize=4)
    print(f"{y}-{m:02d}: detected in {time.time()-clock:.0f}s, centres/step {np.mean([len(c.cyclones) for c in cfs]):.0f}", flush=True)
    det = f"{root}/CycloneTracking/detection13_3/CycloneFields"; os.makedirs(det, exist_ok=True)
    pd.to_pickle(cfs, f"{det}/CF{y}{m:02d}.pkl")
    inp = f"{root}/ERA5/SLP_EASE2_N0_25km"; os.makedirs(inp, exist_ok=True)
    f = netCDF4.Dataset(f"{inp}/ERA5_EASE2_N0_25km_SLP_Hourly_{y}{m:02d}.nc", "w")   # time-only stub; fields come from the CF pickle
    f.createDimension("time", len(times)); f.createVariable("time", "i8", ("time",))[:] = np.array([round(d * 24) for d in days])
    f.close()


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "grid": grid(a[1])
    else: month(a[1], int(a[2]), int(a[3]), dt.datetime.fromisoformat(a[4]) if len(a) > 4 else None)
