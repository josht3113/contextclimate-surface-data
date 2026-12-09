"""Temporary probe for the US Sunshine Map (removed before merge).
Lists GOES-19 L2 products on AWS, inspects DSRF / ACM files, and compares the
DSR value at Islip with Open-Meteo's GOES-19 feed for the same scans."""
import json, math, os, re, sys, time, urllib.request, xml.etree.ElementTree as ET
from datetime import datetime, timedelta, timezone
import numpy as np, netCDF4

OUT = "probe/out"; os.makedirs(OUT, exist_ok=True)
REP = {}
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"

def get(url, timeout=120):
    for k in range(4):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            err = e; time.sleep(3 * (k + 1))
    raise err

def s3list(bucket, prefix, delim=None, maxk=1000):
    u = f"https://{bucket}.s3.amazonaws.com/?list-type=2&prefix={prefix}&max-keys={maxk}"
    if delim: u += f"&delimiter={delim}"
    root = ET.fromstring(get(u))
    keys = [(c.find(NS + "Key").text, int(c.find(NS + "Size").text), c.find(NS + "LastModified").text)
            for c in root.findall(NS + "Contents")]
    pre = [p.find(NS + "Prefix").text for p in root.findall(NS + "CommonPrefixes")]
    return keys, pre

def scan_start(key):
    m = re.search(r"_s(\d{4})(\d{3})(\d{2})(\d{2})(\d{2})", key)
    y, j, H, M, S = map(int, m.groups())
    return datetime(y, 1, 1, H, M, S, tzinfo=timezone.utc) + timedelta(days=j - 1)

# 1. product list
for b in ("noaa-goes19", "noaa-goes18"):
    _, pre = s3list(b, "", "/")
    REP[b + "_products"] = pre
print(json.dumps(REP, indent=1))

# 2. listings + sizes + latency for yesterday 18 UTC
now = datetime.now(timezone.utc)
d = now - timedelta(days=1)
j = d.strftime("%Y/%j")
for prod in ("ABI-L2-DSRF", "ABI-L2-ACMF", "ABI-L2-ACMC", "ABI-L2-ACHAF", "ABI-L2-CODF"):
    try:
        keys, _ = s3list("noaa-goes19", f"{prod}/{j}/18/")
    except Exception as e:
        REP[prod] = f"error {e}"; continue
    lat = [(datetime.fromisoformat(k[2].replace("Z", "+00:00")) - scan_start(k[0])).total_seconds() / 60 for k in keys]
    REP[prod] = {"n_in_hour": len(keys), "sizes_MB": [round(k[1] / 1e6, 2) for k in keys][:12],
                 "latency_min": [round(x, 1) for x in lat][:12], "first": keys[0][0] if keys else None}
# GOES-18 DSRF
keys, _ = s3list("noaa-goes18", f"ABI-L2-DSRF/{j}/18/")
REP["g18_DSRF"] = {"n": len(keys), "sizes_MB": [round(k[1] / 1e6, 2) for k in keys][:6]}
# today's newest DSRF: latency of most recent
jt = now.strftime("%Y/%j"); hh = now.strftime("%H")
for h in (hh, (now - timedelta(hours=1)).strftime("%H")):
    keys, _ = s3list("noaa-goes19", f"ABI-L2-DSRF/{jt}/{h}/")
    if keys:
        k = keys[-1]
        REP["newest_DSRF"] = {"key": k[0], "modified": k[2], "probe_time": now.isoformat(),
                              "age_min": round((now - scan_start(k[0])).total_seconds() / 60, 1)}
        break
print(json.dumps(REP, indent=1, default=str))

def describe(path):
    ds = netCDF4.Dataset(path)
    info = {"dims": {k: len(v) for k, v in ds.dimensions.items()}, "vars": {}}
    for k, v in ds.variables.items():
        a = {x: (str(v.getncattr(x))[:120]) for x in v.ncattrs()}
        info["vars"][k] = {"shape": list(v.shape), "dtype": str(v.dtype), "attrs": a,
                           "chunk": str(v.chunking()), "filt": str(v.filters())}
    info["global"] = {x: str(ds.getncattr(x))[:150] for x in ds.ncattrs()}
    ds.close()
    return info

# 3. download one DSRF + one ACMF + one ACMC
files = {}
for prod in ("ABI-L2-DSRF", "ABI-L2-ACMF", "ABI-L2-ACMC"):
    keys, _ = s3list("noaa-goes19", f"{prod}/{j}/18/")
    if not keys: continue
    k = keys[0][0]
    p = f"/tmp/{prod}.nc"
    t0 = time.time(); open(p, "wb").write(get(f"https://noaa-goes19.s3.amazonaws.com/{k}")); dt = time.time() - t0
    files[prod] = p
    REP[prod + "_file"] = {"key": k, "dl_s": round(dt, 1), "desc": describe(p)}
json.dump(REP, open(f"{OUT}/report.json", "w"), indent=1, default=str)

# 4. Islip: DSR at the pixel for yesterday's scans vs Open-Meteo native 10-min
def geos_xy(ds, lat, lon):
    pr = ds.variables["goes_imager_projection"]
    req, rpol = pr.semi_major_axis, pr.semi_minor_axis
    H = pr.perspective_point_height + req
    l0 = math.radians(pr.longitude_of_projection_origin)
    la, lo = math.radians(lat), math.radians(lon)
    e2 = (req ** 2 - rpol ** 2) / req ** 2
    pc = math.atan(rpol ** 2 / req ** 2 * math.tan(la))
    rc = rpol / math.sqrt(1 - e2 * math.cos(pc) ** 2)
    sx = H - rc * math.cos(pc) * math.cos(lo - l0)
    sy = -rc * math.cos(pc) * math.sin(lo - l0)
    sz = rc * math.sin(pc)
    y = math.atan(sz / sx)
    x = math.asin(-sy / math.sqrt(sx * sx + sy * sy + sz * sz))
    return x, y

def pixel(ds, lat, lon):
    x, y = geos_xy(ds, lat, lon)
    xs, ys = ds.variables["x"][:], ds.variables["y"][:]
    return int(np.abs(ys - y).argmin()), int(np.abs(xs - x).argmin())

STN = {"KISP": (40.7939, -73.1017), "KDEN": (39.8466, -104.6562), "KSEA": (47.4447, -122.3144), "KPHX": (33.4343, -112.0116)}
cmp = {}
if "ABI-L2-DSRF" in files:
    ds = netCDF4.Dataset(files["ABI-L2-DSRF"])
    dsr_name = [k for k in ds.variables if k.upper().startswith("DSR")][0]
    REP["dsr_var"] = dsr_name
    idx = {s: pixel(ds, *ll) for s, ll in STN.items()}
    ds.close()
    hours = ["13", "15", "17", "19", "21"]
    vals = {s: {} for s in STN}
    for h in hours:
        keys, _ = s3list("noaa-goes19", f"ABI-L2-DSRF/{j}/{h}/")
        for k in keys[:6:2]:
            p = "/tmp/dsr_t.nc"
            open(p, "wb").write(get(f"https://noaa-goes19.s3.amazonaws.com/{k[0]}"))
            ds = netCDF4.Dataset(p)
            v = ds.variables[dsr_name]
            for s, (r, c) in idx.items():
                blk = v[r - 1:r + 2, c - 1:c + 2]
                vals[s][scan_start(k[0]).strftime("%H:%M")] = [None if np.ma.is_masked(blk[1, 1]) else float(blk[1, 1]),
                                                               float(blk.mean()) if blk.count() else None]
            ds.close()
    ymd = d.strftime("%Y-%m-%d")
    for s, (la, lo) in STN.items():
        u = (f"https://satellite-api.open-meteo.com/v1/archive?latitude={la}&longitude={lo}&start_date={ymd}&end_date={ymd}"
             f"&minutely_15=shortwave_radiation_instant&models=satellite_radiation_seamless&temporal_resolution=native&timezone=GMT")
        try:
            om = json.loads(get(u))
            REP.setdefault("om_raw_keys", list(om.keys()))
            blk = om.get("minutely_15") or om.get("minutely_10") or om.get("hourly") or {}
            ser = dict(zip([t[-5:] for t in blk.get("time", [])], blk.get(list(k for k in blk if k != "time")[0], []))) if blk else {}
        except Exception as e:
            ser = {"error": str(e)}
        cmp[s] = {"pixel": idx[s], "noaa": vals[s], "openmeteo": {t: ser.get(t) for t in vals[s]} if isinstance(ser, dict) else ser,
                  "om_sample": dict(list(ser.items())[:4]) if isinstance(ser, dict) else None}
REP["compare"] = cmp
json.dump(REP, open(f"{OUT}/report.json", "w"), indent=1, default=str)
print(json.dumps(cmp, indent=1))
