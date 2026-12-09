"""Sample crops for local development + NSRDB column check (temporary)."""
import json, urllib.request, re, numpy as np, netCDF4, xml.etree.ElementTree as ET, os
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"
os.makedirs("probe/out", exist_ok=True)
def get(u): return urllib.request.urlopen(u, timeout=120).read()
def ls(prefix):
    root = ET.fromstring(get(f"https://noaa-goes19.s3.amazonaws.com/?list-type=2&prefix={prefix}"))
    return [c.find(NS + "Key").text for c in root.findall(NS + "Contents")]
day = "2026/342"
out = {}
for prod, hours, var in (("ABI-L2-DSRF", ["16", "19"], "DSR"), ("ABI-L2-ACMC", ["16", "19"], "ACM")):
    for h in hours:
        k = ls(f"{prod}/{day}/{h}/")[0]
        open("/tmp/f.nc", "wb").write(get(f"https://noaa-goes19.s3.amazonaws.com/{k}"))
        ds = netCDF4.Dataset("/tmp/f.nc"); ds.set_auto_maskandscale(False)
        pr = ds.variables["goes_imager_projection"]
        meta = {a: float(pr.getncattr(a)) for a in ("semi_major_axis", "semi_minor_axis", "perspective_point_height", "longitude_of_projection_origin")}
        x = ds.variables["x"]; y = ds.variables["y"]
        meta.update(xs=float(x.scale_factor), xo=float(x.add_offset), ys=float(y.scale_factor), yo=float(y.add_offset), nx=len(x), ny=len(y),
                    t0=ds.time_coverage_start, t1=ds.time_coverage_end)
        if prod == "ABI-L2-DSRF":
            r0, r1, c0, c1 = 400, 1400, 1000, 3500
            v = ds.variables["DSR"][r0:r1, c0:c1]; q = ds.variables["DQF"][r0:r1, c0:c1]
            meta.update(r0=r0, c0=c0, sf=float(ds.variables["DSR"].scale_factor))
            out[f"dsr_{h}"] = v; out[f"dsrq_{h}"] = q
        else:
            out[f"acm_{h}"] = ds.variables["ACM"][:]; out[f"acmq_{h}"] = ds.variables["DQF"][:]
            meta.update(r0=0, c0=0)
        out[f"meta_{prod}_{h}"] = np.frombuffer(json.dumps(meta).encode(), dtype=np.uint8)
        ds.close()
np.savez_compressed("probe/out/sample.npz", **out)
# NSRDB header check with DEMO_KEY
u = ("https://developer.nlr.gov/api/nsrdb/v2/solar/nsrdb-GOES-aggregated-v4-0-0-download.csv?api_key=DEMO_KEY&email=probe@contextclimate.io"
     "&wkt=POINT(-73.1017%2040.7939)&names=2020&interval=60&attributes=ghi,clearsky_ghi,cloud_type,solar_zenith_angle&utc=true&leap_day=true")
try:
    t = get(u).decode()
    open("probe/out/nsrdb_head.txt", "w").write("\n".join(t.splitlines()[:40]))
except Exception as e:
    open("probe/out/nsrdb_head.txt", "w").write("error " + str(e) + " " + (e.read().decode()[:400] if hasattr(e, "read") else ""))
print(os.path.getsize("probe/out/sample.npz"))
