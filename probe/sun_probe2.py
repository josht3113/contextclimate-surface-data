import json, sys, urllib.request
sys.argv = ["x"]
r = json.load(open("probe/out/report.json"))
from datetime import datetime, timedelta, timezone
d = datetime.strptime(r["ABI-L2-DSRF"]["first"].split("_s")[1][:7], "%Y%j")
ymd = d.strftime("%Y-%m-%d")
STN = {"KISP": (40.7939, -73.1017), "KDEN": (39.8466, -104.6562), "KSEA": (47.4447, -122.3144), "KPHX": (33.4343, -112.0116)}
out = {}
for s, (la, lo) in STN.items():
    u = (f"https://satellite-api.open-meteo.com/v1/archive?latitude={la}&longitude={lo}&start_date={ymd}&end_date={ymd}"
         f"&hourly=shortwave_radiation_instant&models=satellite_radiation_seamless&temporal_resolution=native&timezone=GMT")
    j = json.loads(urllib.request.urlopen(u, timeout=60).read())
    h = j["hourly"]
    ser = {t[-5:]: v for t, v in zip(h["time"], h["shortwave_radiation_instant"])}
    noaa = r["compare"][s]["noaa"]
    rows = []
    for t, (px, blk) in noaa.items():
        hh, mm = map(int, t.split(":"))
        rows.append([t, px, blk] + [ser.get(f"{(hh*60+mm+o)//60:02d}:{(hh*60+mm+o)%60:02d}") for o in (-10, 0, 10)])
    out[s] = {"om_lat": j["latitude"], "om_lon": j["longitude"], "rows": rows}
json.dump(out, open("probe/out/compare2.json", "w"), indent=1)
print(json.dumps(out, indent=0))
