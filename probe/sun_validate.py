"""Independent check of the sunshine pipeline's station values (temporary).
Reference: Open-Meteo GOES-19 native 10-min instant irradiance ÷ pvlib Ineichen clear sky,
and Open-Meteo hourly means summed the Solar Output way; METAR sky cover for clear time."""
import json, sys, urllib.request, numpy as np, pandas as pd, pvlib, glob, os, csv, io, time
def fetch(u, tries=5):
    for k in range(tries):
        try:
            return urllib.request.urlopen(u, timeout=60).read()
        except Exception as e:
            err = e; time.sleep(5 * (k + 1))
    raise err
from datetime import date, datetime, timedelta, timezone
days = sorted({os.path.basename(p).split(".")[0] for p in glob.glob("bf/sun/days/*.stn.npz")})
ST = {"KISP": (40.7939, -73.1017), "KDEN": (39.8466, -104.6562), "KPHX": (33.4343, -112.0116), "KSEA": (47.4447, -122.3144),
      "KORD": (41.9786, -87.9048), "KMIA": (25.7954, -80.2901), "KBOS": (42.3606, -71.0097), "KSLC": (40.7884, -111.9778)}
out = []
for d in days:
    z = np.load(f"bf/sun/days/{d}.stn.npz"); ids = list(z["ids"])
    t0 = datetime.fromisoformat(d).replace(hour=7, tzinfo=timezone.utc); t1 = t0 + timedelta(days=1)
    for sid, (la, lo) in ST.items():
        if sid not in ids: continue
        i = ids.index(sid)
        u = (f"https://satellite-api.open-meteo.com/v1/archive?latitude={la}&longitude={lo}&start_date={d}&end_date={(t1.date()).isoformat()}"
             f"&hourly=shortwave_radiation,shortwave_radiation_instant&models=satellite_radiation_seamless&timezone=GMT")
        try:
            j = json.loads(fetch(u))["hourly"]
        except Exception as e:
            print(sid, d, "open-meteo failed", e); continue
        un = u.replace("&hourly=shortwave_radiation,shortwave_radiation_instant", "&hourly=shortwave_radiation_instant&temporal_resolution=native")
        jn = json.loads(fetch(un))["hourly"]
        ht = pd.to_datetime(j["time"], utc=True)
        hm = np.array([np.nan if v is None else v for v in j["shortwave_radiation"]])
        sel = (ht > t0) & (ht <= t1)                       # hour-ending values inside the window
        om_mean = np.nansum(hm[sel]) / 24
        nt = pd.to_datetime(jn["time"], utc=True); nv = np.array([np.nan if v is None else v for v in jn["shortwave_radiation_instant"]])
        m = (nt >= t0) & (nt < t1)
        loc = pvlib.location.Location(la, lo, altitude=float(z["sEc"][i] * 0) + 0)
        el = {"KDEN": 1656, "KSLC": 1288, "KPHX": 337}.get(sid, 10)
        loc = pvlib.location.Location(la, lo, altitude=el)
        cs = loc.get_clearsky(nt[m], model="ineichen")["ghi"].values
        sp = loc.get_solarposition(nt[m])
        use = np.isfinite(nv[m]) & (np.cos(np.radians(sp.zenith.values)) > 0.05) & (cs > 0)
        r_ref = nv[m][use].sum() / cs[use].sum()
        # METAR clear share in daylight (CLR/SKC/FEW lowest layer), IEM
        iu = (f"https://mesonet.agron.iastate.edu/cgi-bin/request/asos.py?station={sid[1:] if sid.startswith('K') else sid}&data=skyc1&tz=Etc/UTC"
              f"&format=onlycomma&latlon=no&missing=M&trace=T&report_type=3&year1={t0.year}&month1={t0.month}&day1={t0.day}&hour1=7"
              f"&year2={t1.year}&month2={t1.month}&day2={t1.day}&hour2=7")
        try:
            rows = list(csv.DictReader(io.StringIO(fetch(iu).decode())))
            tt = pd.to_datetime([r["valid"] for r in rows], utc=True)
            zz = loc.get_solarposition(tt).zenith.values
            sk = [r["skyc1"] for r, zv in zip(rows, zz) if zv < 85 and r["skyc1"] not in ("M", "")]
            met = sum(s in ("CLR", "SKC", "FEW", "NSC") for s in sk) / len(sk) if sk else None
        except Exception as e:
            met = None
        out.append({"d": d, "id": sid, "R_pipe": round(float(z["sR"][i]), 4), "R_ref": round(float(r_ref), 4),
                    "covK": round(float(z["sCovK"][i]), 3), "GHI_pipe": round(float(z["sR"][i] * z["sEc"][i]), 1), "GHI_om_hourly": round(om_mean, 1),
                    "CT_pipe": round(float(z["sCT"][i]), 3), "covC": round(float(z["sCovC"][i]), 3), "metar_clear_share": None if met is None else round(met, 3)})
json.dump(out, open("probe/sun-out/validate.json", "w"), indent=1)
for r in out: print(r)
print("pairs", len(out), "median |R_pipe-R_ref|", float(np.median([abs(r["R_pipe"]-r["R_ref"]) for r in out])) if out else None)
