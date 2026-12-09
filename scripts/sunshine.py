#!/usr/bin/env python3
"""US Sunshine Map data: GOES-19 surface sunlight and cloud mask → daily % of clear sky
and clear time over the lower 48, plus every roster station.

Sources (NOAA open data on AWS, bucket noaa-goes19):
  ABI-L2-DSRF  downward shortwave radiation at the surface, full disk, 2 km, every 10 min
  ABI-L2-ACMF  clear sky mask, full disk, 2 km, every 10 min (clear / probably clear = clear)

Per cell and per station, for each day (07:00 UTC → 07:00 UTC, which no US daylight crosses):
  % of clear sky = Σ DSR ÷ Σ clear-sky GHI over the scans with a good DSR value (sun above ~3°),
                   × the Solar Output harmonize factor (GOES → NSRDB level, by month)
                   ÷ s, where s = NSRDB clear-sky daily mean ÷ Ineichen daily mean at each
                   station with an NSRDB baseline (smoothed between stations; 1 elsewhere).
                   With s, the clear-sky day at a station equals Solar Output's.
  clear time     = share of daylight scans (sun zenith < 85°) whose pixels are clear.
Normals, departures and percentiles come from the Solar Output NSRDB baselines
(context-climate public/data/solar-ground/<ID>.json, 1998–2024).

State lives in <data>/sun (kept in the Actions cache with the rest of <data>);
published files go to <data>/site/sun.

  python scripts/sunshine.py --data data                 # hourly run
  python scripts/sunshine.py --data bf --backfill 2026-09-01 2026-09-15 --no-publish
"""
import argparse, gzip, hashlib, io, json, math, os, re, sys, time, urllib.request, urllib.error
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sun_core as sc

BUCKET = "https://noaa-goes19.s3.amazonaws.com"
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"
SITE_RAW = "https://raw.githubusercontent.com/josht3113/context-climate/main/public/"
UA = {"User-Agent": "contextclimate-pipeline/1.0 (contextclimate.io)"}
KEEP_GRID_DAYS = 100        # daily grids published (Day timeline)
KEEP_STN_DAYS = 400         # station history kept in state
PUB_STN_DAYS = 120          # station days published
FRAME_EVERY = 20            # minutes between animation frames
INTRADAY_DAYS = 3
COMPLETE_K, COMPLETE_C = 0.90, 0.85   # coverage needed for a complete day
SEASON_START = {12: 12, 1: 12, 2: 12, 3: 3, 4: 3, 5: 3, 6: 6, 7: 6, 8: 6, 9: 9, 10: 9, 11: 9}
NX2, NY2 = sc.NX // 2, sc.NY // 2
# Interim clear-sky scale (NSRDB clear sky ÷ Ineichen, by month) where no station NSRDB curve is near:
# Islip's 1998–2007 NSRDB cache. Replaced station by station as the NSRDB backfill publishes curves.
INTERIM_S = [1.072, 1.061, 1.056, 1.026, 1.029, 1.028, 1.019, 1.031, 1.041, 1.052, 1.076, 1.086]


def log(*a):
    print(*a, flush=True)


def get(url, timeout=120, tries=4):
    err = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
        except Exception as e:
            err = e
        time.sleep(2 * (k + 1))
    raise err


def s3list(prefix):
    out, token = [], None
    while True:
        u = f"{BUCKET}/?list-type=2&prefix={prefix}" + (f"&continuation-token={urllib.parse.quote(token)}" if token else "")
        root = ET.fromstring(get(u))
        out += [c.find(NS + "Key").text for c in root.findall(NS + "Contents")]
        t = root.find(NS + "NextContinuationToken")
        if t is None:
            return out
        token = t.text


import urllib.parse  # noqa: E402


def scan_time(key):
    m = re.search(r"_s(\d{4})(\d{3})(\d{2})(\d{2})(\d{2})(\d)", key)
    y, j, H, M, S, d = map(int, m.groups())
    return (datetime(y, 1, 1, H, M, S, tzinfo=timezone.utc) + timedelta(days=j - 1, seconds=d / 10)).timestamp()


def scan_id(key):
    return re.search(r"_s(\d{11})", key).group(1)     # YYYYJJJHHMM


def iso_t(s):
    return datetime.strptime(s.replace("Z", "")[:19], "%Y-%m-%dT%H:%M:%S").replace(tzinfo=timezone.utc).timestamp()


def day_of(ts):
    return (datetime.fromtimestamp(ts, timezone.utc) - timedelta(hours=sc.DAY_UTC_H)).date()


def slot366(d):
    s = d.timetuple().tm_yday - 1
    leap = d.year % 4 == 0 and (d.year % 100 != 0 or d.year % 400 == 0)
    return s + 1 if (not leap and s >= 59) else s


# ── reference data from the site repo (roster, terrain, baselines, calibration) ───
class Ref:
    def __init__(self, sdir, refresh_h=20):
        self.dir = sdir / "ref"; self.dir.mkdir(parents=True, exist_ok=True)
        self.refresh_h = refresh_h

    def _cached(self, name, url, parse):
        p = self.dir / name
        fresh = p.exists() and time.time() - p.stat().st_mtime < self.refresh_h * 3600
        if not fresh:
            try:
                b = get(url, timeout=60, tries=2)
                if b is not None:
                    parse(b)                      # validate before replacing
                    p.write_bytes(b)
            except Exception as e:
                log(f"ref {name}: {e} (keeping cached copy)" if p.exists() else f"ref {name}: {e}")
        return parse(p.read_bytes()) if p.exists() else None

    def roster(self):
        def parse(b):
            rows = re.findall(r'\["([A-Z0-9]{3,4})","([^"]*)","([A-Z]{2})",(-?[\d.]+),(-?[\d.]+),"([A-Z]{2})"\]', b.decode())
            if len(rows) < 300:
                raise ValueError("roster too short")
            return [{"id": r[0], "name": r[1], "st": r[2], "lat": float(r[3]), "lon": float(r[4]), "tz": r[5]} for r in rows]
        return self._cached("station-roster.js", SITE_RAW + "station-roster.js", parse)

    def terrain(self):
        def parse(b):
            t = json.loads(b)
            z = np.frombuffer(__import__("base64").b64decode(t["z"]), "<i2").reshape(t["ny"], t["nx"]).astype(np.float32)
            return z, t.get("el", {})
        return self._cached("terrain-conus.json", SITE_RAW + "terrain-conus.json", parse)

    def calibration(self):
        def parse(b):
            c = json.loads(b)
            h = c.get("harmonize")
            if not h or len(h) != 12:
                raise ValueError("no harmonize")
            return [float(x) if x else 1.0 for x in h]
        return self._cached("calibration.json", SITE_RAW + "data/solar-ground/calibration.json", parse) or [1.0] * 12

    def baselines(self, ids):
        """→ {id: {"clr": [366], "q": {...} | None, "ct": [366] | None}}: full NSRDB baselines, or a provisional
        clear-sky curve (q = None) for stations whose backfill is not complete yet."""
        bdir = self.dir / "base"; bdir.mkdir(exist_ok=True)
        stamp = self.dir / "base.stamp"
        if not stamp.exists() or time.time() - stamp.stat().st_mtime > self.refresh_h * 3600:
            def one(i):
                for sub, name, ok in (("", f"{i}.json", lambda j: len(j["doy"]["mean"]) == 366),
                                      ("clr/", f"{i}.clr.json", lambda j: len(j["clr"]) == 366)):
                    try:
                        b = get(SITE_RAW + f"data/solar-ground/{sub}{i}.json", timeout=60, tries=2)
                        if b is not None and ok(json.loads(b)):
                            (bdir / name).write_bytes(b)
                    except Exception:
                        pass
            with ThreadPoolExecutor(8) as ex:
                list(ex.map(one, ids))
            stamp.write_text(datetime.now(timezone.utc).isoformat())
        out = {}
        for i in ids:
            p, pc = bdir / f"{i}.json", bdir / f"{i}.clr.json"
            if p.exists():
                j = json.loads(p.read_text())
                out[i] = {"q": j["doy"], "clr": j["clr"], "ct": (j.get("ct") or {}).get("mean")}
            elif pc.exists():
                out[i] = {"q": None, "clr": json.loads(pc.read_text())["clr"], "ct": None}
        return out


# ── accumulation ──────────────────────────────────────────────────────────────────
class Statics:
    def __init__(self, ref, stations):
        z, el = ref.terrain()
        alt = np.repeat(np.repeat(np.maximum(z, 0), 2, axis=0), 2, axis=1)[: sc.NY, : sc.NX]
        self.alt = alt.ravel().astype(np.float64)
        self.stations = stations
        self.slat = np.array([s["lat"] for s in stations]); self.slon = np.array([s["lon"] for s in stations])
        self.salt = np.array([max(0.0, float(el.get(s["id"], 0) or 0)) for s in stations])
        self.h5 = str(Path(__file__).resolve().parent.parent / "static" / "sun" / "linke-us.npz")
        self._tl = {}
        # 0.1° grid (to-date grids, frames)
        self.lat2 = (sc.LAT0 + (np.arange(NY2) + 0.5) * 0.1)[:, None].repeat(NX2, 1).ravel()
        self.lon2 = (sc.LON0 + (np.arange(NX2) + 0.5) * 0.1)[None, :].repeat(NY2, 0).ravel()
        self.alt2 = self.alt.reshape(sc.NY, sc.NX)[: NY2 * 2, : NX2 * 2].reshape(NY2, 2, NX2, 2).mean((1, 3)).ravel()
        # 0.5° points for to-date weights (daily clear-sky energy, daylight length), nearest to 0.1°
        self.wlat = sc.LAT0 + (np.arange(NY2 // 5 + 1) + 0.5) * 0.5
        self.wlon = sc.LON0 + (np.arange(NX2 // 5 + 1) + 0.5) * 0.5
        WL, WO = np.meshgrid(self.wlat, self.wlon, indexing="ij")
        self.wl, self.wo = WL.ravel(), WO.ravel()
        a5 = np.full(WL.shape, 0.0)
        A2 = self.alt2.reshape(NY2, NX2)
        for i in range(WL.shape[0]):
            for j in range(WL.shape[1]):
                blk_ = A2[i * 5:(i + 1) * 5, j * 5:(j + 1) * 5]
                a5[i, j] = blk_.mean() if blk_.size else 0
        self.wa = a5.ravel()
        self.widx = ((np.arange(NY2) // 5)[:, None] * WL.shape[1] + (np.arange(NX2) // 5)[None, :]).ravel()
        self._w = {}

    def weights(self, d):
        """(daily clear-sky mean, daylight slots) on the 0.1° grid, from a 0.5° calculation."""
        if d not in self._w:
            tl = sc.linke_grid(self.h5, self.wl, self.wo, sc.month_frac(d))
            e, n = sc.daily_clear(d, self.wl, self.wo, self.wa, tl)
            self._w[d] = (e[self.widx], n[self.widx])
        return self._w[d]

    def tl(self, d):
        if d not in self._tl:
            mf = sc.month_frac(d)
            self._tl[d] = (sc.linke_grid(self.h5, sc.GLAT.ravel(), sc.GLON.ravel(), mf),
                           sc.linke_grid(self.h5, self.slat, self.slon, mf), None)
            if len(self._tl) > 6:
                self._tl.pop(next(iter(self._tl)))
        return self._tl[d]


class OpenDay:
    """Running sums for one day (cells and stations)."""

    def __init__(self, d, nst):
        self.d = d
        self.sG = np.zeros(sc.N, np.float64); self.sC = np.zeros(sc.N, np.float64)
        self.sClr = np.zeros(sc.N, np.float32); self.nD = np.zeros(sc.N, np.float32)
        self.st = np.zeros((nst, 4), np.float64)          # sG, sC, sClr, nD
        self.done_dsr, self.done_acm = set(), set()
        self.intra = []                                   # [t, [G per station], [C per station]]
        self.frames = []                                  # [(t, uint8 NY2*NX2)]

    def path(self, sdir):
        return sdir / "open" / f"{self.d.isoformat()}.npz"

    def save(self, sdir):
        p = self.path(sdir); p.parent.mkdir(parents=True, exist_ok=True)
        meta = {"d": self.d.isoformat(), "dsr": sorted(self.done_dsr), "acm": sorted(self.done_acm),
                "intra": self.intra, "ft": [f[0] for f in self.frames]}
        fr = np.stack([f[1] for f in self.frames]) if self.frames else np.zeros((0, NY2 * NX2), np.uint8)
        tmp = p.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, sG=self.sG.astype(np.float32), sC=self.sC.astype(np.float32), sClr=self.sClr, nD=self.nD,
                            st=self.st, fr=fr, meta=np.frombuffer(json.dumps(meta).encode(), np.uint8))
        os.replace(tmp, p)

    @classmethod
    def load(cls, p, nst):
        z = np.load(p)
        meta = json.loads(bytes(z["meta"]).decode())
        o = cls(date.fromisoformat(meta["d"]), nst)
        o.sG = z["sG"].astype(np.float64); o.sC = z["sC"].astype(np.float64); o.sClr = z["sClr"]; o.nD = z["nD"]
        if z["st"].shape[0] == nst:
            o.st = z["st"]
        o.done_dsr, o.done_acm = set(meta["dsr"]), set(meta["acm"])
        o.intra = meta["intra"]
        o.frames = list(zip(meta["ft"], list(z["fr"])))
        return o


class Reader:
    """Downloads a full-disk file and returns the window covering the grid + stations."""

    def __init__(self, stations):
        self.maps = {}
        self.stations = stations

    @staticmethod
    def fetch(key):
        """Download only (safe in threads)."""
        return get(f"{BUCKET}/{key}")

    def read(self, key, var, b=None):
        """Decode (netCDF4/HDF5 is not thread-safe: call from one thread)."""
        import netCDF4
        if b is None:
            b = self.fetch(key)
        if b is None:
            return None
        ds = netCDF4.Dataset("mem.nc", memory=b)
        try:
            ds.set_auto_maskandscale(False)
            pr = ds.variables["goes_imager_projection"]
            attrs = {a: float(pr.getncattr(a)) for a in ("semi_major_axis", "semi_minor_axis", "perspective_point_height", "longitude_of_projection_origin")}
            xv, yv = ds.variables["x"], ds.variables["y"]
            sig = (attrs["longitude_of_projection_origin"], float(xv.add_offset), float(xv.scale_factor), len(xv), float(yv.add_offset), len(yv))
            if sig not in self.maps:
                geos = sc.Geos.from_attrs(attrs)
                xs = np.arange(len(xv)) * float(xv.scale_factor) + float(xv.add_offset)
                ys = np.arange(len(yv)) * float(yv.scale_factor) + float(yv.add_offset)
                # window: every grid cell + every station, 3-pixel margin
                plat = np.concatenate([sc.GLAT.ravel()[:: 7], [s["lat"] for s in self.stations]])
                plon = np.concatenate([sc.GLON.ravel()[:: 7], [s["lon"] for s in self.stations]])
                cx, cy = geos.to_xy(plat, plon)
                c = np.rint((cx - xs[0]) / (xs[1] - xs[0])); r = np.rint((cy - ys[0]) / (ys[1] - ys[0]))
                r0, r1 = int(max(0, np.nanmin(r) - 3)), int(min(len(ys), np.nanmax(r) + 4))
                c0, c1 = int(max(0, np.nanmin(c) - 3)), int(min(len(xs), np.nanmax(c) + 4))
                M = sc.Mapping(geos, xs, ys, r0, r1, c0, c1, len(ys))
                spx = M.pixel_of(geos, [s["lat"] for s in self.stations], [s["lon"] for s in self.stations])
                self.maps[sig] = (M, spx)
                log(f"mapping {sig[0]}: window rows {r0}–{r1}, cols {c0}–{c1}; stations without a pixel: {(spx < 0).sum()}")
            M, spx = self.maps[sig]
            v = ds.variables[var]
            arr = v[M.r0:M.r1, M.c0:M.c1]
            dq = ds.variables["DQF"][M.r0:M.r1, M.c0:M.c1]
            sf = float(getattr(v, "scale_factor", 1.0)); fill = int(getattr(v, "_FillValue", 65535))
            t0, t1 = iso_t(ds.time_coverage_start), iso_t(ds.time_coverage_end)
        finally:
            ds.close()
        return {"M": M, "spx": spx, "arr": arr, "dq": dq, "sf": sf, "fill": fill, "t0": t0, "t1": t1}


def any_daylight(ts):
    cz, _ = sc.sun(ts, np.array([25.0, 49.0, 25.0, 49.0, 37.0, 18.4]), np.array([-66.5, -66.5, -125.0, -125.0, -96.0, -66.0]))
    return bool((cz > 0.02).any())


def process_dsr(od, rd, S, cal, tls):
    M, spx = rd["M"], rd["spx"]
    raw = rd["arr"]
    # keep "degraded" values too (DQF 1): NOAA flags most low-sun retrievals that way, which in winter is
    # most of the afternoon; Open-Meteo's GOES-19 feed (and so Solar Output) keeps them as well
    good = (raw != rd["fill"]) & (rd["dq"] <= 1)
    vals = raw.astype(np.float64) * rd["sf"]
    g, valid = M.mean(vals, good)
    tcell = rd["t0"] + M.frac_row * (rd["t1"] - rd["t0"])
    cz, r = sc.sun(tcell, sc.GLAT.ravel(), sc.GLON.ravel())
    tl_g, tl_s, _ = tls
    C = sc.ineichen(cz, r, S.alt, tl_g)
    use = valid & (cz > sc.CZ_MIN) & (C > 0)
    od.sG[use] += g[use]; od.sC[use] += C[use]
    # stations
    nr = M.r1 - M.r0
    gv = vals.ravel(); gg = good.ravel()
    ts = rd["t0"] + ((spx // (M.c1 - M.c0)) + M.r0) / M.nrows_full * (rd["t1"] - rd["t0"])
    czs, rs = sc.sun(ts, S.slat, S.slon)
    Cs = sc.ineichen(czs, rs, S.salt, tl_s)
    Gs = np.where((spx >= 0) & gg[np.maximum(spx, 0)], gv[np.maximum(spx, 0)], np.nan)
    us = np.isfinite(Gs) & (czs > sc.CZ_MIN) & (Cs > 0)
    od.st[us, 0] += Gs[us]; od.st[us, 1] += Cs[us]
    tmid = rd["t0"] + 0.15 * (rd["t1"] - rd["t0"])
    od.intra.append([round(tmid), [None if not np.isfinite(x) else round(float(x), 1) for x in Gs],
                     [round(float(x), 1) for x in Cs]])
    # animation frame: instantaneous % of clear sky on the 0.1° grid
    mins = int(round((rd["t0"] % 3600) / 60.0))
    if mins % FRAME_EVERY < 5:
        G2 = np.where(use, g, np.nan).reshape(sc.NY, sc.NX)[: NY2 * 2, : NX2 * 2].reshape(NY2, 2, NX2, 2)
        C2 = np.where(use, C, np.nan).reshape(sc.NY, sc.NX)[: NY2 * 2, : NX2 * 2].reshape(NY2, 2, NX2, 2)
        cz2 = cz.reshape(sc.NY, sc.NX)[: NY2 * 2, : NX2 * 2].reshape(NY2, 2, NX2, 2).mean((1, 3))
        with np.errstate(invalid="ignore", divide="ignore"):
            k = np.nanmean(G2, (1, 3)) / np.nanmean(C2, (1, 3)) * cal
        k = np.where((cz2 > 0.1) & np.isfinite(k), np.clip(np.rint(k * 200), 0, 254), 255).astype(np.uint8)
        od.frames.append((round(rd["t0"]), k.ravel()))


def process_acm(od, rd, S):
    M, spx = rd["M"], rd["spx"]
    a = rd["arr"]
    good = (a != rd["fill"]) & ((rd["dq"] == 0) | (rd["dq"] == 6))
    clear = ((a == 0) | (a == 1)).astype(np.float64)
    f, valid = M.mean(clear, good)
    tcell = rd["t0"] + M.frac_row * (rd["t1"] - rd["t0"])
    cz, _ = sc.sun(tcell, sc.GLAT.ravel(), sc.GLON.ravel())
    day = valid & (cz > math.cos(math.radians(sc.ZMAX)))
    od.sClr[day] += f[day]; od.nD[day] += 1
    gv, gg = clear.ravel(), good.ravel()
    ts = rd["t0"] + ((spx // (M.c1 - M.c0)) + M.r0) / M.nrows_full * (rd["t1"] - rd["t0"])
    czs, _ = sc.sun(ts, S.slat, S.slon)
    ok = (spx >= 0) & gg[np.maximum(spx, 0)] & (czs > math.cos(math.radians(sc.ZMAX)))
    od.st[ok, 2] += gv[spx[ok]]; od.st[ok, 3] += 1


# ── finalize a day ───────────────────────────────────────────────────────────────
def day_arrays(od, S):
    """Running sums → (R, CT, covK, covC) for cells and stations (floats, NaN = none)."""
    d = od.d
    tl_g, tl_s, _ = S.tl(d)
    Ec, nday = sc.daily_clear(d, sc.GLAT.ravel(), sc.GLON.ravel(), S.alt, tl_g)
    Ecs, ndays = sc.daily_clear(d, S.slat, S.slon, S.salt, tl_s)
    with np.errstate(invalid="ignore", divide="ignore"):
        g = dict(R=np.where(od.sC > 0, od.sG / od.sC, np.nan), CT=np.where(od.nD > 0, od.sClr / od.nD, np.nan),
                 covK=np.where(Ec > 0, od.sC / (Ec * 144), 0), covC=np.where(nday > 0, od.nD / (nday / 2.0), 0))
        st = dict(sR=np.where(od.st[:, 1] > 0, od.st[:, 0] / od.st[:, 1], np.nan),
                  sCT=np.where(od.st[:, 3] > 0, od.st[:, 2] / od.st[:, 3], np.nan),
                  sCovK=np.where(Ecs > 0, od.st[:, 1] / (Ecs * 144), 0), sCovC=np.where(ndays > 0, od.st[:, 3] / (ndays / 2.0), 0),
                  sEc=Ecs, sNday=ndays)
    return g, st


def finalize(od, S, sdir):
    g, st = day_arrays(od, S)
    dd = sdir / "days"; dd.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dd / f"{od.d.isoformat()}.npz", R=u8(g["R"], 200), CT=u8(g["CT"], 250),
                        covK=u8(np.clip(g["covK"], 0, 1), 250), covC=u8(np.clip(g["covC"], 0, 1), 250))
    np.savez_compressed(dd / f"{od.d.isoformat()}.stn.npz", ids=np.array([s["id"] for s in S.stations]), **st)


def unq(a, scale):
    a = a.astype(np.float64)
    return np.where(a == 255, np.nan, a / scale)


# ── publishing ───────────────────────────────────────────────────────────────────
def coarse_s(S, d, base, tl_s):
    """Station clear-sky scale for the date and the smooth grid field (0.05°)."""
    Ecs, _ = sc.daily_clear(d, S.slat, S.slon, S.salt, tl_s)
    sl = slot366(d)
    s0 = INTERIM_S[d.month - 1]
    svals, la, lo = np.full(len(S.stations), s0), [], []
    for i, s in enumerate(S.stations):
        b = base.get(s["id"])
        if b and b["clr"][sl] and Ecs[i] > 1:
            svals[i] = float(np.clip(b["clr"][sl] / Ecs[i], 0.8, 1.2))
            if s["lon"] > -126 and s["lat"] > 23:
                la.append(s["lat"]); lo.append(s["lon"])
    have = np.array([bool(base.get(s["id"])) for s in S.stations])
    m = have & (S.slat > 23)
    # coarse 0.5° field, bilinear to 0.05°
    cla = np.arange(sc.LAT0 - 0.25, sc.LAT0 + sc.NY * sc.RES + 0.5, 0.5)
    clo = np.arange(sc.LON0 - 0.25, sc.LON0 + sc.NX * sc.RES + 0.5, 0.5)
    CLA, CLO = np.meshgrid(cla, clo, indexing="ij")
    f = sc.gauss_field(S.slat[m], S.slon[m], svals[m], CLA, CLO, default=s0)
    yi = np.interp(sc.LATS, cla, np.arange(len(cla))); xi = np.interp(sc.LONS, clo, np.arange(len(clo)))
    y0 = np.floor(yi).astype(int); x0 = np.floor(xi).astype(int)
    y1 = np.minimum(y0 + 1, len(cla) - 1); x1 = np.minimum(x0 + 1, len(clo) - 1)
    wy = (yi - y0)[:, None]; wx = (xi - x0)[None, :]
    grid = (f[y0][:, x0] * (1 - wy) * (1 - wx) + f[y0][:, x1] * (1 - wy) * wx + f[y1][:, x0] * wy * (1 - wx) + f[y1][:, x1] * wy * wx)
    return svals, grid.ravel()


def pct_rank(q, sl, v):
    keys = ("min", "p05", "p10", "p25", "p50", "p75", "p90", "p95", "max")
    qs = (0, 5, 10, 25, 50, 75, 90, 95, 100)
    vals = [q[k][sl] for k in keys]
    if any(x is None for x in vals) or v is None or not np.isfinite(v):
        return None
    if v <= vals[0]:
        return 0.0
    if v >= vals[-1]:
        return 100.0
    for i in range(8):
        if v <= vals[i + 1]:
            return qs[i] + (qs[i + 1] - qs[i]) * (v - vals[i]) / max(1e-6, vals[i + 1] - vals[i])
    return 100.0


def u8(x, scale):
    return np.where(np.isfinite(x), np.clip(np.rint(x * scale), 0, 254), 255).astype(np.uint8)


def gz(b):
    return gzip.compress(b, 6, mtime=0)


def season_start(d):
    m = SEASON_START[d.month]
    y = d.year - 1 if (m == 12 and d.month < 12) else d.year
    return date(y, m, 1)


def derive(d, kind, obj, S, base, cal, ids, sdir, out, bver, grids=True):
    """Everything published for one day, cached for finalized days by (baseline, harmonize)."""
    h = cal[d.month - 1]
    stamp = f"{bver}|{h}|{len(ids)}|{int(grids)}"
    cp = sdir / "derived" / f"{d.isoformat()}.npz"
    if kind == "final" and cp.exists():
        z = np.load(cp, allow_pickle=False)
        if str(z["stamp"]) == stamp:
            return {k: z[k] for k in z.files}
    tl_g, tl_s, _ = S.tl(d)
    svals, sgrid = coarse_s(S, d, base, tl_s)
    if kind == "final":
        z = np.load(sdir / "days" / f"{d.isoformat()}.stn.npz")
        if list(z["ids"]) == ids:
            sR, sCT, sCovK, sCovC, Ecs, ndays = z["sR"], z["sCT"], z["sCovK"], z["sCovC"], z["sEc"], z["sNday"]
        else:
            log(f"{d}: station list changed since the day was built; its station values are left empty")
            sR = np.full(len(ids), np.nan); sCT = sR.copy(); sCovK = np.zeros(len(ids)); sCovC = sCovK.copy()
            Ecs, ndays = sc.daily_clear(d, S.slat, S.slon, S.salt, tl_s)
        gp = sdir / "days" / f"{d.isoformat()}.npz"
        if grids and gp.exists():
            z = np.load(gp)
            R, CT, covK, covC = unq(z["R"], 200), unq(z["CT"], 250), unq(z["covK"], 250), unq(z["covC"], 250)
        else:
            grids = False
    else:
        g_, st_ = day_arrays(obj, S)
        R, CT, covK, covC = g_["R"], g_["CT"], g_["covK"], g_["covC"]
        sR, sCT, sCovK, sCovC, Ecs, ndays = st_["sR"], st_["sCT"], st_["sCovK"], st_["sCovC"], st_["sEc"], st_["sNday"]
    sK = sR * h / svals
    sl = slot366(d)
    nst = len(ids)
    g = np.full(nst, np.nan); p = np.full(nst, np.nan); kn = np.full(nst, np.nan); cn = np.full(nst, np.nan)
    compK = sCovK >= COMPLETE_K; compC = sCovC >= COMPLETE_C
    for i, sid in enumerate(ids):
        b = base.get(sid)
        if not b:
            continue
        clr = b["clr"][sl]
        if clr and np.isfinite(sK[i]):
            g[i] = sK[i] * clr
            if compK[i] and b["q"]:
                v = pct_rank(b["q"], sl, g[i]); p[i] = np.nan if v is None else v
        if clr and b["q"] and b["q"]["mean"][sl] is not None:
            kn[i] = b["q"]["mean"][sl] / clr
        if b["ct"] and b["ct"][sl] is not None:
            cn[i] = b["ct"][sl]
    res = {"stamp": np.array(stamp), "sK": sK, "sCT": sCT, "compK": compK, "compC": compC, "g": g, "p": p, "kn": kn, "cn": cn,
           "sEc": Ecs, "sNday": ndays, "e": Ecs * svals, "hasgrid": np.array(grids)}
    if grids:
        K = R * h / sgrid
        blob = u8(K, 200).tobytes() + u8(CT, 250).tobytes() + u8(np.clip(covK, 0, 1), 250).tobytes() + u8(np.clip(covC, 0, 1), 250).tobytes()
        blk = lambda a: a.reshape(sc.NY, sc.NX)[: NY2 * 2, : NX2 * 2].reshape(NY2, 2, NX2, 2)
        with np.errstate(invalid="ignore"):
            k2 = np.where(blk(covK).min((1, 3)) >= COMPLETE_K, np.nanmean(blk(K), (1, 3)), np.nan).ravel()
            c2 = np.where(blk(covC).min((1, 3)) >= COMPLETE_C, np.nanmean(blk(CT), (1, 3)), np.nan).ravel()
        res.update(grid=np.frombuffer(gz(blob), np.uint8), k2=u8(k2, 200), c2=u8(c2, 250))
    if kind == "final":
        cp.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cp, **res)
    return res


def publish(sdir, site, S, ref, cal, open_days, closed, now_ts):
    out = site / "sun"
    for sub in ("d", "td", "frames", "intraday"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    ids = [s["id"] for s in S.stations]
    nst = len(ids)
    base = ref.baselines(ids)
    bver = hashlib.md5(json.dumps(sorted((k, v["clr"][100], v["clr"][300], (v["q"] or {"mean": [None] * 366})["mean"][100], (v["ct"] or [None] * 366)[100]) for k, v in base.items())).encode()).hexdigest()[:10]

    recs = {}
    for p in sorted((sdir / "days").glob("*.stn.npz")) if (sdir / "days").exists() else []:
        recs[date.fromisoformat(p.name.split(".")[0])] = ("final", p)
    for od in open_days:
        recs[od.d] = ("open", od)
    if not recs:
        log("nothing to publish"); return
    latest = max(recs)
    pub_days = [latest - timedelta(days=k) for k in range(PUB_STN_DAYS - 1, -1, -1)]
    first = min(season_start(pub_days[0]), date(pub_days[0].year, pub_days[0].month, 1))
    span = [first + timedelta(days=k) for k in range((latest - first).days + 1)]
    grid_days = {latest - timedelta(days=k) for k in range(KEEP_GRID_DAYS)}

    # per-day derived values (None for days with no data)
    DV = {}
    for d in span:
        if d in recs:
            DV[d] = derive(d, recs[d][0], recs[d][1], S, base, cal, ids, sdir, out, bver, grids=d in grid_days)
            if d in grid_days and bool(DV[d]["hasgrid"]):
                fp = out / "d" / f"{d.isoformat()}.bin.gz"
                b = DV[d]["grid"].tobytes()
                if not fp.exists() or fp.read_bytes() != b:
                    fp.write_bytes(b)

    keep = {d.isoformat() for d in grid_days if d in DV and bool(DV[d]["hasgrid"])}

    # station day arrays over the span
    nd = len(span)
    A = {f: np.full((nd, nst), np.nan) for f in ("k", "c", "e", "p", "kn", "cn", "wk", "wc")}
    CK = np.zeros((nd, nst), bool); CC = np.zeros((nd, nst), bool)
    for j, d in enumerate(span):
        v = DV.get(d)
        if v is None:
            _, tl_s, _ = S.tl(d)
            A["wk"][j], A["wc"][j] = sc.daily_clear(d, S.slat, S.slon, S.salt, tl_s)
            continue
        A["k"][j], A["c"][j], A["e"][j], A["p"][j], A["kn"][j], A["cn"][j] = v["sK"], v["sCT"], v["e"], v["p"], v["kn"], v["cn"]
        A["wk"][j], A["wc"][j] = v["sEc"], v["sNday"]
        CK[j], CC[j] = v["compK"] & np.isfinite(v["sK"]), v["compC"] & np.isfinite(v["sCT"])
    # normal arrays per station (366 slots): mean GHI, clear-sky, clear time
    NM = np.full((nst, 366), np.nan); NC = np.full((nst, 366), np.nan); NT = np.full((nst, 366), np.nan)
    for i, sid in enumerate(ids):
        b = base.get(sid)
        if b and b["q"]:
            NM[i] = [np.nan if x is None else x for x in b["q"]["mean"]]
            NC[i] = [np.nan if not x else x for x in b["clr"]]
            if b["ct"]:
                NT[i] = [np.nan if x is None else x for x in b["ct"]]
    slots = np.array([slot366(d) for d in span])
    # cumulative sums for to-date
    z = lambda a: np.where(np.isfinite(a), a, 0.0)
    cK = np.cumsum(np.where(CK, z(A["k"]) * A["wk"], 0), 0); cKw = np.cumsum(np.where(CK, A["wk"], 0), 0); cKn = np.cumsum(CK, 0)
    cC = np.cumsum(np.where(CC, z(A["c"]) * A["wc"], 0), 0); cCw = np.cumsum(np.where(CC, A["wc"], 0), 0); cCn = np.cumsum(CC, 0)
    NMd, NCd, NTd = NM[:, slots].T, NC[:, slots].T, NT[:, slots].T          # (nd, nst)
    cNM = np.cumsum(z(NMd), 0); cNC = np.cumsum(z(NCd), 0); cNT = np.cumsum(z(NTd) * A["wc"], 0); cNTw = np.cumsum(np.where(np.isfinite(NTd), A["wc"], 0), 0)
    pos = {d: j for j, d in enumerate(span)}

    def rng(c, j0, j1):
        return c[j1] - (c[j0 - 1] if j0 > 0 else 0)

    rows = {}
    for d in pub_days:
        j = pos[d]
        r = {f: A[f][j] for f in ("k", "c", "e", "p", "kn", "cn")}
        r["q"] = CK[j].astype(int) | (CC[j].astype(int) << 1)
        is_open = recs.get(d, ("",))[0] == "open"
        for tag, start in (("m", date(d.year, d.month, 1)), ("s", season_start(d))):
            # a day still in progress only counts once it is complete
            j0 = pos[start]; n_exp = max(1, j - j0 + 1 - (0 if not is_open else 1))
            with np.errstate(invalid="ignore", divide="ignore"):
                kk = np.where((rng(cKn, j0, j) >= 0.85 * n_exp) & (rng(cKw, j0, j) > 0), rng(cK, j0, j) / rng(cKw, j0, j), np.nan)
                cc = np.where((rng(cCn, j0, j) >= 0.85 * n_exp) & (rng(cCw, j0, j) > 0), rng(cC, j0, j) / rng(cCw, j0, j), np.nan)
                kn = np.where(rng(cNC, j0, j) > 0, rng(cNM, j0, j) / rng(cNC, j0, j), np.nan)
                cn = np.where(rng(cNTw, j0, j) > 0, rng(cNT, j0, j) / rng(cNTw, j0, j), np.nan)
            r[tag + "k"], r[tag + "c"], r[tag + "kn"], r[tag + "cn"] = kk, cc, kn, cn
        rows[d] = r
    # to-date grids (0.1°): rebuilt when any day in the period is open or the file is missing / stale
    tdst_p = sdir / "tdstamp.json"
    tdst = json.loads(tdst_p.read_text()) if tdst_p.exists() else {}
    n2 = NY2 * NX2
    for d in sorted(grid_days):
        if d.isoformat() not in keep:
            continue
        fp = out / "td" / f"{d.isoformat()}.bin.gz"
        planes, stamp_parts = [], []
        for start in (date(d.year, d.month, 1), season_start(d)):
            ds = [x for x in span if start <= x <= d]
            stamp_parts += [str(DV[x]["stamp"]) + ("o" if recs[x][0] == "open" else "") if x in DV else "-" for x in ds]
        stamp = hashlib.md5("|".join(stamp_parts).encode()).hexdigest()[:12]
        if fp.exists() and tdst.get(d.isoformat()) == stamp:
            continue
        for start in (date(d.year, d.month, 1), season_start(d)):
            ds = [x for x in span if start <= x <= d]
            n_exp = max(1, len(ds) - (1 if recs[d][0] == "open" else 0))
            sk = np.zeros(n2); swk = np.zeros(n2); scc = np.zeros(n2); swc = np.zeros(n2); nk = np.zeros(n2); nc = np.zeros(n2)
            for x in ds:
                v = DV.get(x)
                if v is None or not bool(v["hasgrid"]):
                    continue
                e2, w2 = S.weights(x)
                k2, c2 = unq(v["k2"], 200), unq(v["c2"], 250)
                mk = np.isfinite(k2); mc = np.isfinite(c2)
                sk[mk] += k2[mk] * e2[mk]; swk[mk] += e2[mk]; nk[mk] += 1
                scc[mc] += c2[mc] * w2[mc]; swc[mc] += w2[mc]; nc[mc] += 1
            with np.errstate(invalid="ignore", divide="ignore"):
                planes += [u8(np.where((nk >= 0.85 * n_exp) & (swk > 0), sk / swk, np.nan), 200),
                           u8(np.where((nc >= 0.85 * n_exp) & (swc > 0), scc / swc, np.nan), 250)]
        fp.write_bytes(gz(b"".join(p.tobytes() for p in planes)))
        tdst[d.isoformat()] = stamp
    tdst = {k: v for k, v in tdst.items() if date.fromisoformat(k) in grid_days}
    tdst_p.write_text(json.dumps(tdst))

    # frames + intraday
    (sdir / "frames").mkdir(exist_ok=True); (sdir / "intraday").mkdir(exist_ok=True)
    for od in list(open_days) + list(closed):
        if od.frames:
            (out / "frames" / f"{od.d.isoformat()}.bin.gz").write_bytes(gz(b"".join(f[1].tobytes() for f in od.frames)))
            (sdir / "frames" / f"{od.d.isoformat()}.json").write_text(json.dumps([f[0] for f in od.frames]))
        if od.intra:
            (sdir / "intraday" / f"{od.d.isoformat()}.json").write_text(json.dumps(intraday_json(od, S, base, cal, ids), separators=(",", ":")))
    fr_index, intra_days = {}, []
    for p in sorted((sdir / "frames").glob("*.json")):
        d = date.fromisoformat(p.stem)
        if d <= latest - timedelta(days=INTRADAY_DAYS):
            p.unlink(); (out / "frames" / f"{d.isoformat()}.bin.gz").unlink(missing_ok=True); continue
        fr_index[d.isoformat()] = json.loads(p.read_text())
    for p in sorted((sdir / "intraday").glob("*.json")):
        d = date.fromisoformat(p.stem)
        if d <= latest - timedelta(days=INTRADAY_DAYS):
            p.unlink(); continue
        (out / "intraday" / p.name).write_bytes(p.read_bytes()); intra_days.append(d.isoformat())
    for p in (out / "intraday").glob("*.json"):
        if p.stem not in intra_days:
            p.unlink()
    for sub in ("d", "td"):
        for p in (out / sub).glob("*.bin.gz"):
            if p.name.split(".")[0] not in keep:
                p.unlink()
    for p in (sdir / "derived").glob("*.npz") if (sdir / "derived").exists() else []:
        if date.fromisoformat(p.stem) < first:
            p.unlink()
    for p in (sdir / "days").glob("*.npz") if (sdir / "days").exists() else []:
        dd_ = date.fromisoformat(p.name.split(".")[0])
        if not p.name.endswith(".stn.npz") and dd_ not in grid_days:
            p.unlink()                     # grids beyond the Day timeline; station values stay

    # stations.json
    def enc(a, scale):
        return [None if not np.isfinite(x) else int(round(x * scale)) for x in a]
    fields = [("k", 1000), ("c", 1000), ("e", 10), ("p", 10), ("kn", 1000), ("cn", 1000),
              ("mk", 1000), ("mc", 1000), ("mkn", 1000), ("mcn", 1000), ("sk", 1000), ("sc", 1000), ("skn", 1000), ("scn", 1000)]
    have = [d for d in pub_days if d in recs]
    V = {f: [[None] * len(have) for _ in range(nst)] for f, _ in fields}
    V["q"] = [[0] * len(have) for _ in range(nst)]
    for jj, d in enumerate(have):
        r = rows[d]
        for f, sc_ in fields:
            col = enc(r[f], sc_)
            for i in range(nst):
                V[f][i][jj] = col[i]
        for i in range(nst):
            V["q"][i][jj] = int(r["q"][i])
    (out / "stations.json").write_text(json.dumps({"days": [d.isoformat() for d in have], "scale": dict(fields), "v": V}, separators=(",", ":")))
    norm = {}
    for i, sid in enumerate(ids):
        if sid in base and base[sid]["q"]:
            with np.errstate(invalid="ignore", divide="ignore"):
                norm[sid] = [enc(NM[i] / NC[i], 1000), enc(NT[i], 1000)]
    (out / "normals.json").write_text(json.dumps({"years": [1998, 2024], "src": "NSRDB GOES PSM v4 (National Laboratory of the Rockies), pooled ±7 days", "n": norm}, separators=(",", ":")))
    last_scan = max([max(r[0] for r in od.intra) for od in open_days if od.intra], default=None)
    idx = {
        "v": 1, "built": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "latest": latest.isoformat(), "last_scan": last_scan,
        "open": [od.d.isoformat() for od in open_days],
        "grid_days": sorted(keep), "frames": fr_index, "frame_every_min": FRAME_EVERY, "intraday": intra_days,
        "grid": {"lon0": sc.LON0, "lat0": sc.LAT0, "res": sc.RES, "nx": sc.NX, "ny": sc.NY,
                 "planes": ["pct_clear_x2", "clear_time_x250", "cov_k_x250", "cov_c_x250"]},
        "td": {"res": 0.1, "nx": NX2, "ny": NY2, "planes": ["month_pct_x2", "month_ct_x250", "season_pct_x2", "season_ct_x250"]},
        "day_utc_h": sc.DAY_UTC_H, "complete": [COMPLETE_K, COMPLETE_C],
        "harmonize": cal, "normals": sum(1 for v in base.values() if v["q"]), "clear_ref": len(base),
        "stations": [{"id": s["id"], "name": s["name"], "st": s["st"], "lat": s["lat"], "lon": s["lon"], "tz": s["tz"]} for s in S.stations],
        "src": "NOAA GOES-19 ABI L2 surface shortwave (DSR) and clear sky mask (ACM), full disk, NOAA Open Data on AWS",
    }
    (out / "index.json").write_text(json.dumps(idx, separators=(",", ":")))
    log(f"published: latest {latest}, {len(keep)} daily grids, {len(have)} station days, {len(base)} station normals")


def intraday_json(od, S, base, cal, ids):
    """Per-station 10-minute series: t (epoch s), G (harmonized), clear sky (scaled to NSRDB)."""
    _, tl_s, _ = S.tl(od.d)
    svals, _ = coarse_s(S, od.d, base, tl_s)
    h = cal[od.d.month - 1]
    rows = sorted(od.intra, key=lambda r: r[0])
    return {"d": od.d.isoformat(), "t": [r[0] for r in rows],
            "g": [[None if r[1][i] is None else round(r[1][i] * h) for r in rows] for i in range(len(ids))],
            "c": [[round(r[2][i] * svals[i]) for r in rows] for i in range(len(ids))]}


# ── main ─────────────────────────────────────────────────────────────────────────
def list_day(d, prod, until_ts):
    t0, t1 = sc.day_window(d)
    keys = []
    h = t0
    while h < min(t1, until_ts):
        dt = datetime.fromtimestamp(h, timezone.utc)
        keys += s3list(f"{prod}/{dt:%Y}/{dt:%j}/{dt:%H}/")
        h += 3600
    return [k for k in keys if t0 <= scan_time(k) < t1]


def run(a):
    sdir = Path(a.data) / "sun"; sdir.mkdir(parents=True, exist_ok=True)
    site = Path(a.data) / "site"
    ref = Ref(sdir)
    roster = ref.roster()
    if not roster:
        sys.exit("no station roster")
    stations = [s for s in roster if s["st"] not in ("AK", "HI")]
    S = Statics(ref, stations)
    cal = ref.calibration()
    rd = Reader(stations)
    now = time.time()

    if a.backfill:
        d0, d1 = date.fromisoformat(a.backfill[0]), date.fromisoformat(a.backfill[1])
        targets = [d0 + timedelta(days=k) for k in range((d1 - d0).days + 1)]
        until = now
    else:
        today = day_of(now)
        targets = [today - timedelta(days=1), today]
        until = now
    if a.merge:
        for p in Path(a.merge).glob("**/sun/days/*.npz"):
            q = sdir / "days" / p.name
            if not q.exists():
                q.parent.mkdir(parents=True, exist_ok=True); q.write_bytes(p.read_bytes()); log(f"merged {p.name}")
    nst = len(stations)
    budget = a.max_scans
    t_start = time.time()
    open_days, closed = [], []
    for d in targets:
        if (sdir / "days" / f"{d.isoformat()}.stn.npz").exists():
            continue
        p = sdir / "open" / f"{d.isoformat()}.npz"
        od = OpenDay.load(p, nst) if p.exists() else OpenDay(d, nst)
        _, t1 = sc.day_window(d)
        dsr = [k for k in list_day(d, "ABI-L2-DSRF", until) if scan_id(k) not in od.done_dsr]
        acm = [k for k in list_day(d, "ABI-L2-ACMF", until) if scan_id(k) not in od.done_acm]
        log(f"{d}: {len(dsr)} new DSR scans, {len(acm)} new cloud-mask scans")
        tls = S.tl(d)
        jobs = [(k, "DSR") for k in dsr] + [(k, "ACM") for k in acm]
        jobs.sort(key=lambda j: scan_time(j[0]))
        with ThreadPoolExecutor(3) as ex:
            futs = {}
            pending = list(jobs)

            def submit():
                while pending and len(futs) < 4:
                    k, var = pending.pop(0)
                    if not any_daylight(scan_time(k) + 300):
                        (od.done_dsr if var == "DSR" else od.done_acm).add(scan_id(k)); continue
                    futs[ex.submit(rd.fetch, k)] = (k, var)
            submit()
            while futs:
                fut = next(iter(futs))
                k, var = futs.pop(fut)
                try:
                    b = fut.result()
                    r = rd.read(k, var, b) if b is not None else None
                except Exception as e:
                    log(f"  {k.split('/')[-1]}: {e}"); r = None; budget -= 1
                if r is not None:
                    (process_dsr(od, r, S, cal[d.month - 1], tls) if var == "DSR" else process_acm(od, r, S))
                    (od.done_dsr if var == "DSR" else od.done_acm).add(scan_id(k))
                    budget -= 1
                if budget <= 0 or time.time() - t_start > a.max_minutes * 60:
                    pending.clear()
                submit()
        od.save(sdir)
        complete_lists = budget > 0 and time.time() - t_start <= a.max_minutes * 60
        if now > t1 + 45 * 60 and (complete_lists or now > t1 + 6 * 3600):
            finalize(od, S, sdir)
            closed.append(od)
            od.path(sdir).unlink(missing_ok=True)
            log(f"{d}: finalized")
        else:
            open_days.append(od)
        if budget <= 0:
            log("scan budget reached"); break
    # drop stale open days and old finalized ones
    for p in (sdir / "open").glob("*.npz") if (sdir / "open").exists() else []:
        if date.fromisoformat(p.stem.split(".")[0]) not in targets and not a.backfill:
            p.unlink()
    if (sdir / "days").exists():
        for p in (sdir / "days").glob("*.npz"):
            if date.fromisoformat(p.name.split(".")[0]) < date.today() - timedelta(days=KEEP_STN_DAYS):
                p.unlink()
    if not a.no_publish:
        publish(sdir, site, S, ref, cal, open_days, closed, now)
    log(f"done in {time.time() - t_start:.0f} s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data")
    ap.add_argument("--backfill", nargs=2, metavar=("START", "END"))
    ap.add_argument("--merge", help="folder of backfilled state to merge (days/*.npz)")
    ap.add_argument("--max-scans", type=int, default=120)
    ap.add_argument("--max-minutes", type=float, default=18)
    ap.add_argument("--no-publish", action="store_true")
    run(ap.parse_args())


if __name__ == "__main__":
    main()
