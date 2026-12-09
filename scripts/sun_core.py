"""Geometry, clear sky and regridding for the US Sunshine Map (no I/O).

Grid: 0.05° cells over the lower 48, lon −125…−66.5, lat 24…49.6 (1170 × 512,
rows south → north, columns west → east), the same box as the site's
terrain-conus.json at twice its resolution.
"""
import math
from datetime import datetime, timezone

import numpy as np

LON0, LAT0, RES, NX, NY = -125.0, 24.0, 0.05, 1170, 512
N = NX * NY
LONS = LON0 + (np.arange(NX) + 0.5) * RES
LATS = LAT0 + (np.arange(NY) + 0.5) * RES
GLON, GLAT = np.meshgrid(LONS, LATS)          # (NY, NX)

DAY_UTC_H = 7          # a "day" runs 07:00 UTC → 07:00 UTC next day (no US daylight crosses it)
ZMAX = 85.0            # daylight for clear time: solar zenith < 85° (same as the NSRDB normal)
CZ_MIN = 0.05          # sun higher than ~2.9° before a DSR value counts toward % of clear sky


# ── fixed-grid projection (GOES-R PUG vol. 4, sec. 4.2.8) ─────────────────────────
class Geos:
    def __init__(self, req, rpol, h, lon0_deg):
        self.req, self.rpol = req, rpol
        self.H = h + req
        self.l0 = math.radians(lon0_deg)

    @classmethod
    def from_attrs(cls, a):
        return cls(a["semi_major_axis"], a["semi_minor_axis"], a["perspective_point_height"], a["longitude_of_projection_origin"])

    def to_xy(self, lat, lon):
        """lat/lon (deg, arrays) → scan angles x, y (rad); NaN where not visible."""
        la, lo = np.radians(lat), np.radians(lon)
        e2 = (self.req ** 2 - self.rpol ** 2) / self.req ** 2
        pc = np.arctan(self.rpol ** 2 / self.req ** 2 * np.tan(la))
        rc = self.rpol / np.sqrt(1 - e2 * np.cos(pc) ** 2)
        sx = self.H - rc * np.cos(pc) * np.cos(lo - self.l0)
        sy = -rc * np.cos(pc) * np.sin(lo - self.l0)
        sz = rc * np.sin(pc)
        vis = self.H * (self.H - sx) >= sy ** 2 + (self.req / self.rpol) ** 2 * sz ** 2
        y = np.arctan(sz / sx)
        x = np.arcsin(-sy / np.sqrt(sx * sx + sy * sy + sz * sz))
        return np.where(vis, x, np.nan), np.where(vis, y, np.nan)

    def to_latlon(self, x, y):
        """scan angles (rad) → lat/lon (deg); NaN off the disk."""
        req, rpol, H = self.req, self.rpol, self.H
        a = np.sin(x) ** 2 + np.cos(x) ** 2 * (np.cos(y) ** 2 + (req / rpol) ** 2 * np.sin(y) ** 2)
        b = -2 * H * np.cos(x) * np.cos(y)
        c = H * H - req * req
        disc = b * b - 4 * a * c
        with np.errstate(invalid="ignore"):
            rs = (-b - np.sqrt(disc)) / (2 * a)
        sx = rs * np.cos(x) * np.cos(y)
        sy = -rs * np.sin(x)
        sz = rs * np.cos(x) * np.sin(y)
        lat = np.degrees(np.arctan((req / rpol) ** 2 * sz / np.sqrt((H - sx) ** 2 + sy ** 2)))
        lon = np.degrees(self.l0 - np.arctan(sy / (H - sx)))
        bad = disc < 0
        return np.where(bad, np.nan, lat), np.where(bad, np.nan, lon)


class Mapping:
    """Satellite pixels (a row/col window of a fixed-grid image) → 0.05° cells.

    Cell value = mean of the good pixels whose centres fall in the cell; a cell
    with no pixel centre takes its nearest pixel.  `frac_row` is each cell's
    position down the image (0 = top row), for the per-pixel scan time."""

    def __init__(self, geos, xs, ys, r0, r1, c0, c1, nrows_full):
        self.r0, self.r1, self.c0, self.c1 = r0, r1, c0, c1
        X, Y = np.meshgrid(xs[c0:c1], ys[r0:r1])
        lat, lon = geos.to_latlon(X, Y)
        ix = np.floor((lon - LON0) / RES)
        iy = np.floor((lat - LAT0) / RES)
        ok = np.isfinite(ix) & np.isfinite(iy) & (ix >= 0) & (ix < NX) & (iy >= 0) & (iy < NY)
        cell = np.full(lat.shape, -1, np.int64)
        cell[ok] = (iy[ok] * NX + ix[ok]).astype(np.int64)
        self.cell = cell.ravel()
        self.sel = np.nonzero(self.cell >= 0)[0]
        self.selcell = self.cell[self.sel]
        self.npix = np.bincount(self.selcell, minlength=N)
        # nearest pixel for every cell centre (used where npix == 0, and for stations)
        cx, cy = geos.to_xy(GLAT.ravel(), GLON.ravel())
        self.near = self._nearest(xs, ys, cx, cy)
        rows = self.near // (c1 - c0) + r0
        self.frac_row = np.where(self.near >= 0, rows / nrows_full, 0.5)
        self.xs, self.ys, self.nrows_full = xs, ys, nrows_full

    def _nearest(self, xs, ys, cx, cy):
        dx, dy = xs[1] - xs[0], ys[1] - ys[0]
        c = np.rint((cx - xs[0]) / dx).astype(np.float64)
        r = np.rint((cy - ys[0]) / dy).astype(np.float64)
        good = np.isfinite(c) & np.isfinite(r)
        c = np.where(good, c, -1).astype(np.int64) - self.c0
        r = np.where(good, r, -1).astype(np.int64) - self.r0
        inside = good & (c >= 0) & (c < self.c1 - self.c0) & (r >= 0) & (r < self.r1 - self.r0)
        return np.where(inside, r * (self.c1 - self.c0) + c, -1)

    def pixel_of(self, geos, lat, lon):
        """Window index of the nearest pixel to each point (−1 outside)."""
        cx, cy = geos.to_xy(np.asarray(lat, float), np.asarray(lon, float))
        return self._nearest(self.xs, self.ys, cx, cy)

    def mean(self, vals, good, need=0.5):
        """vals, good: window arrays (2-D) → (cell means (N,), valid mask (N,))."""
        v = vals.ravel(); g = good.ravel()
        s = self.sel[g[self.sel]]
        sc = self.cell[s]
        tot = np.bincount(sc, weights=v[s], minlength=N)
        cnt = np.bincount(sc, minlength=N)
        out = np.divide(tot, cnt, out=np.full(N, np.nan), where=cnt > 0)
        valid = (self.npix > 0) & (cnt >= need * self.npix) & (cnt > 0)
        # cells without a pixel centre: nearest pixel
        z = (self.npix == 0) & (self.near >= 0)
        zi = self.near[z]
        zg = g[zi]
        out[np.nonzero(z)[0][zg]] = v[zi[zg]]
        valid[np.nonzero(z)[0][zg]] = True
        out[~valid] = np.nan
        return out, valid


# ── sun position (NOAA / Meeus) and clear sky (Ineichen–Perez) ───────────────────
def sun(t, lat, lon):
    """t: UTC epoch seconds (scalar or array) → (cos zenith, Earth–Sun distance AU)."""
    t = np.asarray(t, float)
    jd = t / 86400.0 + 2440587.5
    jc = (jd - 2451545.0) / 36525.0
    gml = np.mod(280.46646 + jc * (36000.76983 + jc * 0.0003032), 360.0)
    gma = 357.52911 + jc * (35999.05029 - 0.0001537 * jc)
    ecc = 0.016708634 - jc * (0.000042037 + 0.0000001267 * jc)
    g = np.radians(gma)
    ctr = np.sin(g) * (1.914602 - jc * (0.004817 + 0.000014 * jc)) + np.sin(2 * g) * (0.019993 - 0.000101 * jc) + np.sin(3 * g) * 0.000289
    tlon = gml + ctr
    om = np.radians(125.04 - 1934.136 * jc)
    alon = np.radians(tlon - 0.00569 - 0.00478 * np.sin(om))
    mob = 23 + (26 + (21.448 - jc * (46.815 + jc * (0.00059 - jc * 0.001813))) / 60) / 60
    oc = np.radians(mob + 0.00256 * np.cos(om))
    decl = np.arcsin(np.sin(oc) * np.sin(alon))
    y = np.tan(oc / 2) ** 2
    L = np.radians(gml)
    eot = 4 * np.degrees(y * np.sin(2 * L) - 2 * ecc * np.sin(g) + 4 * ecc * y * np.sin(g) * np.cos(2 * L)
                         - 0.5 * y * y * np.sin(4 * L) - 1.25 * ecc * ecc * np.sin(2 * g))
    utc_min = np.mod(t, 86400.0) / 60.0
    ha = np.radians((utc_min + eot + 4 * np.asarray(lon, float)) / 4.0 - 180.0)
    la = np.radians(lat)
    cz = np.sin(la) * np.sin(decl) + np.cos(la) * np.cos(decl) * np.cos(ha)
    ta = g + np.radians(ctr)
    r = 1.000001018 * (1 - ecc * ecc) / (1 + ecc * np.cos(ta))
    return np.clip(cz, -1, 1), r


def ineichen(cz, r, alt, tl):
    """Clear-sky GHI (W/m²), Ineichen & Perez 2002 as in pvlib (no Perez enhancement)."""
    cz = np.asarray(cz, float)
    zd = np.degrees(np.arccos(np.clip(cz, -1, 1)))
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        am = 1.0 / (cz + 0.50572 * (6.07995 + (90 - zd)) ** -1.6364)        # Kasten & Young 1989
        am = np.where(zd < 90, am, np.nan)
        pres = (1 - 2.25577e-5 * alt) ** 5.25588
        ama = am * pres
        fh1, fh2 = np.exp(-alt / 8000.0), np.exp(-alt / 1250.0)
        cg1, cg2 = 5.09e-5 * alt + 0.868, 3.92e-5 * alt + 0.0387
        e = np.exp(-cg2 * ama * (fh1 + fh2 * (tl - 1)))
        ghi = cg1 * (1366.1 / r ** 2) * cz * np.fmax(e, 0)
    return np.where(cz > 0, np.nan_to_num(ghi), 0.0)


_LINKE = None


def linke_grid(path, lat, lon, month_frac):
    """Linke turbidity (Remund et al. monthly climatology, as shipped with pvlib; US slice in
    static/sun/linke-us.npz) at points, linear between mid-month values; month_frac 0.5 = mid-Jan."""
    global _LINKE
    if _LINKE is None or _LINKE[0] != path:
        z = np.load(path)
        _LINKE = (path, z["tl20"].astype(np.float32) / 20.0, int(z["r0"]), int(z["c0"]))
    _, blk, r0, c0 = _LINKE
    ri = np.clip(np.rint((90 - np.asarray(lat, float)) / 180 * 2160).astype(int) - r0, 0, blk.shape[0] - 1)
    ci = np.clip(np.rint((np.asarray(lon, float) + 180) / 360 * 4320).astype(int) - c0, 0, blk.shape[1] - 1)
    m = month_frac - 0.5
    i0 = int(np.floor(m)) % 12
    w = m - np.floor(m)
    i1 = (i0 + 1) % 12
    v = blk[ri, ci]
    return v[..., i0] * (1 - w) + v[..., i1] * w


def month_frac(day):
    """date → fractional month index for linke_grid (0.5 = middle of January)."""
    import calendar
    nd = calendar.monthrange(day.year, day.month)[1]
    return day.month - 1 + (day.day - 0.5) / nd


def day_window(day):
    t0 = datetime(day.year, day.month, day.day, DAY_UTC_H, tzinfo=timezone.utc).timestamp()
    return t0, t0 + 86400


def _sun_scalar(t):
    """Declination, (equation of time + UTC) hour-angle offset and Earth–Sun distance at one time."""
    jd = t / 86400.0 + 2440587.5
    jc = (jd - 2451545.0) / 36525.0
    gml = (280.46646 + jc * (36000.76983 + jc * 0.0003032)) % 360.0
    gma = 357.52911 + jc * (35999.05029 - 0.0001537 * jc)
    ecc = 0.016708634 - jc * (0.000042037 + 0.0000001267 * jc)
    g = math.radians(gma)
    ctr = math.sin(g) * (1.914602 - jc * (0.004817 + 0.000014 * jc)) + math.sin(2 * g) * (0.019993 - 0.000101 * jc) + math.sin(3 * g) * 0.000289
    om = math.radians(125.04 - 1934.136 * jc)
    alon = math.radians(gml + ctr - 0.00569 - 0.00478 * math.sin(om))
    mob = 23 + (26 + (21.448 - jc * (46.815 + jc * (0.00059 - jc * 0.001813))) / 60) / 60
    oc = math.radians(mob + 0.00256 * math.cos(om))
    decl = math.asin(math.sin(oc) * math.sin(alon))
    y = math.tan(oc / 2) ** 2
    L = math.radians(gml)
    eot = 4 * math.degrees(y * math.sin(2 * L) - 2 * ecc * math.sin(g) + 4 * ecc * y * math.sin(g) * math.cos(2 * L)
                           - 0.5 * y * y * math.sin(4 * L) - 1.25 * ecc * ecc * math.sin(2 * g))
    h0 = math.radians(((t % 86400.0) / 60.0 + eot) / 4.0 - 180.0)
    r = 1.000001018 * (1 - ecc * ecc) / (1 + ecc * math.cos(g + math.radians(ctr)))
    return decl, h0, r


class SunPoints:
    """Fast cos(zenith) for fixed points at scalar times (same formulas as sun())."""

    def __init__(self, lat, lon):
        la, lo = np.radians(np.asarray(lat, float)), np.radians(np.asarray(lon, float))
        self.sl, self.cl, self.so, self.co = np.sin(la), np.cos(la), np.sin(lo), np.cos(lo)

    def cz(self, t):
        decl, h0, r = _sun_scalar(float(t))
        cha = self.co * math.cos(h0) - self.so * math.sin(h0)
        return np.clip(self.sl * math.sin(decl) + self.cl * math.cos(decl) * cha, -1, 1), r


def daily_clear(day, lat, lon, alt, tl, step_min=10):
    """Analytic daily integrals over the day window:
    (mean clear-sky GHI over 24 h at `step_min` steps, W/m²; number of daylight 5-min slots, zenith < ZMAX)."""
    t0, _ = day_window(day)
    P = SunPoints(lat, lon)
    alt = np.broadcast_to(np.asarray(alt, float), P.sl.shape)
    tl = np.broadcast_to(np.asarray(tl, float), P.sl.shape)
    acc = np.zeros(P.sl.shape)
    for k in range(int(1440 / step_min)):
        cz, r = P.cz(t0 + (k + 0.5) * step_min * 60)
        m = cz > 0
        if m.any():
            acc[m] += ineichen(cz[m], r, alt[m], tl[m])
    nday = np.zeros(P.sl.shape)
    czmin = math.cos(math.radians(ZMAX))
    for k in range(288):
        cz, _ = P.cz(t0 + (k + 0.5) * 300)
        nday += cz > czmin
    return acc / (1440 / step_min), nday


def gauss_field(slat, slon, sval, lat, lon, sigma_km=200.0, reach_km=450.0, default=1.0):
    """Smooth field from station values: Gaussian-weighted mean, blended to `default`
    by distance from the nearest station (full weight within sigma, default beyond reach)."""
    lat = np.asarray(lat, float); lon = np.asarray(lon, float)
    out = np.full(lat.shape, default, float)
    if not len(sval):
        return out
    num = np.zeros(lat.shape); den = np.zeros(lat.shape); dmin = np.full(lat.shape, 1e9)
    cl = np.cos(np.radians(lat))
    for la, lo, v in zip(slat, slon, sval):
        dx = (lon - lo) * 111.32 * cl
        dy = (lat - la) * 110.57
        d2 = dx * dx + dy * dy
        w = np.exp(-d2 / (2 * sigma_km ** 2))
        num += w * v; den += w
        dmin = np.minimum(dmin, np.sqrt(d2))
    f = np.divide(num, den, out=np.full(lat.shape, default), where=den > 1e-12)
    blend = np.clip((reach_km - dmin) / (reach_km - sigma_km), 0, 1)
    return default + (f - default) * blend
