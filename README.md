# contextclimate-surface-data

Hourly surface weather grids and NWS frontal analyses for the ContextClimate
Surface Analysis Builder, published to GitHub Pages.

## What's published

- `manifest.json` — grid, variables, the analysis hours available, the forecast run, a check against METARs.
- `a/YYYYMMDDHH.bin.gz` — HRRR analysis (forecast hour 0) for each of the past 24 hours (UTC).
- `f/YYYYMMDDHH/FF.bin.gz` — the newest complete HRRR run, forecast hours 1–18.
- `fronts.json` — NWS Weather Prediction Center coded surface bulletins (fronts, highs, lows) in the same window.
- `terrain.bin.gz` — HRRR model surface height (m), one int16 plane, written once.

Frame files: int16 little-endian planes `t, td, u, v, p, refc` on a 0.125° grid
(126°W–65°W, 22°N–51°N; rows south→north, columns west→east). Bytes shuffled
(all low bytes, then all high bytes), then gzip. value = stored × scale + offset
(see `manifest.json`); −32768 = outside the HRRR domain.

- `t`, `td`: 2 m temperature and dewpoint, °F
- `u`, `v`: 10 m wind, m/s, earth-relative (rotated from the Lambert grid)
- `p`: MAPS mean sea-level pressure (MSLMA), mb
- `refc`: composite reflectivity, dBZ

Regridding: mean of the 3 km HRRR points within ~0.09° of each grid point.

## Storm tracks (`storms/`)

Low-pressure tracks for the ContextClimate Storm Tracks map, rebuilt from every WPC
coded surface bulletin since 2003 whenever a new analysis is in.

- `storms/index.json` — years and storm counts, the latest analysis, CPC ONI / NAO / PNA.
- `storms/tracks/YYYY.json.gz` — storms that formed in that year (record format in `scripts/storms_build.py`).
- `storms/notable.json.gz` — notable storms since 1940: every storm on the NESIS list plus others in
  `scripts/storms_notable.csv`. Before 2003 they are tracked from ERA5; after, they are the WPC storms (which also
  carry the name in the year files).

Positions are smoothed (`scripts/storms_smooth.py`: a Gaussian-weighted local linear fit over
about ±12 h, wider for the whole-degree positions before 2011); pressures are WPC's.

Depth (`scripts/storms_depth.py`): mean sea-level pressure on a 750 km ring around each low minus
its central pressure — NCEP/NCAR Reanalysis 1 (6-hourly, 2.5°) through 17 Mar 2026, when it stopped
(precomputed: `static/storm-depth-r1.csv.gz`), GFS 1° analyses from the NOAA archive on AWS after
that (cached; 0.6 mb bias to R1 removed). A storm is *significant* when it is the deepest low within
800 km and at least 8 mb deep for 24 h in all (flag `k`), or a bomb or tropical cyclone; flag `u`
marks storms that passed within 300 km of the lower 48 (`scripts/us48_mask.json`).

Method: each analysis's lows are matched to the next analysis by minimum-cost assignment
(`scripts/storms_track.py`: distance from the predicted position plus pressure change, gated at
100 km/h); a low may miss one analysis. Lows are then grouped into systems (`scripts/storms_system.py`):
every low within 450 km of a deeper centre, or a secondary at least 4 mb shallower within 800 km,
belongs to that centre's system. A storm follows its system's main low, which changes only when
another centre is 2 mb deeper after counting distance (150 km = 1 mb), or the main low is gone; the
other centres are kept as side pieces. Storms last at least 24 h. A secondary that forms
200–900 km downstream of a dying primary east of the Rockies and deepens at least 4 mb in 24 h
takes over the storm (drawn as a jump). Tropical cyclones are not in WPC's list of lows, so IBTrACS
positions are added where WPC has none within 300 km.

Notable storms before 2003 (`scripts/storms_era5.py`, run once): low centres every 3 h from ERA5
mean sea-level pressure (minima after light smoothing, at least 1.5 mb below a 300 km ring, below
1016 mb, not over ground higher than 1500 m), from three days before to two days after each storm,
tracked with the same code; the storm meant is the one whose low passed closest to the listed point
and deepest. The output is `static/storm-historic.json.gz`.

Bulletin months are kept in the Actions cache and fetched again from the IEM archive when missing.

## Sources

- NOAA High-Resolution Rapid Refresh (HRRR), NOAA Open Data Dissemination program (AWS); only the needed GRIB2 messages are downloaded (byte ranges from the `.idx` files).
- NWS Weather Prediction Center coded surface bulletins (AWIPS `CODSUS`), via the Iowa Environmental Mesonet text archive.
- IBTrACS v04r01 (NOAA NCEI), North Atlantic and eastern North Pacific — tropical cyclone positions for the storm tracks.
- NOAA CPC Oceanic Niño Index and monthly NAO / PNA indices.
- NCEP/NCAR Reanalysis 1 sea-level pressure (NOAA PSL) and GFS analyses (NOAA Open Data on AWS) — storm depth.
- ERA5 (Hersbach et al. 2020, Copernicus Climate Change Service), from the public analysis-ready copy on Google Cloud — notable storms before 2003.
- NESIS values: Kocin and Uccellini (2004) and NOAA NCEI.

## Workflow

**Update surface data** runs hourly (and on demand): restores the window from the Actions cache, downloads only new hours, deploys Pages.

## One-time setup

Settings → Pages → Build and deployment → Source: **GitHub Actions**.

## US Sunshine Map (`sun/`)

GOES-19 % of clear sky and clear time for the lower 48 and 360 roster stations, rebuilt every hour
by `scripts/sunshine.py` (step "Sunshine" in `update.yml`) from NOAA's full-disk surface shortwave
radiation (`ABI-L2-DSRF`) and clear sky mask (`ABI-L2-ACMF`), 2 km, every 10 minutes, on AWS.

- `sun/index.json` — latest day, open days, last scan, grid layout, frame times, stations.
- `sun/d/YYYY-MM-DD.bin.gz` — 0.05° grid (1170 × 512, rows south→north from 24°N, columns from 125°W):
  uint8 planes % of clear sky × 2, clear time × 250, coverage × 250 (both fields); 255 = none. Last 100 days.
- `sun/td/YYYY-MM-DD.bin.gz` — 0.1° month and season to date (same scaling).
- `sun/frames/YYYY-MM-DD.bin.gz` — 0.1° instantaneous % of clear sky every 20 min, last 3 days.
- `sun/intraday/YYYY-MM-DD.json` — per-station 10-minute sunlight and clear sky, last 3 days.
- `sun/stations.json`, `sun/normals.json` — station values (last 120 days) and NSRDB 1998–2024 normals.

Clear sky: Ineichen–Perez with the Linke turbidity climatology (`static/sun/linke-us.npz`, the US
slice of pvlib's file), scaled per station to the NSRDB clear sky of the ContextClimate Solar Output
baselines. Past days: workflow **Sunshine backfill** (parallel chunks → Actions cache `sun-bf-<run>`,
merged by the next hourly run).
