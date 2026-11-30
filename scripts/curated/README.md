# Curated storm list (one-off, under review)

`curate.py` picks major and notable North American storms 1940 → latest ERA5T from CNECT
ERA5 system tracks (Crawford et al. 2021; published 1940–2025 from CanWIN/NSIDC, 2026 from
`scripts/cnect` run of the authors' code). A storm is in if any of:
- matched to a NESIS storm (NCEI table + Kocin & Uccellini list in `../storms_notable.csv`)
- matched to an RSI storm in any region (NCEI), using daily heavy-snow centroids from the
  NCEI Snowstorm Database to pick the cyclone
- a hand-picked notable storm (`../storms_notable.csv`, kind=notable)
- lowest pressure ≤ 980 hPa within 300 km of the lower 48, or a bomb ≥ 1.5 Bergeron near
  the US — both tested only on points that are not tropical (IBTrACS)

Inputs (`inputs/`): NCEI NESIS table, NCEI RSI storms, Snowstorm Database compact
(station daily snowfall), IBTrACS slim (NA+EP ≥ 1940).
