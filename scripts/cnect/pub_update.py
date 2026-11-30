"""Keep the published CNECT ERA5 tracks (CanWIN/NSIDC, Crawford et al. 2021) as compact per-genesis-year
files in DIR/out/YYYY.json.gz (tracks touching 12–75°N 170–25°W), adding any newly posted year.

python pub_update.py DIR        → prints the last published lysis year; DIR/out/meta.json {years: [...]}"""
import collections, csv, gzip, io, json, os, re, sys, urllib.request, zipfile

CKAN = 'https://canwin-datahub.ad.umanitoba.ca/data/api/3/action/package_show?id=nsidc-extratropical-cyclone-tracking-cnect'
KEEP = ['year', 'month', 'day', 'hour', 'lat', 'lon', 'p_cent', 'p_edge', 'depth', 'DsqP', 'radius', 'uv', 'Ege', 'Ely', 'Emg', 'Esp', 'Erg', 'type', 'centers']


def get(url, timeout=600):
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'contextclimate.io'}), timeout=timeout) as r:
        return r.read()


def years_of(name):
    m = re.search(r'cnect-nh-era5-(\d{4})(?:-(\d{4}))?\.zip$', name)
    if not m: return []
    a = int(m.group(1)); b = int(m.group(2) or a)
    return list(range(a, b + 1))


def main(d):
    out = os.path.join(d, 'out'); os.makedirs(out, exist_ok=True)
    mp = os.path.join(out, 'meta.json')
    meta = json.load(open(mp)) if os.path.exists(mp) else {'years': []}
    have = set(meta['years'])
    res = json.loads(get(CKAN, 120))['result']['resources']
    urls = sorted({r['url'] for r in res if r['url'].endswith('.zip') and years_of(r['url'])})
    new = [u for u in urls if not set(years_of(u)) <= have]
    by_year = collections.defaultdict(list)
    for u in new:
        z = zipfile.ZipFile(io.BytesIO(get(u)))
        for name in sorted(z.namelist()):
            if not name.endswith('.csv'): continue
            m = re.search(r'(\d{6})\.csv$', name)
            if not m or int(m.group(1)[:4]) in have: continue
            rows = collections.defaultdict(list)
            for r in csv.DictReader(io.TextIOWrapper(z.open(name))):
                rows[r['sid']].append(r)
            for sid, rs in rows.items():
                pts = []
                for r in rs:
                    la = float(r['lat']); lo = float(r['lon']); lo = lo - 360 if lo > 180 else lo
                    pts.append([int(r['year']), int(r['month']), int(r['day']), int(r['hour']), round(la, 2), round(lo, 2)] +
                               [(None if r[k] == '' else round(float(r[k]), 2)) for k in KEEP[6:]])
                if any(12 <= p[4] <= 75 and -170 <= p[5] <= -25 for p in pts):
                    by_year[pts[0][0]].append({'f': name.split('/')[-1], 'sid': sid, 'pts': pts})
        have |= set(years_of(u))
        print('added', u.split('/')[-1], flush=True)
    for y, L in by_year.items():                      # genesis-year files; a new lysis year can add to the year before
        f = os.path.join(out, f'{y}.json.gz')
        doc = json.load(gzip.open(f, 'rt')) if os.path.exists(f) else {'cols': KEEP, 'storms': []}
        seen = {(s['f'], s['sid']) for s in doc['storms']}
        doc['storms'] += [s for s in L if (s['f'], s['sid']) not in seen]
        with gzip.open(f, 'wt') as g: json.dump(doc, g, separators=(',', ':'))
    meta['years'] = sorted(have)
    json.dump(meta, open(mp, 'w'))
    print('LAST', max(have))


if __name__ == '__main__':
    main(sys.argv[1])
