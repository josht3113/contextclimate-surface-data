"""Refresh the curated-list inputs in scripts/curated/inputs/ (run monthly by storms-curated.yml).
Each source is optional: if a fetch fails, the existing file is kept.
  nesis_ncei.json       NCEI NESIS table            ncei.noaa.gov/access/monitoring/rsi/section/nesis
  rsi_storms.json       NCEI RSI, storms ≥ 1940 with category ≥ 1 in a region (…/section/societal-impacts)
  snowstorm_db.json.gz  NCEI Snowstorm Database: per storm, stations with total and daily snowfall (in)
  ibtracs_slim.csv.gz   IBTrACS v04r01 NA + EP, 1940 on
"""
import csv, gzip, io, json, os, re, sys, tarfile, urllib.request, concurrent.futures as cf

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'inputs')
UA = {'User-Agent': 'contextclimate.io storm list (github.com/josht3113/contextclimate-surface-data)'}


def get(url, timeout=120):
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
                return r.read()
        except Exception as e:                                  # noqa: BLE001
            err = e
    raise err


def save(name, write):
    tmp = os.path.join(D, name + '.tmp')
    write(tmp); os.replace(tmp, os.path.join(D, name))


def js_object(html, var):
    i = html.index(var); j = html.index('{', i); d = 0
    for k in range(j, len(html)):
        if html[k] == '{': d += 1
        elif html[k] == '}':
            d -= 1
            if d == 0: return json.loads(html[j:k + 1])


def rsi():
    R = js_object(get('https://www.ncei.noaa.gov/access/monitoring/rsi/section/societal-impacts').decode(), 'var rsiStorms')
    U = {}
    for reg, v in R.items():
        if reg == 'national': continue
        for x in v:
            if x['begDate'] >= 19400101 and x['category'] >= 1:
                U.setdefault((x['begDate'], x['endDate']), {})[reg] = [x['rsi'], x['category']]
    out = [dict(start=str(a), end=str(b), regions=r) for (a, b), r in sorted(U.items())]
    assert len(out) > 400, len(out)
    save('rsi_storms.json', lambda p: json.dump(out, open(p, 'w')))
    return len(out)


def nesis():
    t = re.sub(r'<[^>]+>', '|', get('https://www.ncei.noaa.gov/access/monitoring/rsi/section/nesis').decode())
    t = re.sub(r'(\s*\|\s*)+', '|', re.sub(r'\s+', ' ', t))
    out = [dict(rank=int(a), start=b, end=c, nesis=float(d), cat=int(e))
           for a, b, c, d, e in re.findall(r'\|(\d+)&nbsp;\|(\d{4}-\d\d-\d\d)\|(\d{4}-\d\d-\d\d)\|([\d.]+)\|(\d)\|', t)]
    assert len(out) > 90, len(out)
    save('nesis_ncei.json', lambda p: json.dump(out, open(p, 'w')))
    return len(out)


def snowstorm_db():
    import shapefile
    B = 'https://www.ncei.noaa.gov/data/snowstorm-database/archive/'
    names = sorted(set(re.findall(r'snowstorm-db_storm[^"<]*?tar\.gz', get(B).decode())))
    def one(f):
        n, a, b = re.search(r'storm-(\d+)_s(\d{8})_e(\d{8})', f).groups()
        t = tarfile.open(fileobj=io.BytesIO(get(B + f)))
        dbf = [x for x in t.getmembers() if x.name.lower().endswith('.dbf')][0]
        r = shapefile.Reader(dbf=io.BytesIO(t.extractfile(dbf).read()), encoding='latin-1')
        U = {x[0].upper(): i for i, x in enumerate(r.fields[1:])}
        st = []
        for rec in r.iterRecords():
            try: la = float(rec[U['LAT']]); lo = float(rec[U['LON']])
            except Exception: continue                          # noqa: BLE001
            days = [float(rec[U[f'D{k}']] or 0) if f'D{k}' in U else 0 for k in range(1, 11)]
            tot = float(rec[U['SNOWFALL']] or 0) if 'SNOWFALL' in U else sum(days)
            if tot > 0: st.append([round(la, 3), round(lo, 3), round(tot, 1)] + [round(x, 1) for x in days])
        return dict(n=int(n), a=a, b=b, st=st)
    out = []; bad = 0
    with cf.ThreadPoolExecutor(12) as ex:
        for fut in [ex.submit(one, f) for f in names]:
            try: out.append(fut.result())
            except Exception: bad += 1                          # noqa: BLE001
    out.sort(key=lambda x: (x['a'], x['n']))
    assert len(out) > 600, len(out)
    save('snowstorm_db.json.gz', lambda p: json.dump(out, gzip.open(p, 'wt')))
    return f'{len(out)} ({bad} unreadable)'


def ibtracs():
    B = 'https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/'
    keep = ['SID', 'SEASON', 'BASIN', 'NAME', 'ISO_TIME', 'NATURE', 'LAT', 'LON', 'USA_STATUS', 'USA_PRES', 'WMO_PRES']
    seen = set(); rows = []
    for f in ['ibtracs.NA.list.v04r01.csv', 'ibtracs.EP.list.v04r01.csv', 'ibtracs.last3years.list.v04r01.csv']:
        r = csv.reader(io.TextIOWrapper(io.BytesIO(get(B + f, 600)), encoding='utf-8', errors='replace'))
        h = next(r); next(r); ix = [h.index(k) for k in keep]
        for row in r:
            v = [row[i] for i in ix]
            if v[1].isdigit() and int(v[1]) >= 1940 and v[2] in ('NA', 'EP') and (v[0], v[4]) not in seen:
                seen.add((v[0], v[4])); rows.append(v)
    assert len(rows) > 50000, len(rows)
    def w(p):
        with gzip.open(p, 'wt') as f:
            c = csv.writer(f); c.writerow(keep); c.writerows(rows)
    save('ibtracs_slim.csv.gz', w)
    return len(rows)


if __name__ == '__main__':
    for fn in (nesis, rsi, snowstorm_db, ibtracs):
        try: print(fn.__name__, fn(), flush=True)
        except Exception as e: print(fn.__name__, 'KEPT OLD:', repr(e)[:200], file=sys.stderr, flush=True)   # noqa: BLE001
