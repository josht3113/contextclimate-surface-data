"""Curated storm list from CNECT ERA5 system tracks (Crawford et al. 2021).

Inputs: published CNECT compact (1940..2025 lysis months), our CNECT run CSVs (2026+),
NCEI NESIS + RSI tables, Kocin-Uccellini NESIS / hand-picked list (storms_notable.csv), IBTrACS slim.
Output: JSON list of storms with reasons and tracks."""
import sys, os, csv, json, gzip, glob, math, collections, datetime as dt
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import storms_build as sb

def IN(name): return os.path.join(os.path.dirname(os.path.abspath(__file__)), 'inputs', name)

PUB = os.environ.get('CNECT_PUB', '/home/claude/cnect/out')
RUN = sys.argv[1] if len(sys.argv) > 1 else None          # dir with out/CSVSystem
OUT = sys.argv[2] if len(sys.argv) > 2 else '/tmp/curated.json'
SPLIT = os.environ.get('CNECT_SPLIT', '202601')            # lysis month from which our run is used
SITE_OUT = os.environ.get('SITE_OUT')
P_MAX, BOMB_MIN = 980.0, 1.5
SNOW_KM, PICK_KM = 1000, 800
REG = {'northeast': (42.0, -74.5), 'ohio-valley': (38.5, -85.5), 'southeast': (34.0, -81.0), 'south': (33.0, -95.0),
       'upper-midwest': (44.5, -91.0), 'northern-rockies-and-plains': (45.0, -104.0)}
REG_NAME = {'northeast': 'Northeast', 'ohio-valley': 'Ohio Valley', 'southeast': 'Southeast', 'south': 'South',
            'upper-midwest': 'Upper Midwest', 'northern-rockies-and-plains': 'Northern Rockies & Plains'}


def hav(a, b, c, d):
    a, b, c, d = map(math.radians, (a, b, c, d))
    h = math.sin((c - a) / 2) ** 2 + math.cos(a) * math.cos(c) * math.sin((d - b) / 2) ** 2
    return 2 * 6371 * math.asin(min(1, math.sqrt(h)))


def fnum(x):
    return None if x in ('', None) else float(x)


# ---------- tracks ----------
def P(t, la, lo, p, dep, ty, cen, erg, esp, emg, rad):
    return dict(t=t, la=round(la, 2), lo=round(lo - 360 if lo > 180 else lo, 2), p=p, d=dep, ty=int(ty or 0), c=int(cen or 0),
                rg=int(erg or 0), sp=int(esp or 0), mg=int(emg or 0), r=rad)


def load_tracks():
    T = []
    for f in sorted(glob.glob(PUB + '/[12]*.json.gz')):
        for s in json.load(gzip.open(f, 'rt'))['storms']:
            if s['f'][-10:-4] >= SPLIT: continue
            pts = [P(dt.datetime(*p[:4]), p[4], p[5], p[6], p[8], p[17], p[18], p[16], p[15], p[14], p[10]) for p in s['pts']]
            T.append(dict(id=f"c{s['f'][-10:-4]}_{s['sid']}", src='pub', pts=pts))
    if RUN:
        S = collections.defaultdict(list)
        for f in sorted(glob.glob(RUN + '/out/CSVSystem/*/*.csv')):
            ym = f[-10:-4]
            if ym < SPLIT: continue
            for r in csv.DictReader(open(f)):
                S[(ym, r['sid'])].append(r)
        for (ym, sid), rs in S.items():
            pts = [P(dt.datetime(int(r['year']), int(r['month']), int(r['day']), int(r['hour'])), float(r['lat']), float(r['lon']),
                     fnum(r['p_cent']), fnum(r['depth']), fnum(r['type']), fnum(r['centers']), fnum(r['Erg']), fnum(r['Esp']),
                     fnum(r['Emg']), fnum(r['radius'])) for r in rs]
            if any(12 <= p['la'] <= 75 and -170 <= p['lo'] <= -25 for p in pts):
                T.append(dict(id=f"r{ym}_{sid}", src='run', pts=pts))
    for tr in T:
        tr['prim'] = [p for p in tr['pts'] if p['ty'] == 1 and p['p']]
    T = [tr for tr in T if len(tr['prim']) >= 2]
    # a run track that began before the split can duplicate a published one: drop it if they share the path
    edge = dt.datetime.strptime(SPLIT, '%Y%m')
    pubs = [tr for tr in T if tr['src'] == 'pub' and tr['prim'][-1]['t'] >= edge - dt.timedelta(days=20)]
    keep = []
    for tr in T:
        if tr['src'] == 'run' and tr['prim'][0]['t'] < edge:
            a = {p['t']: p for p in tr['prim'] if p['t'] < edge}
            dup = any(sum(1 for p in u['prim'] if p['t'] in a and hav(p['la'], p['lo'], a[p['t']]['la'], a[p['t']]['lo']) < 150) >= 0.5 * len(a) for u in pubs)
            if dup or not a: continue
        keep.append(tr)
    print('dropped run duplicates', len(T) - len(keep))
    return keep


# ---------- tropical points ----------
def load_tc():
    by = collections.defaultdict(list)
    for r in csv.DictReader(gzip.open(IN('ibtracs_slim.csv.gz'), 'rt')):
        t = dt.datetime.fromisoformat(r['ISO_TIME'])
        if t.hour % 3: continue
        nat = r['NATURE']
        trop = nat in ('TS', 'SS') or (nat in ('MX', 'NR') and r['USA_STATUS'] in ('HU', 'TS', 'TD', 'SS', 'SD'))
        by[t].append((float(r['LAT']), float(r['LON']), trop, r['NAME'], r['SID']))
    return by


def mark_tropical(tr, TC):
    for p in tr['prim']:
        p['tc'] = None
        for la, lo, trop, nm, sid in TC.get(p['t'], ()):
            if hav(p['la'], p['lo'], la, lo) < 300:
                p['tc'] = (trop, nm, sid)
                break


# ---------- metrics ----------
def metrics(tr):
    pr = tr['prim']
    ext = [p for p in pr if not (p['tc'] and p['tc'][0])]
    near = [p for p in ext if sb.us48(p['la'], p['lo'])]
    tr['pnear'] = min((p['p'] for p in near), default=None)
    tr['pmin'] = min(p['p'] for p in pr)
    idx = {p['t']: p for p in ext}
    bn = 0; bmax = 0
    for p in ext:
        q = idx.get(p['t'] + dt.timedelta(hours=24))
        if not q: continue
        phi = (p['la'] + q['la']) / 2
        if phi <= 5: continue
        n = (p['p'] - q['p']) * math.sin(math.radians(60)) / (24 * math.sin(math.radians(phi)))
        bmax = max(bmax, n)
        seg = [x for x in ext if p['t'] <= x['t'] <= q['t']]
        if any(sb.us48(x['la'], x['lo']) for x in seg): bn = max(bn, n)
    tr['bnear'] = round(bn, 2); tr['bmax'] = round(bmax, 2)
    tr['tc_names'] = sorted({p['tc'][1] for p in pr if p['tc'] and p['tc'][1] not in ('UNNAMED', 'NOT_NAMED')})
    tr['ever_tc'] = any(p['tc'] and p['tc'][0] for p in pr)
    tr['t0'], tr['t1'] = pr[0]['t'], pr[-1]['t']


# ---------- events ----------
def d(s): return dt.datetime.strptime(s.replace('-', ''), '%Y%m%d')


def load_events():
    rows = list(csv.DictReader(open(os.path.join(os.path.dirname(__file__), '..', 'storms_notable.csv'))))
    N = json.load(open(IN('nesis_ncei.json')))
    R = json.load(open(IN('rsi_storms.json')))
    ev = []
    for x in N:
        ev.append(dict(a=d(x['start']), b=d(x['end']), nesis=x['nesis'], nesis_src='NCEI', kind='snow', regions={}))
    for r in rows:
        if r['kind'] == 'nesis':
            v = float(r['nesis_ncei'] or r['nesis_ku'] or 0)
            ev.append(dict(a=d(r['start']), b=d(r['end']), nesis=v, nesis_src='KU' if r['nesis_ku'] else 'NCEI', kind='snow',
                           name=r['name'], regions={}))
        else:
            ev.append(dict(a=d(r['start']), b=d(r['end']), kind='pick', name=r['name'], pt=(float(r['lat']), float(r['lon'])), regions={}))
    for x in R:
        ev.append(dict(a=d(x['start']), b=d(x['end']), kind='snow', regions={k: v for k, v in x['regions'].items()}))
    near = lambda e, g: abs((e['a'] - g['a']).days) <= 1 and abs((e['b'] - g['b']).days) <= 2
    nes = []
    for e in sorted([e for e in ev if e.get('nesis') is not None], key=lambda e: e['a']):
        m = next((g for g in nes if near(e, g)), None)
        if m is None: nes.append(dict(e)); continue
        m['a'], m['b'] = min(m['a'], e['a']), max(m['b'], e['b'])
        if e['nesis_src'] == 'NCEI': m['nesis'], m['nesis_src'] = e['nesis'], 'NCEI'
        if e.get('name') and not m.get('name'): m['name'] = e['name']
    rsi = [e for e in ev if e['kind'] == 'snow' and e.get('nesis') is None]
    for n in nes:
        cand = [r for r in rsi if near(n, r)]
        cand.sort(key=lambda r: (abs((r['a'] - n['a']).days) + abs((r['b'] - n['b']).days), -('northeast' in r['regions'])))
        if cand:
            r = cand[0]; r['nesis'], r['nesis_src'] = n['nesis'], n['nesis_src']
            if n.get('name'): r['name'] = n['name']
            r['a'], r['b'] = min(r['a'], n['a']), max(r['b'], n['b'])
        else:
            rsi.append(n)
    return rsi + [e for e in ev if e['kind'] == 'pick']


def snow_days(SDB, e):
    best = None
    for x in SDB:
        a, b = d(x['a']), d(x['b'])
        if a <= e['b'] and e['a'] <= b:
            ov = (min(b, e['b']) - max(a, e['a'])).days + 1
            if best is None or ov > best[0]: best = (ov, x)
    if not best: return None
    x = best[1]; a = d(x['a']); out = []
    for k in range(10):
        w = [(st[0], st[1], st[3 + k]) for st in x['st'] if st[3 + k] >= 4]
        if len(w) < 5: continue
        W = sum(v for *_, v in w)
        out.append((a + dt.timedelta(days=k), sum(la * v for la, _, v in w) / W, sum(lo * v for _, lo, v in w) / W, len(w)))
    return out or None


def match_snow(days, T):
    a = days[0][0] - dt.timedelta(hours=12); b = days[-1][0] + dt.timedelta(hours=18)
    tot = sum(n for *_, n in days)
    cands = []
    for tr in T:
        if tr['t1'] < a or tr['t0'] > b: continue
        P = [p for p in tr['prim'] if a <= p['t'] <= b]
        if not P: continue
        acc = 0; cov = 0
        for day, la, lo, n in days:
            W = [p for p in P if day - dt.timedelta(hours=12) <= p['t'] <= day + dt.timedelta(hours=18)]
            if not W: continue
            dd = min(hav(p['la'], p['lo'], la, lo) for p in W)
            if dd > 1500: continue
            cov += n; acc += n * dd
        if cov < 0.25 * tot: continue
        md = acc / cov
        if md > (900 if cov >= 0.4 * tot else 700): continue
        pz = min(p['p'] for p in P)
        sc = md / 100 + (pz - 1000) / 10 - 4 * cov / tot
        cands.append((sc, tr, pz, md))
    return cands


def centres(e):
    if e['kind'] == 'pick': return [e['pt']]
    c = []
    if e['regions']:
        top = max(v[1] for v in e['regions'].values())
        c += [REG[k] for k, v in e['regions'].items() if v[1] >= max(1, top - 1)]
    if e.get('nesis') is not None: c.append(REG['northeast'])
    return c


def match(e, T, SDB=None):
    if e['kind'] == 'snow' and SDB is not None:
        days = snow_days(SDB, e)
        if days:
            e['_days'] = [(x[0].date().isoformat(), round(x[1], 2), round(x[2], 2), x[3]) for x in days]
            if e.get('nesis') is not None:
                ne = [x for x in days if x[2] > -82]
                if sum(x[3] for x in ne) >= 0.15 * sum(x[3] for x in days): days = ne
            elif e['regions']:
                def wt(x):
                    k = min(REG, key=lambda k: hav(x[1], x[2], *REG[k]))
                    return 1 + e['regions'].get(k, (0, 0))[1]
                days = [(x[0], x[1], x[2], x[3] * wt(x)) for x in days]
            c = match_snow(days, T)
            if not c: return None
            c.sort(key=lambda c: c[0]); best = c[0]
            e['_diag'] = dict(sc=best[0], pz=best[2], dz=best[3], margin=(c[1][0] - best[0]) if len(c) > 1 else 99,
                              alt=(c[1][1]['id'], c[1][2], c[1][3]) if len(c) > 1 else None, id=best[1]['id'], how='sdb')
            return best
    a = e['a'] - dt.timedelta(days=1); b = e['b'] + dt.timedelta(hours=36)
    C = centres(e); km = PICK_KM if e['kind'] == 'pick' else SNOW_KM
    cands = []
    for tr in T:
        if tr['t1'] < a or tr['t0'] > b: continue
        P = [p for p in tr['prim'] if a <= p['t'] <= b]
        Z = [(p, min(hav(p['la'], p['lo'], la, lo) for la, lo in C)) for p in P]
        Z = [(p, dd) for p, dd in Z if dd < km]
        if not Z: continue
        pz = min(p['p'] for p, _ in Z); dz = min(dd for _, dd in Z)
        sc = (pz - 1000) / 5 + dz / 200 - min(len(Z), 16) / 8
        cands.append((sc, tr, pz, dz))
    if not cands: return None
    cands.sort(key=lambda c: c[0])
    best = cands[0]
    e['_diag'] = dict(sc=best[0], pz=best[2], dz=best[3], margin=(cands[1][0] - best[0]) if len(cands) > 1 else 99,
                      alt=(cands[1][1]['id'], cands[1][2], cands[1][3]) if len(cands) > 1 else None, id=best[1]['id'])
    return best


def main():
    T = load_tracks(); TC = load_tc()
    for tr in T: mark_tropical(tr, TC); metrics(tr)
    print('tracks', len(T), 'run', sum(t['src'] == 'run' for t in T))
    E = load_events(); print('events', len(E), collections.Counter(e['kind'] for e in E))
    sel = {}
    miss = []
    SDB = json.load(gzip.open(IN('snowstorm_db.json.gz'), 'rt'))
    for e in E:
        m = match(e, T, SDB)
        if not m: miss.append(e); continue
        tr = m[1]; s = sel.setdefault(tr['id'], dict(tr=tr, ev=[], why=set()))
        s['ev'].append(e)
        if e.get('nesis') is not None: s['why'].add('nesis')
        if e['regions']: s['why'].add('rsi')
        if e['kind'] == 'pick': s['why'].add('pick')
    for tr in T:
        w = set()
        if tr['pnear'] is not None and tr['pnear'] <= P_MAX: w.add('p')
        if tr['bnear'] >= BOMB_MIN: w.add('bomb')
        if w: sel.setdefault(tr['id'], dict(tr=tr, ev=[], why=set()))['why'] |= w
    print('selected', len(sel), collections.Counter(frozenset(s['why']) for s in sel.values()).most_common(12))
    print('unmatched events', len(miss))
    for e in miss[:40]: print('  MISS', e['a'].date(), e['b'].date(), e.get('name', ''), e.get('nesis'), e['regions'])
    out = []
    for sid, s in sel.items():
        tr = s['tr']
        nes = max((e['nesis'] for e in s['ev'] if e.get('nesis') is not None), default=None)
        reg = {}
        for e in s['ev']:
            for k, v in e['regions'].items():
                if k not in reg or v[0] > reg[k][0]: reg[k] = v
        names = [e['name'] for e in s['ev'] if e.get('name')]
        out.append(dict(id=sid, t0=tr['t0'].isoformat(), t1=tr['t1'].isoformat(), why=sorted(s['why']), nesis=nes,
                        rsi={k: v for k, v in reg.items()}, names=names, pmin=tr['pmin'], pnear=tr['pnear'], bnear=tr['bnear'],
                        bmax=tr['bmax'], tc=tr['tc_names'], ever_tc=tr['ever_tc'],
                        ev=[(e['a'].date().isoformat(), e['b'].date().isoformat()) for e in s['ev']]))
    if SITE_OUT:
        TCN = {}
        for row in csv.DictReader(gzip.open(IN('ibtracs_slim.csv.gz'), 'rt')):
            TCN.setdefault(row['SID'], row['NAME'].title() if row['NAME'] not in ('UNNAMED', 'NOT_NAMED') else 'Unnamed')
        recs = site_records(sel, T, TCN); evs = site_events(miss)
        last = max(p['t'] for tr in T if tr['src'] == 'run' for p in tr['prim']) if any(tr['src'] == 'run' for tr in T) else None
        doc = {'v': 1, 'generated': dt.datetime.utcnow().strftime('%Y-%m-%dT%H:%MZ'), 'through': last.isoformat() if last else None,
               'split': SPLIT, 'storms': recs, 'events': evs}
        with gzip.open(SITE_OUT, 'wt', compresslevel=9) as f: json.dump(doc, f, separators=(',', ':'))
        print('site file', SITE_OUT, len(recs), 'storms', len(evs), 'events', os.path.getsize(SITE_OUT), 'bytes')
    out.sort(key=lambda o: o['t0'])
    json.dump([dict(a=e['a'].date().isoformat(), b=e['b'].date().isoformat(), name=e.get('name'), nesis=e.get('nesis'), regions=e['regions'], kind=e['kind'], **e.get('_diag', {})) for e in E], open(OUT.replace('.json', '_events.json'), 'w'))
    json.dump(out, open(OUT, 'w'))
    json.dump({k: [dict(p, t=p['t'].isoformat(), tc=None) for p in sel[k]['tr']['pts']] for k in sel}, open(OUT.replace('.json', '_pts.json'), 'w'))
    print('wrote', len(out))



# ---------- site records ----------
EPOCH = dt.datetime(1970, 1, 1)
def H(t): return int((t - EPOCH).total_seconds() // 3600)


class Track:
    """Adapter so storms_build.analyse can turn a CNECT system track into a site record."""
    def __init__(self, tr, tc_of):
        prim = tr['prim']; self.pts = []
        for i, p in enumerate(prim):
            jump = 0
            if i:
                q = prim[i - 1]; dd = hav(q['la'], q['lo'], p['la'], p['lo'])
                gap = (p['t'] - q['t']).total_seconds() / 3600
                if dd > 150 * gap: jump = 1                # faster than CNECT lets one centre move: a switch of centres
            self.pts.append([H(p['t']), p['la'], p['lo'], p['p'], jump, tc_of(p)])
        # side pieces: secondary centres (type 2), linked time to time within 300 km
        segs = []
        by_t = collections.defaultdict(list)
        for p in tr['pts']:
            if p['ty'] == 2 and p['p']: by_t[p['t']].append(p)
        for t in sorted(by_t):
            for p in by_t[t]:
                best = None
                for sg in segs:
                    a = sg[-1]
                    if 0 < H(t) - a[0] <= 6:
                        dd = hav(a[1], a[2], p['la'], p['lo'])
                        if dd < 300 and (best is None or dd < best[0]): best = (dd, sg)
                if best and best[1][-1][0] != H(t): best[1].append([H(t), p['la'], p['lo'], p['p']])
                else: segs.append([[H(t), p['la'], p['lo'], p['p']]])
        self.side = [sg for sg in segs if len(sg) >= 3]

    def points(self): return self.pts
    def side_points(self): return self.side


DOM = (15.0, 72.0, -170.0, -45.0)                   # map domain: tracks are cut to their stretch inside it


def trim(tr):
    """Copy of tr cut to the contiguous in-domain stretch of its main path that holds its lowest
    point near the lower 48 (else its lowest in-domain point)."""
    pr = tr['prim']
    ins = [DOM[0] <= p['la'] <= DOM[1] and DOM[2] <= p['lo'] <= DOM[3] for p in pr]
    near = [i for i, p in enumerate(pr) if ins[i] and sb.us48(p['la'], p['lo'])]
    cand = near or [i for i in range(len(pr)) if ins[i]]
    if not cand: return None
    k = min(cand, key=lambda i: pr[i]['p'])
    a = k; b = k
    while a > 0 and ins[a - 1]: a -= 1
    while b + 1 < len(pr) and ins[b + 1]: b += 1
    t0, t1 = pr[a]['t'], pr[b]['t']
    return dict(tr, prim=pr[a:b + 1], pts=[p for p in tr['pts'] if t0 <= p['t'] <= t1])


def site_records(sel, T, TCN):
    sb.trk.MIN_LIFE_H = 12                      # CNECT already requires 24 h for the system; its main centre can be shorter
    out = []
    for sid, s in sel.items():
        tr = trim(s['tr'])
        if tr is None or len(tr['prim']) < 2: continue
        def tc_of(p): return p['tc'][2] if p.get('tc') else None
        recs = sb.analyse([Track(tr, tc_of)], 10 ** 9, TCN)
        if not recs: continue
        r = recs[0]; r.pop('d', None); r.pop('dm', None)
        r['id'] = 'c' + r['id']; r['src'] = 'c'
        nes = max((e['nesis'] for e in s['ev'] if e.get('nesis') is not None), default=None)
        if nes is not None: r['ne'] = [round(nes, 2), next((c for lim, c in sb.NESIS_CATS if nes >= lim), 1)]
        reg = {}
        for e in s['ev']:
            for k, v in e['regions'].items():
                if k not in reg or v[0] > reg[k][0]: reg[k] = v
        if reg: r['rsi'] = {k: [round(v[0], 2), v[1]] for k, v in sorted(reg.items(), key=lambda kv: -kv[1][0])}
        names = [e['name'] for e in s['ev'] if e.get('name')]
        if names: r['nm'] = names[0]
        elif reg: r['nm'] = f"{REG_NAME[max(reg, key=lambda k: reg[k][0])]} snowstorm"
        r['w'] = ''.join(c for c, k in (('n', 'nesis'), ('r', 'rsi'), ('h', 'pick'), ('p', 'p'), ('b', 'bomb')) if k in s['why'])
        if tr['ever_tc']: r['pt'] = 1
        if tr['pnear'] is not None: r['pu'] = int(round(tr['pnear']))
        out.append(r)
    out.sort(key=lambda r: r['t'])
    return out


def site_events(miss):
    ev = []
    for e in miss:
        if e['kind'] != 'snow': continue
        r = dict(a=e['a'].date().isoformat(), b=e['b'].date().isoformat())
        if e.get('name'): r['nm'] = e['name']
        if e.get('nesis') is not None: r['ne'] = [round(e['nesis'], 2), next((c for lim, c in sb.NESIS_CATS if e['nesis'] >= lim), 1)]
        if e['regions']:
            r['rsi'] = {k: [round(v[0], 2), v[1]] for k, v in sorted(e['regions'].items(), key=lambda kv: -kv[1][0])}
            if 'nm' not in r: r['nm'] = f"{REG_NAME[next(iter(r['rsi']))]} snowstorm"
        if e.get('_days'): r['sn'] = [[x[0], x[1], x[2]] for x in e['_days']]
        ev.append(r)
    return ev


if __name__ == '__main__':
    main()
