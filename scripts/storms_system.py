"""Storm systems: lows that share a circulation, followed as one storm.

WPC often analyses two or more centres inside one storm: a primary inland and a
secondary on the coast, or several centres in a broad low. Followed one centre at
a time, the path can switch to the wrong centre, and the main low can end up as a
separate storm. So each analysis groups lows around the deepest one: every low
within SYS_KM of a deeper centre joins its system, and so does a clear secondary
(FAR_MB shallower) up to FAR_KM away. Systems are followed from one
analysis to the next through the centre tracklets they share.

A system's path follows its main low. The main low changes when another member is
deeper by more than HYST_MB once distance is counted (KM_PER_MB of distance costs
1 mb), or when the main low is gone. Other members are kept as side tracks.

Each system's path then goes through the same joining as single centres
(storms_track.build_storms): continuations, and hand-overs to a secondary that
forms farther away (a Miller B transfer) — so a storm is one or more systems.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import linear_sum_assignment

import storms_track as trk

SYS_KM = 450.0          # a low this close to a deeper centre is part of its system
FAR_KM = 800.0          # ...and up to this far if it is a clear secondary:
FAR_MB = 4.0            # at least this much shallower than the system's deepest centre
HYST_MB = 2.0           # the main low keeps its place unless another is this much deeper
KM_PER_MB = 150.0       # distance from the current main low, counted as pressure
SYS_GAP_H = 6           # a system may miss one analysis
RESUME_H = 48           # a system absorbed by another can split out again within this long
SIDE_KM = FAR_KM        # members drawn as side tracks
SIDE_MB = 12.0          # ...if no more than this much shallower than the main low
SIDE_MIN = 3            # ...and there for at least this many analyses
GATE_KM = 400.0         # a system's main low can move this far between analyses (or SYS_SPEED km/h)
SYS_SPEED = 130.0


class System:
    __slots__ = ("id", "pts", "side", "members", "prim", "last_t", "dormant", "absorbed_t", "sw")

    def __init__(self, sid):
        self.id = sid
        self.pts = []           # [t, lat, lon, p, jump, src]
        self.side = {}          # tracklet id → [[t, lat, lon, p], ...] (current open segment)
        self.members = set()
        self.prim = None        # tracklet id of the main low
        self.last_t = None
        self.dormant = False
        self.absorbed_t = None
        self.sw = {}            # hour → mb the path dropped by changing main low (the old one's pressure minus the new)

    def points(self):
        return self.pts

    def side_points(self):
        out = []
        for segs in self.side.values():
            for seg in segs:
                if len(seg) >= SIDE_MIN:
                    out.append(seg)
        return out

    def add_side(self, tid, t, la, lo, p):
        segs = self.side.setdefault(tid, [[]])
        if segs[-1] and t - segs[-1][-1][0] > SYS_GAP_H:
            segs.append([])
        segs[-1].append([t, la, lo, p])

    def predicted(self, t):
        la, lo = self.pts[-1][1], self.pts[-1][2]
        if len(self.pts) >= 2 and not self.pts[-1][4]:
            a, b = self.pts[-2], self.pts[-1]
            span = b[0] - a[0]
            if span > 0:
                dt = t - b[0]
                la += 0.8 * (b[1] - a[1]) / span * dt
                lo += 0.8 * (b[2] - a[2]) / span * dt
        return la, lo


def _ids_by_frame(frames, tracks):
    """tracklet id of every low in every frame"""
    where = {}
    for tr in tracks:
        for i, t in enumerate(tr.t):
            where[(t, round(tr.lat[i], 2), round(tr.lon[i], 2), tr.p[i])] = tr
    out = []
    for t, lows in frames:
        ids = []
        for row in lows:
            tr = where.get((t, round(float(row[0]), 2), round(float(row[1]), 2), float(row[2])))
            ids.append(tr.id if tr is not None else -1)
        out.append(ids)
    return out, {tr.id: tr for tr in tracks}


def _clusters(lows, ids, prev_prims):
    """Group one analysis's lows around the deepest: [(seed index, [member indices])]"""
    n = len(lows)
    src = lows[:, 3] if lows.shape[1] > 3 else np.zeros(n)
    key = lows[:, 2] - np.array([HYST_MB if i in prev_prims else 0.0 for i in ids])
    order = np.lexsort((-np.array([1 if i in prev_prims else 0 for i in ids]), key))
    owner = np.full(n, -1)
    out = []
    for i in order:
        if owner[i] >= 0:
            continue
        owner[i] = len(out)
        mem = [int(i)]
        if not src[i]:                     # a tropical cyclone stays on its own
            d = trk.hav(lows[i, 0], lows[i, 1], lows[:, 0], lows[:, 1])
            near = (d <= SYS_KM) | ((d <= FAR_KM) & (lows[:, 2] >= lows[i, 2] + FAR_MB))
            for j in np.where((owner < 0) & near & (src == 0))[0]:
                owner[j] = len(out)
                mem.append(int(j))
        out.append((int(i), mem))
    return out


def build_systems(frames, tracks=None):
    """frames: [(t, ndarray[n,3|4])] sorted → list[System] (with points()/side_points())"""
    if tracks is None:
        tracks = trk.link(frames)
    ids_all, tr_by_id = _ids_by_frame(frames, tracks)
    done, live, nid = [], [], 0
    for (t, lows), ids in zip(frames, ids_all):
        if not len(lows):
            continue
        # retire systems that have gone quiet; forget absorbed ones that never came back
        keep = []
        for X in live:
            gap = t - X.last_t
            if (not X.dormant and gap > SYS_GAP_H) or (X.dormant and t - X.absorbed_t > RESUME_H):
                done.append(X)
            else:
                keep.append(X)
        live = keep
        prev_prims = {X.prim for X in live if not X.dormant}
        cl = _clusters(lows, ids, prev_prims)
        # match clusters to systems
        m, n = len(live), len(cl)
        score = np.zeros((m, n))
        for a, X in enumerate(live):
            for b, (seed, mem) in enumerate(cl):
                mids = {ids[j] for j in mem}
                if X.dormant:
                    s = 1.5 if ids[seed] == X.prim else 0.0   # below a live system that shares members
                elif X.prim in mids:
                    # the system whose main low leads the merged group keeps its name;
                    # within HYST_MB the older one does
                    k = next(j for j in mem if ids[j] == X.prim)
                    s = 3.0 - min(0.9, 0.1 * max(0.0, lows[k, 2] - lows[seed, 2] - HYST_MB))
                elif X.members & mids:
                    s = 2.0
                else:
                    pla, plo = X.predicted(t)
                    d = float(trk.hav(pla, plo, lows[seed, 0], lows[seed, 1]))
                    gate = max(GATE_KM, SYS_SPEED * (t - X.last_t))
                    s = 1.0 if d <= gate else 0.0
                if s:
                    s += 1e-6 * (t - X.pts[0][0])      # the older system keeps its identity
                score[a, b] = s
        got = {}
        if m and n:
            ri, ci = linear_sum_assignment(-score)
            for a, b in zip(ri, ci):
                if score[a, b] > 0:
                    got[b] = live[a]
        matched = set(id(X) for X in got.values())
        for b, (seed, mem) in enumerate(cl):
            X = got.get(b)
            if X is None:
                X = System(nid); nid += 1
                live.append(X)
            elif X.dormant:                    # split out again: fill the gap from its own tracklet
                tr = tr_by_id.get(X.prim)
                if tr is not None:
                    for i, tt in enumerate(tr.t):
                        if X.last_t < tt < t:
                            X.pts.append([tt, tr.lat[i], tr.lon[i], tr.p[i], False, tr.src[i]])
                X.dormant = False
            # the main low: the current one unless another is clearly deeper, counting distance
            if X.pts:
                pla, plo = X.predicted(t)
            best, bc = None, 1e18
            for j in mem:
                c = lows[j, 2]
                if X.pts:
                    c += float(trk.hav(pla, plo, lows[j, 0], lows[j, 1])) / KM_PER_MB
                    if ids[j] == X.prim:
                        c -= HYST_MB
                if c < bc:
                    best, bc = j, c
            la, lo, p = float(lows[best, 0]), float(lows[best, 1]), float(lows[best, 2])
            src = int(lows[best, 3]) if lows.shape[1] > 3 else 0
            if X.pts and ids[best] != X.prim:
                old = next((j for j in mem if ids[j] == X.prim), None)
                if old is not None and lows[old, 2] > p:
                    X.sw[t] = float(lows[old, 2] - p)
            X.pts.append([t, la, lo, p, False, src])
            X.prim = ids[best]
            X.members = {ids[j] for j in mem}
            X.last_t = t
            for j in mem:
                if j == best:
                    continue
                if lows[j, 2] <= p + SIDE_MB and float(trk.hav(la, lo, lows[j, 0], lows[j, 1])) <= SIDE_KM:
                    X.add_side(ids[j], t, float(lows[j, 0]), float(lows[j, 1]), float(lows[j, 2]))
        # systems not matched: absorbed if their main low sits in another system, else waiting
        for X in live:
            if id(X) in matched or X.dormant or X.last_t == t:
                continue
            if any(X.prim in {ids[j] for j in mem} for _s, mem in cl):
                X.dormant, X.absorbed_t = True, t
    return done + live


def build_storms(frames, tracks=None):
    """Systems → storms: each system's main-low path is joined like a single centre's
    track (continuations, hand-overs); the members ride along as side tracks."""
    if tracks is None:
        tracks = trk.link(frames)
    systems = build_systems(frames, tracks)
    paths, by_id = [], {}
    for X in systems:
        tr = trk.Tracklet(X.id)
        for t, la, lo, p, _j, src in X.pts:
            tr.t.append(t); tr.lat.append(la); tr.lon.append(lo); tr.p.append(p); tr.src.append(src)
        paths.append(tr); by_id[X.id] = X
    storms = trk.build_storms(paths)
    for st in storms:
        extra, st.sw = [], {}
        for tr, a, b, _join in st.parts:
            st.sw.update({t: v for t, v in by_id[tr.id].sw.items() if a <= t <= b})
            for seg in by_id[tr.id].side_points():
                seg = [q for q in seg if a <= q[0] <= b]
                if len(seg) >= 2:
                    m = trk.Tracklet(-1)
                    for t, la, lo, p in seg:
                        m.t.append(t); m.lat.append(la); m.lon.append(lo); m.p.append(p); m.src.append(0)
                    extra.append((m, m.t0, m.t1))
        st.side.extend(extra)
    return storms
