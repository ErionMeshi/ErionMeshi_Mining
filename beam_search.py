"""Beam search për problemin "Mine the Belt" (ESA SpOC). Përshkrimi i metodës është te README.md."""
import argparse
import heapq
import itertools
import json
import time
from collections import defaultdict
from contextlib import nullcontext
from multiprocessing import Pool

import numpy as np
import pykep as pk
import udp as U

# Të dhënat dhe konstantet e problemit (nga udp.py)
MU, T0 = U.MU_TRAPPIST, U.T_START.mjd2000
WINDOW = U.udp.mission_window[1]  # 1827 ditë
DVF = U.DV_per_fuel  # 1 njësi karburanti = 10 000 m/s
TMINE = U.TIME_TO_MINE_FULLY  # 30 ditë për 1 njësi mase
N = U.udp.n
TWO_PI = 2.0 * np.pi
A, ECC, INC, OM, ARG, M0 = (U.data[:, i] for i in range(1, 7))  # elementet orbitale
MASSES, MATS = U.asteroid_masses, U.asteroid_materials
VC, NMEAN = np.sqrt(MU / A), np.sqrt(MU / A**3)  # shpejtësia rrethore dhe lëvizja mesatare
POOLS = {m: np.where(MATS == m)[0] for m in range(4)}  # asteroidet sipas llojit (3 = karburant)

# Parametrat e metodës (README, seksioni 3)
KAPPA, ETA, W1, BURN, FBONUS = 60.0, 60.0, 1.5, 0.006, 0.6  # vlerësimi me mbushje me ujë
LAM, GAMMA = 60.0, 0.5  # vlera e karburantit në rafinim, pesha e vlerësimit të hapave të ardhshëm
MMIN, MMIN1, FMIN = 0.30, 0.15, 0.40  # masa minimale: materialet 0 dhe 2, materiali 1, karburanti
RESERVE, EPS = 0.15, 1e-4  # karburanti minimal pas një transferi drejt materiali, margjina e sigurisë
SCREEN, SCREEN_PM, TOPM, PW2 = 400, 50, 60, 10.0  # numri i kandidatëve në fazat e zgjerimit
WSCREEN, TOFSCREEN = (0.0, 10.0), (3.0, 6.0, 10.0, 16.0, 24.0, 36.0, 52.0)  # pritjet dhe kohët e fluturimit (ditë)
REFW, REFTOF = (-5.0, 0.0, 5.0), (0.75, 0.9, 1.0, 1.15, 1.35)  # ndryshimet e tyre në rafinim


# ---------------------------------------------------------------- fizika
def transfer_dv(a_from, t_dep, a_to, t_arr):
    """ΔV i saktë (m/s) i një transferi, me pykep; None nëse nuk ka zgjidhje."""
    try:
        r1, v1 = U.asteroids[a_from].eph(T0 + t_dep)
        r2, v2 = U.asteroids[a_to].eph(T0 + t_arr)
        lam = pk.lambert_problem(r1=r1, r2=r2, tof=(t_arr - t_dep) * pk.DAY2SEC, mu=MU, cw=False, max_revs=0)
        return np.linalg.norm(np.array(v1) - np.array(lam.get_v1()[0])) + np.linalg.norm(
            np.array(v2) - np.array(lam.get_v2()[0])
        )
    except Exception:
        return None


def kepler_state(idx, t):
    """Pozicionet dhe shpejtësitë (m, 3) e asteroideve idx në kohën t (ditë), të vektorizuara."""
    idx = np.asarray(idx)
    a, e = A[idx], ECC[idx]
    M = np.mod(M0[idx] + NMEAN[idx] * (t * 86400.0), TWO_PI)
    E = M + e * np.sin(M)
    for _ in range(8):  # ekuacioni i Keplerit me metodën e Njutonit
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    cE, sE = np.cos(E), np.sin(E)
    b = np.sqrt(1.0 - e * e)
    r = a * (1.0 - e * cE)
    x, y = a * (cE - e), a * b * sE
    k = np.sqrt(MU * a) / r
    vx, vy = -k * sE, k * b * cE
    cw_, sw_ = np.cos(ARG[idx]), np.sin(ARG[idx])
    ci, si = np.cos(INC[idx]), np.sin(INC[idx])
    cO, sO = np.cos(OM[idx]), np.sin(OM[idx])

    def rot(px, py):  # nga plani i orbitës në hapësirën 3D
        xp = px * cw_ - py * sw_
        yp = px * sw_ + py * cw_
        y1, z1 = yp * ci, yp * si
        return np.stack([xp * cO - y1 * sO, xp * sO + y1 * cO, z1], axis=1)

    return rot(x, y), rot(vx, vy)


def _stumpff(z):
    small = np.abs(z) < 1e-6
    zs = np.where(small, 1.0, z)
    sq = np.sqrt(np.abs(zs))
    pos = zs > 0
    C = np.where(pos, (1.0 - np.cos(sq)) / zs, (np.cosh(sq) - 1.0) / (-zs))
    S = np.where(pos, (sq - np.sin(sq)) / sq**3, (np.sinh(sq) - sq) / sq**3)
    return np.where(small, 0.5, C), np.where(small, 1.0 / 6.0, S)


def lambert_dv(r1, v1, r2, v2, tau_days, iters=26):
    """ΔV (m/s) i transfereve Lambert pa rrotullime shtesë, me variabla universale; inf nëse nuk ka zgjidhje."""
    with np.errstate(all="ignore"):
        r1, v1 = np.atleast_2d(r1), np.atleast_2d(v1)
        tau = np.asarray(tau_days, dtype=float) * 86400.0
        m = len(r2)
        r1n, r2n = np.linalg.norm(r1, axis=1), np.linalg.norm(r2, axis=1)
        cosd = np.einsum("ij,ij->i", r2, np.broadcast_to(r1, (m, 3))) / (r1n * r2n)
        crossz = r1[:, 0] * r2[:, 1] - r1[:, 1] * r2[:, 0]
        sind = np.sqrt(np.clip(1.0 - cosd**2, 0.0, None)) * np.where(crossz >= 0, 1.0, -1.0)
        Ac = sind * np.sqrt(r1n * r2n / np.maximum(1.0 - cosd, 1e-12))
        sm = np.sqrt(MU)

        def F(z):  # F(z) = 0 kur koha e fluturimit është tau
            C, S = _stumpff(z)
            y = r1n + r2n + Ac * (z * S - 1.0) / np.sqrt(C)
            yy = np.where(y > 0, y, 1.0)
            val = (yy / C) ** 1.5 * S + Ac * np.sqrt(yy) - sm * tau
            return np.where(y > 0, val, -1.0), y

        lo, hi = np.full(m, -60.0), np.full(m, TWO_PI**2 - 1e-3)
        for _ in range(iters):  # përgjysmim
            mid = 0.5 * (lo + hi)
            neg = F(mid)[0] < 0
            lo, hi = np.where(neg, mid, lo), np.where(neg, hi, mid)
        f, y = F(0.5 * (lo + hi))
        valid = (y > 0) & (np.abs(f) < 1e-3 * sm * tau) & (np.abs(Ac) > 1e-9)
        g = Ac * np.sqrt(y / MU)
        vl1 = (r2 - (1.0 - y / r1n)[:, None] * r1) / g[:, None]
        vl2 = ((1.0 - y / r2n)[:, None] * r2 - r1) / g[:, None]
        dv = np.linalg.norm(v1 - vl1, axis=1) + np.linalg.norm(v2 - vl2, axis=1)
        return np.where(valid & np.isfinite(dv), dv, np.inf)


# ---------------------------------------------------------------- vlerësime të shpejta të ΔV
GRID_DAYS, PTOFS, _G = 2000, (4.0, 8.0, 12.0, 18.0, 27.0), None


def grid():
    """Pozicionet dhe shpejtësitë e të gjitha asteroideve për çdo ditë (llogariten një herë)."""
    global _G
    if _G is None:
        gp = np.empty((GRID_DAYS, N, 3), dtype=np.float32)
        gv = np.empty((GRID_DAYS, N, 3), dtype=np.float32)
        for k in range(GRID_DAYS):
            gp[k], gv[k] = kepler_state(np.arange(N), float(k))
        _G = (gp, gv)
    return _G


def grid_pv(t):
    """Pozicionet (interpolim Hermite) dhe shpejtësitë e të gjitha asteroideve në kohën t."""
    gp, gv = grid()
    t = min(max(t, 0.0), GRID_DAYS - 1.001)
    i = int(t)
    f = t - i
    h = 86400.0
    h00, h10 = 2 * f**3 - 3 * f**2 + 1, f**3 - 2 * f**2 + f
    h01, h11 = -2 * f**3 + 3 * f**2, f**3 - f**2
    p = h00 * gp[i] + (h10 * h) * gv[i] + h01 * gp[i + 1] + (h11 * h) * gv[i + 1]
    return p, (1.0 - f) * gv[i] + f * gv[i + 1]


def pos_proxy(cur, t_dep):
    """ΔV i përafërt nga asteroidi cur drejt të gjithë të tjerëve, nga largësia dhe shpejtësia relative."""
    best = np.full(N, np.inf)
    for tf in PTOFS:
        rc, vc = kepler_state([cur], t_dep + tf)
        rt, vt = grid_pv(t_dep + tf)
        d = np.linalg.norm(rt - rc, axis=1) / (tf * 86400.0)
        best = np.minimum(best, np.hypot(d, 0.5 * np.linalg.norm(vt - vc, axis=1)))
    return best


def est_dv(cur, idx):
    """ΔV i përafërt nga orbitat: diferenca e shpejtësive rrethore dhe ndryshimi i planit."""
    dva = np.abs(VC[cur] - VC[idx])
    c = np.cos(INC[cur]) * np.cos(INC[idx]) + np.sin(INC[cur]) * np.sin(INC[idx]) * np.cos(OM[cur] - OM[idx])
    th = np.arccos(np.clip(c, -1.0, 1.0))
    return np.hypot(dva, 0.5 * (VC[cur] + VC[idx]) * th)


def lookahead(s):
    """ΔV mesatar drejt tre asteroideve më të lira të materialit më të paktë (ose karburantit)."""
    pool = POOLS[3] if s.fuel < 0.3 else POOLS[int(np.argmin(s.coll))]
    e = est_dv(s.ids[-1], pool)
    e[np.isin(pool, np.fromiter(s.vis, dtype=int, count=len(s.vis)))] = np.inf
    k = min(3, len(e))
    near = np.partition(e, k - 1)[:k]
    near = near[np.isfinite(near)]
    return float(near.mean()) if len(near) else float(VC.mean())


def _take(est, idx, k):
    """k elementet e idx me vlerësimin est më të vogël."""
    k = min(k, len(idx))
    if k <= 0:
        return []
    if k == len(idx):
        return idx.tolist()
    return idx[np.argpartition(est[idx], k - 1)[:k]].tolist()


# ---------------------------------------------------------------- gjendja dhe vlerësimi i saj
class S:
    """Zinxhir i pjesshëm: asteroidet, kohët e mbërritjes (ta) dhe të minimit (tm), karburanti, masat e mbledhura."""

    __slots__ = ("ids", "ta", "tm", "fuel", "coll", "vis", "key", "parent", "look")

    def __getstate__(self):  # proceseve paralele u dërgohet gjendja pa prindërit
        return (self.ids, self.ta, self.tm, self.fuel, self.coll, self.vis, self.key)

    def __setstate__(self, st):
        self.ids, self.ta, self.tm, self.fuel, self.coll, self.vis, self.key = st
        self.parent = self.look = None


def root(start):
    s = S()
    s.ids, s.ta, s.tm, s.fuel, s.coll, s.vis, s.key, s.parent, s.look = [start], [0.0], [0.0], 1.0, np.zeros(3), {start}, 0.0, None, None
    return s


def wf_level(C, Q, w):
    """Mbushja me ujë: niveli L që zgjidh  sum_k w_k * max(0, L - C_k) = Q."""
    order = np.argsort(C, axis=-1)
    c = np.take_along_axis(C, order, axis=-1)
    ws = w[order]
    c1, c2, c3 = c[..., 0], c[..., 1], c[..., 2]
    w1, w2, w3 = ws[..., 0], ws[..., 1], ws[..., 2]
    L1 = c1 + Q / w1  # ngrihet vetëm materiali më i paktë
    L2 = (Q + w1 * c1 + w2 * c2) / (w1 + w2)  # ngrihen dy më të paktët
    L3 = (Q + w1 * c1 + w2 * c2 + w3 * c3) / (w1 + w2 + w3)  # ngrihen të tre
    return np.where(L1 <= c2, L1, np.where(L2 <= c3, L2, L3))


def state_key(C, t, tm_c, fuel):
    """Vlera e një gjendjeje: niveli i pritshëm i materialit më të paktë në fund (README, ekuacionet 7-9)."""
    C = np.asarray(C, dtype=float)
    rem = np.maximum(WINDOW - t - tm_c, 0.0)  # ditët që mbeten pas minimit këtu
    Q = (rem + ETA * np.minimum(fuel, BURN * rem)) / KAPPA  # materiali që mund të mblidhet ende
    shape = np.broadcast(C[..., 0], Q).shape
    Q, C = np.broadcast_to(Q, shape), np.broadcast_to(C, shape + (3,))
    w = np.array([1.0, W1, 1.0])
    return np.max([wf_level(C + FBONUS * e, Q, w) for e in np.eye(3)], axis=0)  # asteroidi i fundit është falas


def make_child(s, c, tm, t_arr, dv):
    """Gjendja pas transferit nga s te asteroidi c (tm: koha e qëndrimit te asteroidi i fundit i s)."""
    fuel = s.fuel - dv / DVF
    full = min(60.0, TMINE * MASSES[c])
    coll = s.coll.copy()
    if MATS[c] == 3:  # karburant: minohet derisa të mbushet rezervuari
        tm_c = min(full, max(0.0, TMINE * (1.0 - fuel)))
        fuel = min(1.0, fuel + tm_c / TMINE)
    else:  # material: minohet i gjithë asteroidi
        tm_c = full
        coll[MATS[c]] += tm_c / TMINE
    ch = S()
    ch.ids, ch.ta, ch.tm = s.ids + [c], s.ta + [t_arr], s.tm[:-1] + [tm, tm_c]
    ch.fuel, ch.coll, ch.vis, ch.parent, ch.look = fuel, coll, s.vis | {c}, None, None
    ch.key = float(state_key(coll, t_arr, tm_c, fuel))
    return ch


# ---------------------------------------------------------------- zgjerimi i një gjendjeje (3 faza)
def candidates(s, cur, base):
    """Faza 1: asteroidet e pavizituara më të afërta sipas ΔV të përafërt, plus disa për çdo lloj."""
    t_dep0 = s.ta[-1] + min(60.0, base)
    est = np.minimum(pos_proxy(cur, t_dep0), pos_proxy(cur, t_dep0 + PW2))
    est[list(s.vis)] = np.inf
    est[MASSES < np.where(MATS == 3, FMIN, np.where(MATS == 1, MMIN1, MMIN))] = np.inf
    fin = np.flatnonzero(np.isfinite(est))
    if len(fin) == 0:
        return None
    sel = set(_take(est, fin, SCREEN))
    for m in range(4):
        sel.update(_take(est, POOLS[m][np.isfinite(est[POOLS[m]])], SCREEN_PM))
    need = POOLS[int(np.argmin(s.coll))]  # materiali më i paktë deri tani
    sel.update(_take(est, need[np.isfinite(est[need])], SCREEN_PM * 2))
    if s.fuel < 0.5:
        sel.update(_take(est, POOLS[3][np.isfinite(est[POOLS[3]])], SCREEN_PM * 2))
    return np.fromiter(sel, dtype=int)


def screen(s, cur, base, sub):
    """Faza 2: për çdo kandidat provohen kombinime (pritje, kohë fluturimi); mbahen TOPM më të mirët."""
    m = len(sub)
    mats = MATS[sub]
    full = np.minimum(60.0, TMINE * MASSES[sub])
    isf = (mats == 3)[None, :]
    C = np.tile(s.coll, (m, 1))  # masat pas vizitës te secili kandidat
    rows = np.flatnonzero(mats != 3)
    C[rows, mats[rows]] += full[rows] / TMINE
    t_last = s.ta[-1]
    combos = [(w, tof) for w in WSCREEN for tof in TOFSCREEN if t_last + min(60.0, base + w) + tof <= WINDOW]
    if not combos:
        return None
    nc = len(combos)
    tm_arr = np.array([min(60.0, base + w) for w, _ in combos])
    tof_arr = np.array([tof for _, tof in combos])
    ta_arr = t_last + tm_arr + tof_arr
    cache, R1, V1, R2, V2 = {}, [], [], [], []
    for ci in range(nc):
        td = t_last + tm_arr[ci]
        if td not in cache:
            cache[td] = kepler_state([cur], td)
        r1, v1 = cache[td]
        r2, v2 = kepler_state(sub, ta_arr[ci])
        R1.append(np.broadcast_to(r1, (m, 3)))
        V1.append(np.broadcast_to(v1, (m, 3)))
        R2.append(r2)
        V2.append(v2)
    dv = lambert_dv(np.concatenate(R1), np.concatenate(V1), np.concatenate(R2), np.concatenate(V2), np.repeat(tof_arr, m)).reshape(nc, m)
    fa = s.fuel - dv / DVF  # karburanti pas transferit
    ok = np.isfinite(dv) & (fa >= EPS) & (isf | (fa >= RESERVE))
    tm_c = np.where(isf, np.minimum(full[None, :], np.maximum(0.0, TMINE * (1.0 - fa))), full[None, :])
    fnew = np.where(isf, np.minimum(1.0, fa + tm_c / TMINE), fa)
    key = np.where(ok, state_key(C[None, :, :], ta_arr[:, None], tm_c, fnew), -np.inf)
    bi = key.argmax(0)  # kombinimi më i mirë për çdo kandidat
    best_key = key[bi, np.arange(m)]
    oj = np.array([int(j) for j in np.argsort(-best_key)[:TOPM] if np.isfinite(best_key[j])], dtype=int)
    if len(oj) == 0:
        return None
    return sub[oj], tm_arr[bi][oj] - base, tof_arr[bi][oj]


def refine(s, cur, base, cs, w0, tof0):
    """Faza 3: kombinime rreth zgjidhjes së përafërt; zgjidhet ai me J = ditë + LAM * karburant më të vogël."""
    m2 = len(cs)
    isf = (MATS[cs] == 3)[None, :]
    dws = np.array([dw for dw in REFW for _ in REFTOF])
    fts = np.array([ft for _ in REFW for ft in REFTOF])
    nc2 = len(dws)
    w = np.maximum(0.0, w0[None, :] + dws[:, None])
    tm2 = np.minimum(60.0, base + w)
    td = s.ta[-1] + tm2
    tf = np.maximum(0.5, tof0[None, :] * fts[:, None])
    ta2 = td + tf
    r1, v1 = kepler_state(np.full(nc2 * m2, cur), td.ravel())
    r2, v2 = kepler_state(np.tile(cs, nc2), ta2.ravel())
    dv2 = lambert_dv(r1, v1, r2, v2, tf.ravel(), iters=32).reshape(nc2, m2)
    fa2 = s.fuel - dv2 / DVF
    ok = (ta2 <= WINDOW) & np.isfinite(dv2) & (fa2 >= EPS) & (isf | (fa2 >= RESERVE))
    J = np.where(ok, (tm2 - base + tf) + LAM * dv2 / DVF, np.inf)
    bk = J.argmin(0)
    return [
        make_child(s, int(cs[k]), float(tm2[bk[k], k]), float(ta2[bk[k], k]), float(dv2[bk[k], k]))
        for k in range(m2)
        if np.isfinite(J[bk[k], k])
    ]


def expand(s):
    """Të gjitha gjendjet pasardhëse të s."""
    cur, base = s.ids[-1], s.tm[-1]
    sub = candidates(s, cur, base)
    top = screen(s, cur, base, sub) if sub is not None else None
    return refine(s, cur, base, *top) if top is not None else []


# ---------------------------------------------------------------- fundi i misionit
def best_leg(s, cur, c, base, ws, tofs):
    """Transferi më i mirë cur -> c me pykep, mbi pritjet ws dhe kohët tofs: (J, tm, t_arr, dv) ose None."""
    best = None
    for w in ws:
        tm = min(60.0, base + w)
        t_dep = s.ta[-1] + tm
        for tof in tofs:
            t_arr = t_dep + tof
            if t_arr > WINDOW or tof < 0.5:
                continue
            dv = transfer_dv(cur, t_dep, c, t_arr)
            if dv is None or s.fuel - dv / DVF < EPS:
                continue
            J = 0.004 * (tm - base + tof) + 0.3 * dv / DVF
            if best is None or J < best[0]:
                best = (J, tm, t_arr, dv)
    return best


def finale(s):
    """Një transfer përfundimtar drejt asteroidit që e rrit më shumë minimumin e materialeve, ose None."""
    cur, base = s.ids[-1], s.tm[-1]
    if s.ta[-1] + min(60.0, base) + 0.5 > WINDOW:
        return None
    est = pos_proxy(cur, s.ta[-1] + min(60.0, base))
    est[list(s.vis)] = np.inf
    full = np.minimum(60.0, TMINE * MASSES) / TMINE
    cmin = s.coll.min()
    gain = np.zeros(N)  # sa rritet minimumi nëse vizitohet asteroidi
    for m in range(3):
        others = np.delete(s.coll, m).min()
        gain[MATS == m] = np.minimum(others, s.coll[m] + full[MATS == m]) - cmin
    gain[~np.isfinite(est)] = 0.0
    cand = np.flatnonzero(gain > 1e-9)
    if len(cand) == 0:
        return None
    sub = cand[np.argsort(est[cand])[:250]]
    g = gain[sub]
    best_sc = np.full(len(sub), -np.inf)
    btm, btof = np.zeros(len(sub)), np.zeros(len(sub))
    for w in (0.0, 5.0, 15.0):
        tm = min(60.0, base + w)
        t_dep = s.ta[-1] + tm
        r1, v1 = kepler_state([cur], t_dep)
        for tof in TOFSCREEN:
            t_arr = t_dep + tof
            if t_arr > WINDOW:
                continue
            r2, v2 = kepler_state(sub, t_arr)
            dv = lambert_dv(r1[0], v1[0], r2, v2, tof)
            ok = np.isfinite(dv) & (s.fuel - dv / DVF >= EPS)
            sc = g - 0.3 * dv / DVF * 0.1 - 1e-4 * t_arr  # rritja e minimumit dominon
            upd = ok & (sc > best_sc)
            best_sc = np.where(upd, sc, best_sc)
            btm, btof = np.where(upd, tm, btm), np.where(upd, tof, btof)
    best = None
    for j in np.argsort(-best_sc)[:6]:
        if not np.isfinite(best_sc[j]):
            break
        c, w0, tof0 = int(sub[j]), btm[j] - base, btof[j]
        b = best_leg(s, cur, c, base, sorted({w0, w0 + 4.0}), sorted({tof0, max(0.5, tof0 * 0.85), tof0 * 1.2}))
        if b is None:
            continue
        ch = make_child(s, c, b[1], b[2], b[3])
        if ch.coll.min() > cmin + 1e-9 and (best is None or ch.coll.min() > best.coll.min()):
            best = ch
    if best is not None:
        best.parent = s
    return best


def add_finales(states, max_chain=4):
    """Gjendjet bashkë me zgjatjet e tyre me deri në max_chain transfere përfundimtare."""
    out = list(states)
    for s in states:
        cur = s
        for _ in range(max_chain):
            cur = finale(cur)
            if cur is None:
                break
            out.append(cur)
    return out


# ---------------------------------------------------------------- kërkimi me tufë
def beam_search(pool, start, B, BW, boff=0.0, n_elite=20):
    """Kërkim me tufë mbi koshe kohore me gjerësi BW ditë; kthen gjendjet elitare."""
    bucket = lambda s: int((s.ta[-1] + s.tm[-1] + boff) // BW)
    s0 = root(start)
    buckets = defaultdict(list)
    buckets[bucket(s0)].append(s0)
    elite, elite2, cnt, nb = [], [], itertools.count(), 0
    while buckets:
        b = min(buckets)  # koshi më i hershëm
        states = sorted(buckets.pop(b), key=lambda s: s.key, reverse=True)[: 3 * B]
        for s in states:
            if s.look is None:
                s.look = lookahead(s)
        states.sort(key=lambda s: s.key - GAMMA * s.look / DVF, reverse=True)
        seen, keep = set(), []
        for s in states:  # B gjendjet më të mira, pa dublikata
            sig = (s.ids[-1], int(s.ta[-1] // 5))
            if sig not in seen:
                seen.add(sig)
                keep.append(s)
                if len(keep) >= B:
                    break
        for s in keep:  # elitat: sipas minimumit dhe sipas minimumit pas asteroidit të fundit falas
            c = np.sort(s.coll)
            for heap, v in ((elite, c[0]), (elite2, np.minimum(c[1], c[0] + FBONUS))):
                item = (float(v), next(cnt), s)
                if len(heap) < n_elite:
                    heapq.heappush(heap, item)
                elif item[0] > heap[0][0]:
                    heapq.heapreplace(heap, item)
        results = pool.map(expand, keep, chunksize=1) if pool else [expand(s) for s in keep]
        for s, children in zip(keep, results):
            for ch in children:
                ch.parent = s
                buckets[bucket(ch)].append(ch)
        nb += 1
        if nb % 20 == 0:
            print(f"  dita {keep[0].ta[-1]:6.0f} | materialet {keep[0].coll.round(2)} | minimumi më i mirë {max(e[0] for e in elite):.3f}")
    out, seen_ids = [], set()
    for e in sorted(elite, key=lambda e: -e[0]) + sorted(elite2, key=lambda e: -e[0]):
        if id(e[2]) not in seen_ids:
            seen_ids.add(id(e[2]))
            out.append(e[2])
    return out


# ---------------------------------------------------------------- vlerësimi dhe ruajtja
def evaluate(states):
    """[(objektivi, gjendja, x)] për zgjidhjet e vlefshme sipas udp.fitness, e mira e para."""
    res = []
    for s in states:
        if max(s.tm) > 60.0 + 1e-9 or max(s.ta) > WINDOW or min(s.tm) < 0.0:
            continue
        try:
            x = U.convert_to_chromosome(s.ta + s.tm + s.ids)
            f = U.udp.fitness(x)
        except Exception:
            continue
        if f[1] == 0 and max(f[2:]) <= 0:
            res.append((f[0], s, x))
    return sorted(res, key=lambda r: r[0])


def file_objective(path):
    """Objektivi i zgjidhjes në skedar, ose None nëse skedari mungon ose zgjidhja nuk është e vlefshme."""
    try:
        with open(path) as fh:
            d = json.load(fh)
        f = U.udp.fitness((d[0] if isinstance(d, list) else d)["decisionVector"])
        return float(f[0]) if f[1] == 0 and max(f[2:]) <= 0 else None
    except Exception:
        return None


def save_if_better(x, f, path):
    """Ruan zgjidhjen vetëm nëse është më e mirë se ajo që ka skedari (make_submission.py e përgatit për platformë)."""
    old = file_objective(path)
    if old is not None and old <= f + 1e-12:
        return False
    with open(path, "w") as fh:
        json.dump({"decisionVector": [float(v) for v in x], "problem": "mine-the-belt", "challenge": "spoc-mining"}, fh)
    return True


def main():
    ap = argparse.ArgumentParser(description="Beam search për 'Mine the Belt' (ESA SpOC). Shih README.md.")
    ap.add_argument("--start-id", type=int, help="asteroidi i nisjes")
    ap.add_argument("--starts", type=int, default=1, help="numri i nisjeve të rastësishme (materialet 0, 1, 2 me radhë)")
    ap.add_argument("--seed", type=int, default=0, help="fara e rastësisë për nisjet")
    ap.add_argument("--beam", type=int, default=40, help="gjerësia e tufës B")
    ap.add_argument("--bw", type=float, default=8.0, help="gjerësia e koshit kohor (ditë)")
    ap.add_argument("--boff", type=float, default=0.0, help="zhvendosja e kufijve të koshave (ditë)")
    ap.add_argument("--jobs", type=int, default=4, help="numri i proceseve paralele")
    ap.add_argument("--out", default="best.json", help="skedari i zgjidhjes (ndryshohet vetëm nga një zgjidhje më e mirë)")
    args = ap.parse_args()

    grid()  # llogaritet para proceseve paralele
    rng = np.random.default_rng(args.seed)
    starts = [args.start_id] if args.start_id is not None else [int(rng.choice(POOLS[r % 3])) for r in range(args.starts)]
    best = None
    with (Pool(args.jobs) if args.jobs > 1 else nullcontext()) as pool:
        for start in starts:
            t = time.time()
            print(f"Nisja nga asteroidi {start} (lloji {MATS[start]}), B = {args.beam}, koshe {args.bw:g} ditë")
            ev = evaluate(add_finales(beam_search(pool, start, args.beam, args.bw, args.boff)))
            if not ev:
                print("  asnjë zgjidhje e vlefshme")
                continue
            saved = save_if_better(ev[0][2], ev[0][0], args.out)
            print(f"  objektivi = {ev[0][0]:.4f} ({time.time() - t:.0f} s)" + (f", ruajtur te {args.out}" if saved else ""))
            if best is None or ev[0][0] < best[0]:
                best = ev[0]
    if best is not None:
        U.udp.pretty(best[2])


if __name__ == "__main__":
    main()
