"""
beam_rollout.py - EKSPERIMENTAL: beam search me VLERESIM ME ROLLOUT (metoda "pilot") per SpOC "Mine the Belt".

PSE U PROVUA
    Beam-i i zakonshem (beam_search.py) i krahason gjendjet e nje koshe kohore me nje formule ("key") qe shikon
    vetem gjendjen e tanishme. Ne 96 gjendje te matura, "key" e parashikonte rezultatin perfundimtar dobet
    (korrelacioni +0.23), ndersa nje rollout 300-ditor me mire (+0.42).

IDEJA
    Ne cdo kose, per M gjendjet me te mira sipas "key", bejme nje ROLLOUT: e vazhdojme zinxhirin me nje greedy te
    shpejte per H dite (parazgjedhje 300) dhe e vleresojme gjendjen me "key" qe arrin ne fund te atyre H diteve.
    Te gjitha rollout-et e nje koshe perfundojne ne te njejten kohe te ardhshme, prandaj krahasimi eshte i drejte.
    Mbahen B gjendjet me vleren me te mire te rollout-it dhe zgjerohen normalisht.
    - Greedy-u zgjedh femijen me fitimin me te madh te "key" PER DITE (pa kete, ai pranon fluturime te gjata).
    - Rollout-i qe ngec pa karburant para fundit te misionit merr nje denim.
    - HIBRID: rollout perdoret vetem deri 'horizon' dite para fundit; ne fund mbahen M gjendje sipas "key"
      (si beam_search.py, me logjiken e fundit te misionit). Pa kete, rezultati del me keq.
    Fizika, kandidatet, Lambert-i, "key", ruajtja: nga beam_search.py (ky skedar i importon).

REZULTATET E TESTEVE (krahasim i drejte, i njejti start)
    E njejta gjeresi (20):          hibridi me mire ne 3/3 starte, mesatarisht +0.51
    E njejta KOHE (~400 s):         beam_search.py me beam 150 me mire ne 2/3, mesatarisht +0.37
    Starti 5882 (me i miri yni):    hibridi 60/180 -> -9.384 (1183 s); beam_search.py 250 -> -10.191 (492 s)
    Pra per te njejten kohe kompjuteri, me mire eshte beam_search.py me gjeresi me te madhe. Ky skedar mbahet
    si eksperiment i dokumentuar; per rezultate perdor beam_search.py.

PERDORIMI (nga folderi kryesor i projektit, sepse udp.py lexon te dhenat nga atje)
    python Testimet/beam_rollout.py --beam 20 --pilot 60 --horizon 300 --start-id 4000 --jobs 4 --out rollout.json
"""
import argparse
import heapq
import itertools
import multiprocessing as mp
import os
import sys
import time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # beam_search.py eshte nje folder me lart
import beam_search as B  # noqa: E402

# parametrat e zgjerimit te shpejte (rollout) dhe te zgjerimit rezerve (kur rollout-i ngec)
FAST = dict(screen=120, screen_pm=12, topm=6, pw2=0.0, wscreen=(0.0,), tofscreen=(5.0, 10.0, 18.0, 30.0),
            refw=(0.0,), reftof=(0.9, 1.0, 1.15), gamma=0.0)
SAFE = dict(screen=200, screen_pm=25, topm=10, pw2=10.0, wscreen=(0.0, 10.0, 25.0),
            tofscreen=(3.0, 6.0, 10.0, 16.0, 24.0, 36.0, 52.0), refw=(0.0,), reftof=(0.9, 1.0, 1.15), gamma=0.0)
DEAD = 1.0  # denimi i nje rollout-i qe ngec (pa hope te mundshme) para fundit te misionit


def ready(s):
    """Koha kur gjendja eshte gati per nisje (mberritja + minimi)."""
    return s.ta[-1] + s.tm[-1]


def rollout(task):
    """Vazhdon gjendjen s me greedy (fitimi i "key" per dite) deri ne kohen t_end. Kthen (vlera, gjendja e fundit)."""
    s, P, t_end = task
    PF, PS = dict(P, **FAST), dict(P, **SAFE)
    cur = s
    while ready(cur) < t_end:
        kids = B.expand((cur, PF)) or B.expand((cur, PS))
        if not kids:
            stuck = ready(cur) < B.WINDOW - 30.0
            return cur.key - (DEAD if stuck else 0.0), cur
        k0, r0 = cur.key, ready(cur)
        cur = max(kids, key=lambda c: (c.key - k0) / max(ready(c) - r0, 1.0))
    return cur.key, cur


def beam_rollout(pool, inits, Bw, M, H, P, BW=12.0, verbose=True, n_elite=20, r_until=None):
    """Beam me kosha kohore si ne beam_search.py, por B gjendjet e cdo koshe zgjidhen nga M kandidate sipas vleres
    se rollout-it H-ditor. Kthen elitat + rollout-et me te mira qe arriten fundin."""
    bucket = lambda s: int(ready(s) // BW)
    buckets = defaultdict(list)
    for s0 in inits:
        buckets[bucket(s0)].append(s0)
    elite, elite2, finals, cnt, nb = [], [], [], itertools.count(), 0
    while buckets:
        b = min(buckets)
        states = sorted(buckets.pop(b), key=lambda s: s.key, reverse=True)
        if P["gamma"] > 0:  # si ne beam_search.py: korrigjim i lehte me lookahead
            states = states[: 3 * M]
            for s in states:
                if s.look is None:
                    s.look = B.lookahead(s)
            states.sort(key=lambda s: s.key - P["gamma"] * s.look / B.DVF, reverse=True)
        seen, cand = set(), []
        for s in states:  # pa dublikate
            sig = (s.ids[-1], int(s.ta[-1] // 5))
            if sig not in seen:
                seen.add(sig)
                cand.append(s)
                if len(cand) >= M:
                    break
        if r_until is None:
            r_until = B.WINDOW - H
        if len(cand) > Bw and b * BW <= r_until:  # duhet zgjedhur: rollout per secilin kandidat (jo ne fund)
            t_end = b * BW + H
            tasks = [(s, P, t_end) for s in cand]
            res = pool.map(rollout, tasks, chunksize=1) if pool else [rollout(t) for t in tasks]
            order = sorted(range(len(cand)), key=lambda i: (res[i][0], cand[i].key), reverse=True)
            keep = [cand[i] for i in order[:Bw]]
            for v, fin in res:  # rollout-et qe arriten fundin jane zgjidhje te plota
                if ready(fin) >= B.WINDOW - 30.0:
                    item = (float(fin.coll.min()), next(cnt), fin)
                    if len(finals) < n_elite:
                        heapq.heappush(finals, item)
                    elif item[0] > finals[0][0]:
                        heapq.heapreplace(finals, item)
        else:
            keep = cand
        for s in keep:  # elitat si ne beam_search.py
            c = np.sort(s.coll)
            for heap, v in ((elite, c[0]), (elite2, B.final_min(c[0], c[1], P["fbonus"]))):
                item = (float(v), next(cnt), s)
                if len(heap) < n_elite:
                    heapq.heappush(heap, item)
                elif item[0] > heap[0][0]:
                    heapq.heapreplace(heap, item)
        tasks = [(s, P) for s in keep]
        results = pool.map(B.expand, tasks, chunksize=1) if pool else [B.expand(t) for t in tasks]
        for s, children in zip(keep, results):
            for ch in children:
                ch.parent = s
                buckets[bucket(ch)].append(ch)
        nb += 1
        if verbose and nb % 20 == 0:
            top = keep[0]
            print(f"  kosha {b:4d} | t={top.ta[-1]:7.1f} | fuel={top.fuel:.2f} | mat={top.coll.round(2)} "
                  f"| elite={max(e[0] for e in elite):.3f} | rollout max={max([f[0] for f in finals], default=0):.3f}", flush=True)
    out, seen_ids = [], set()
    for e in sorted(elite, key=lambda e: -e[0]) + sorted(elite2, key=lambda e: -e[0]) + sorted(finals, key=lambda e: -e[0]):
        if id(e[2]) not in seen_ids:
            seen_ids.add(id(e[2]))
            out.append(e[2])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--beam", type=int, default=40, help="sa gjendje mbahen ne cdo kose")
    ap.add_argument("--pilot", type=int, default=0, help="sa kandidate ne cdo kose marrin rollout (0 = 3*beam)")
    ap.add_argument("--horizon", type=float, default=300.0, help="sa dite zgjat rollout-i")
    ap.add_argument("--r-until", type=float, default=-1.0, help="rollout vetem deri ne kete dite (-1 = 1827 - horizon); pas saj si beam_search.py")
    ap.add_argument("--starts", type=int, default=1, help="sa starte te rinj")
    ap.add_argument("--start-id", type=int, default=None, help="asteroidi i startit (ndryshe i rastesishem)")
    ap.add_argument("--stratified", action="store_true", help="startet nga asteroide te materialeve 0,1,2 me radhe")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=4, help="procese paralele (cdo proces ~0.5 GB RAM)")
    ap.add_argument("--bw", type=float, default=12.0, help="gjeresia e koshes kohore (dite)")
    ap.add_argument("--out", default="best.json", help="ruhet ketu VETEM nese eshte me e mira se ajo qe ka skedari")
    for k, v in B.DEFAULT_P.items():
        if not isinstance(v, tuple):
            ap.add_argument("--" + k.replace("_", "-"), type=type(v), default=v)
    args = ap.parse_args()
    P = {k: getattr(args, k) if not isinstance(v, tuple) else v for k, v in B.DEFAULT_P.items()}
    M = args.pilot or 3 * args.beam
    rng = np.random.default_rng(args.seed)
    if args.start_id is not None:
        starts = [args.start_id]
    elif args.stratified:
        starts = [int(rng.choice(B.POOLS[r % 3])) for r in range(args.starts)]
    else:
        starts = [int(v) for v in rng.choice(B.N, size=args.starts, replace=False)]
    B.grid()
    best = None
    pool = mp.Pool(args.jobs) if args.jobs > 1 else None
    try:
        for r, start in enumerate(starts):
            t = time.time()
            print(f"Start {r}: asteroidi {start} (materiali {B.MATS[start]}), beam={args.beam}, pilot={M}, horizon={args.horizon:g}", flush=True)
            el = beam_rollout(pool, [B.root(start)], args.beam, M, args.horizon, P, args.bw,
                              r_until=None if args.r_until < 0 else args.r_until)
            ev = B.evaluate(B.add_finales(el, P))
            if not ev:
                print("  asnje zgjidhje e vlefshme")
                continue
            saved = B.save_if_better(ev[0][2], ev[0][0], args.out)
            print(f"  -> objektivi = {ev[0][0]:.4f} | {time.time() - t:.0f}s" + (f" | ruajtur ne {args.out}" if saved else ""), flush=True)
            if best is None or ev[0][0] < best[0]:
                best = ev[0]
    finally:
        if pool:
            pool.close()
            pool.join()
    if best is not None:
        print(f"\nMe e miri ne kete run: {best[0]:.4f}  (lideri: -10.7)")
        print(f"Skedari {args.out} permban tani: {B.file_objective(args.out):.4f}")


if __name__ == "__main__":
    main()
