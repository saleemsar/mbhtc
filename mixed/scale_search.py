"""Basis search for MBHTC(m), m = 8..16 (N = 3072 .. 786432), same symmetry and objective as optimise_paired.py,
with the fast evaluator. usage: scale_search.py m budget_seconds seed"""
import sys, json, random, time
import mbhtc as MB, fast
from mbhtc import bases, rank, parts_of, R, TAU, apply_mat
m = int(sys.argv[1]); budget = float(sys.argv[2]); seed = int(sys.argv[3])
rng = random.Random(seed); parts = parts_of(m); Rt = R(TAU, parts); cell = [MB.CELL[x] for x in range(12)]
def orbit(c): return tuple(sorted({c, apply_mat(Rt, c)}))
def flat(o): return [c for x in o for c in x]
def rand_C():
    while True:
        orbs = []; used = set(); tries = 0
        while sum(len(o) for o in orbs) < m and tries < 2000:
            tries += 1; o = orbit(rng.randrange(1, 1 << m))
            if sum(len(x) for x in orbs) + len(o) <= m and not (set(o) & used): orbs.append(o); used |= set(o)
        C = flat(orbs)
        if len(C) == m and rank(C) == m: return orbs
def score(orbs): return fast.stats(cell, MB.BAR, bases(m, flat(orbs), parts), m)
t0 = time.time(); best = None; evals = 0; first = []
while time.time() - t0 < budget:
    cur = rand_C(); cs = score(cur); evals += 1; stall = 0
    if len(first) < 20: first.append(cs)
    while time.time() - t0 < budget and stall < 150:
        new = list(cur); k = rng.randrange(len(new)); size = len(new[k])
        for _ in range(60):
            o = orbit(rng.randrange(1, 1 << m))
            if len(o) == size and not (set(o) & set(flat(new[:k] + new[k + 1:]))): break
        else: continue
        new[k] = o
        if rank(flat(new)) < m: continue
        s = score(new); evals += 1
        if s <= cs: stall = 0 if s < cs else stall + 1; cur, cs = new, s
        else: stall += 1
    if best is None or cs < best[0]: best = (cs, cur)
(D, L), orbs = best
print(json.dumps(dict(m=m, N=12 << m, D=D, L=L, C=flat(orbs), parts=parts, evals=evals, seed=seed, random_start=first)), flush=True)
