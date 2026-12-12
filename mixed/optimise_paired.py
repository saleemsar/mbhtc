"""Hill climbing over tau-invariant bases C (paired MBHTC); objective (diameter, average distance)."""
import sys, json, random, time
from mbhtc import bases, stats, rank, parts_of, R, TAU, apply_mat
m = int(sys.argv[1]); budget = float(sys.argv[2]); seed = int(sys.argv[3])
rng = random.Random(seed); parts = parts_of(m); Rt = R(TAU, parts)
def orbit(c): return tuple(sorted({c, apply_mat(Rt, c)}))
def rand_C():
    while True:
        orbs = []; used = set(); tries = 0
        while sum(len(o) for o in orbs) < m and tries < 1000:
            tries += 1; o = orbit(rng.randrange(1, 1 << m))
            if sum(len(x) for x in orbs) + len(o) <= m and not (set(o) & used): orbs.append(o); used |= set(o)
        C = [c for o in orbs for c in o]
        if len(C) == m and rank(C) == m: return orbs
def flat(orbs): return [c for o in orbs for c in o]
def score(orbs): return stats(m, bases(m, flat(orbs), parts))
t0 = time.time(); best = None; evals = 0
while time.time() - t0 < budget:
    cur = rand_C(); cs = score(cur); evals += 1; stall = 0
    while time.time() - t0 < budget and stall < 300:
        new = list(cur); k = rng.randrange(len(new)); size = len(new[k])
        for _ in range(50):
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
print(json.dumps(dict(m=m, D=D, L=L, C=flat(orbs), parts=parts, evals=evals, seed=seed)), flush=True)
