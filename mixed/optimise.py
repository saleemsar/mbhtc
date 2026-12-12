"""Hill climbing over the basis C (A4 symmetry fixed); objective (diameter, average distance)."""
import sys, json, random, time
from mbhtc import bases, stats, rank, parts_of
m = int(sys.argv[1]); budget = float(sys.argv[2]); seed = int(sys.argv[3])
rng = random.Random(seed); start = json.load(open('a4_best.json')).get(str(m))
parts = parts_of(m)
def rand_C():
    while True:
        C = [rng.randrange(1, 1 << m) for _ in range(m)]
        if rank(C) == m: return C
def score(C): return stats(m, bases(m, C, parts))
best = None
seeds = [rand_C() for _ in range(3)]
if start and start['parts'] == parts: seeds.insert(0, start['C'])
t0 = time.time(); evals = 0
for C in seeds:
    cur = (score(C), C); evals += 1
    stall = 0
    while time.time() - t0 < budget and stall < 400:
        C2 = list(cur[1]); k = rng.randrange(m)
        if rng.random() < 0.5: C2[k] ^= C2[rng.randrange(m)] if rng.random() < 0.5 else (1 << rng.randrange(m))
        else: C2[k] = rng.randrange(1, 1 << m)
        if rank(C2) < m or C2 == cur[1]: continue
        s = score(C2); evals += 1
        if s <= cur[0]:
            stall = 0 if s < cur[0] else stall + 1; cur = (s, C2)
        else: stall += 1
    if best is None or cur[0] < best[0]: best = cur
    if time.time() - t0 > budget: break
(D, L), C = best
print(json.dumps(dict(m=m, D=D, L=L, C=C, parts=parts, evals=evals, seed=seed)), flush=True)
