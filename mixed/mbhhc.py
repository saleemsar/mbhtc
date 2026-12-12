"""Mixed-basis hyper hexa-cell (MB-HHC): the idea applied to HHC's own six-node cell.
Cell: triangular prism, nodes a + 3b (a in Z3, b in Z2); matched pairs are the rungs {a, a+3}.
rho(a, b) = (a+1, b+1) has order 6 and acts regularly; rho^3 swaps the two nodes of a rung.
Bases: B_{rho^k(0)} = M^k C with M^3 = I (blocks of the companion matrix of x^2+x+1, identity on a last odd bit),
so both nodes of a rung share a basis and (g, x) -> (M g, rho x) is an automorphism: vertex-transitive.
Same nodes, degree and links as HHC with m group dimensions."""
import sys, json, random, time
import fast
from mbhtc import apply_mat, rank
PRISM = [[1, 2, 3], [0, 2, 4], [0, 1, 5], [0, 4, 5], [1, 3, 5], [2, 3, 4]]
BAR = [3, 4, 5, 0, 1, 2]
def rho(i): a, b = i % 3, i // 3; return (a + 1) % 3 + 3 * ((b + 1) % 2)
ORDER = [0]
while len(ORDER) < 6: ORDER.append(rho(ORDER[-1]))
def M_of(m):
    cols = []
    for k in range(0, m - 1, 2): cols += [0b10 << k, 0b11 << k]
    if m % 2: cols.append(1 << (m - 1))
    return cols
def bases(m, C):
    M = M_of(m); out = [None] * 6; cur = list(C)
    for k, pos in enumerate(ORDER):
        out[pos] = list(cur); cur = [apply_mat(M, c) for c in cur]
    assert all(set(out[BAR[i]]) == set(out[i]) for i in range(6))
    return out
def hhc(k):
    N = 6 << k; return k + 2, (7 / 6 + k / 2) * N / (N - 1)
if __name__ == '__main__':
    m = int(sys.argv[1]); budget = float(sys.argv[2]); rng = random.Random(int(sys.argv[3]))
    def rand_C():
        while True:
            C = [rng.randrange(1, 1 << m) for _ in range(m)]
            if rank(C) == m: return C
    t0 = time.time(); best = None; evals = 0
    while time.time() - t0 < budget:
        C = rand_C(); cs = fast.stats(PRISM, BAR, bases(m, C), m); evals += 1; stall = 0
        while time.time() - t0 < budget and stall < 200:
            C2 = list(C); C2[rng.randrange(m)] = rng.randrange(1, 1 << m)
            if rank(C2) < m: continue
            s = fast.stats(PRISM, BAR, bases(m, C2), m); evals += 1
            if s <= cs: stall = 0 if s < cs else stall + 1; C, cs = C2, s
            else: stall += 1
        if best is None or cs < best[0]: best = (cs, C)
    (D, L), C = best; h = hhc(m)
    print(json.dumps(dict(m=m, N=6 << m, D=D, L=L, C=C, hhcD=h[0], hhcL=h[1], evals=evals)), flush=True)
