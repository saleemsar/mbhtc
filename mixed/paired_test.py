"""Paired-column variant: group links (g,x)-(g^b, xbar), xbar=(j,i), b in B_x, B_xbar = B_x (needs R(tau)C = C, tau=(01)(23))."""
import random, sys
from collections import deque
import mbhtc as MB
from mbhtc import P, IX, CELL, H_OF, R, apply_mat, rank
TAU = (1, 0, 3, 2)
BAR = [IX[(P[k][1], P[k][0])] for k in range(12)]
def stats(m, B):
    n = 12; N = n << m; tot = 0; D = 0
    for s in range(n):
        dist = [-1] * N; dist[s] = 0; q = deque([s])
        while q:
            u = q.popleft(); g, i = divmod(u, n); du = dist[u] + 1
            for j in CELL[i]:
                v = g * n + j
                if dist[v] < 0: dist[v] = du; q.append(v)
            for b in B[i]:
                v = (g ^ b) * n + BAR[i]
                if dist[v] < 0: dist[v] = du; q.append(v)
        D = max(D, max(dist)); tot += sum(dist)
    return D, tot / (n * (N - 1))
def invariant_C(m, parts, rng):
    Rt = R(TAU, parts)
    while True:
        # build C as union of tau-orbits {c, R(tau)c}
        C = []
        while len(C) < m:
            c = rng.randrange(1, 1 << m); o = {c, apply_mat(Rt, c)}
            if len(C) + len(o) <= m and not (o & set(C)): C += sorted(o)
        if rank(C) == m: return C
def graph(m, B):
    import networkx as nx
    G = nx.Graph()
    for g in range(1 << m):
        for i in range(12):
            for j in CELL[i]: G.add_edge((g, i), (g, j))
            for b in B[i]: G.add_edge((g, i), (g ^ b, BAR[i]))
    return G
if __name__ == '__main__':
    rng = random.Random(1)
    for m in (3, 4, 5, 6, 7):
        parts = MB.parts_of(m); best = None
        for t in range(150 if m <= 5 else 40):
            C = invariant_C(m, parts, rng); B = MB.bases(m, C, parts)
            assert all(set(B[BAR[i]]) == set(B[i]) for i in range(12))
            s = stats(m, B)
            if best is None or s < best[0]: best = (s, C)
        print(m, 12 << m, 'paired best D,L', best[0], 'C', best[1], 'mixed-basis(unpaired) L', MB.load()[m]['L'], flush=True)
        if m == 3:
            sys.path.insert(0, '.'); from properties import bis_exact
            G = graph(m, MB.bases(m, best[1], parts)); print('   exact bisection', bis_exact(G, 600), 'deg', set(dict(G.degree()).values()))
