"""Properties of MBHTC(m) for the bases in bases.json: cost, distances, vertex-transitivity, connectivity,
bisection (exact for small m, linear-cut upper bound and spectral lower bound otherwise), two-column routing,
broadcast schedules. Writes props.json."""
import json, sys, itertools, time
import numpy as np, networkx as nx
from collections import deque
import mbhtc as MB
from mbhtc import P, IX, CELL, cell_nbrs, H_OF, R, A4, apply_mat, BAR, TAU
BAS = MB.load('bases_paired.json'); out = {}
CELLD = np.zeros((12, 12), int)
for s in range(12):
    d = [-1] * 12; d[s] = 0; q = deque([s])
    while q:
        u = q.popleft()
        for v in CELL[u]:
            if d[v] < 0: d[v] = d[u] + 1; q.append(v)
    CELLD[s] = d
def dist_from(m, B, s):
    n = 12; N = n << m; dist = np.full(N, -1); dist[s] = 0; q = deque([s])
    while q:
        u = q.popleft(); g, i = divmod(u, n)
        for j in CELL[i]:
            v = g * n + j
            if dist[v] < 0: dist[v] = dist[u] + 1; q.append(v)
        for b in B[i]:
            v = (g ^ b) * n + BAR[i]
            if dist[v] < 0: dist[v] = dist[u] + 1; q.append(v)
    return dist.reshape(1 << m, n)
def weights(m, B):
    G = 1 << m; W = np.zeros((12, G), int)
    for i in range(12):
        for c in range(G): W[i][apply_mat(B[i], c)] = bin(c).count('1')
    return W
def two_column(m, W):
    """paired columns: flipping u in B_x (weight w) ends in column x if w is even, xbar if odd.
    cost = dc(a,x) + w_x(u) + dc(end1, y) + w_y(u^delta) + dc(end2, b), minimised over x, y, u."""
    G = 1 << m; xor = np.arange(G)[:, None] ^ np.arange(G)[None, :]; INF = 10 ** 6
    Wp = {(x, par): np.where(W[x] % 2 == par, W[x], INF) for x in range(12) for par in (0, 1)}
    end = lambda x, par: BAR[x] if par else x
    best = np.full((12, G, 12), INF)
    for x in range(12):
        for p1 in (0, 1):                     # one column pair only
            best = np.minimum(best, CELLD[:, x][:, None, None] + Wp[(x, p1)][None, :, None] + CELLD[end(x, p1), :][None, None, :])
    for x in range(12):
        for y in range(12):
            for p1 in (0, 1):
                for p2 in (0, 1):
                    conv = np.min(Wp[(x, p1)][:, None] + Wp[(y, p2)][xor], axis=0)
                    best = np.minimum(best, CELLD[:, x][:, None, None] + CELLD[end(x, p1), y] + conv[None, :, None] + CELLD[end(y, p2), :][None, None, :])
    return best
def check_vt(m, B):
    """explicit automorphisms: translations and sigma_k:(g,x)->(R(k)g, k.x); verify sigma_k maps edges to edges"""
    parts = BAS[m]['parts']; Bset = [set(b) for b in B]
    for k in A4:
        Rk = R(k, parts)
        for x in P:
            kx = (k[x[0]], k[x[1]])
            if {apply_mat(Rk, b) for b in B[IX[x]]} != Bset[IX[kx]]: return False
            if {(k[y[0]], k[y[1]]) for y in cell_nbrs(x)} != set(cell_nbrs(kx)): return False
    # transitivity of the generated group on the 12 cell nodes: A4 acts regularly
    if any(set(B[BAR[i]]) != set(B[i]) for i in range(12)): return False
    return len({(k[0], k[1]) for k in A4}) == 12
def position_cut(m):
    """min over 6/6 splits of the 12 positions: cell links cut + m links for every pair {x,xbar} that is split, per group"""
    best = None
    for S in itertools.combinations(range(12), 6):
        S = set(S); c = sum(1 for a in range(12) for b in CELL[a] if a < b and (a in S) != (b in S)) + m * sum(1 for a in range(12) if a < BAR[a] and (a in S) != (BAR[a] in S))
        best = c if best is None else min(best, c)
    return best << m
def linear_cut(m, B):
    """min over nonzero linear functionals f of the number of group links with f(b)=1 (cut into two equal halves)"""
    best = None
    for f in range(1, 1 << m):
        c = sum(sum(bin(b & f).count('1') & 1 for b in B[i]) for i in range(12)) << (m - 1)
        best = c if best is None else min(best, c)
    return best
def spectral_lb(G):
    L = nx.laplacian_matrix(G, nodelist=sorted(G)).astype(float).toarray(); ev = np.linalg.eigvalsh(L)
    N = len(G); return ev[1] * N / 4
def bis_exact(G, tl):
    import pulp
    nodes = list(G); p = pulp.LpProblem('b', pulp.LpMinimize)
    x = {v: pulp.LpVariable(f'x{n}', cat='Binary') for n, v in enumerate(nodes)}; y = {e: pulp.LpVariable(f'y{i}', lowBound=0) for i, e in enumerate(G.edges)}
    p += pulp.lpSum(y.values()); p += pulp.lpSum(x.values()) == len(nodes) // 2; p += x[nodes[0]] == 0
    for (a, b), v in y.items(): p += v >= x[a] - x[b]; p += v >= x[b] - x[a]
    p.solve(pulp.HiGHS(msg=False, timeLimit=tl)); return round(pulp.value(p.objective)), pulp.LpStatus[p.status]
def moore(deg, N):
    D = 0; tot = 1; layer = 1
    while tot < N:
        layer = deg if D == 0 else layer * (deg - 1); tot += layer; D += 1
    return D
# ---- broadcasting (bitset simulation of the schedules of Section 5)
CELL_O2A = None; CELL_A2A = None
def cell_schedules():
    import net as NT
    o2a = NT.cell_bcast((0, 1)); seq, per = NT.cell_a2a(5)
    conv = lambda st: [(IX[a], IX[b]) for a, b in st]
    return [conv(st) for st in o2a], [conv(st) for st in seq], per
def cell_o2a_from(x):
    """4-step cell broadcast from x: the stored schedule from (0,1) mapped by the A4 element taking (0,1) to x"""
    k = H_OF[P[x]]; mp = lambda a: IX[(k[P[a][0]], k[P[a][1]])]
    return [[(mp(a), mp(b)) for a, b in st] for st in CELL_O2A]
def one_to_all(m, B, src_x):
    """column phase along B_src (each hop lands in the partner column), then the cell phase in every group,
    started from the one informed node of that group"""
    n = 12; inf = {(0, src_x)}; steps = 0
    for b in B[src_x]:
        new = {(g ^ b, BAR[x]) for g, x in inf}; assert not ({(g, x) for g, x in new} & inf); inf |= new; steps += 1
    assert len({g for g, _ in inf}) == 1 << m and len(inf) == 1 << m
    start = {g: x for g, x in inf}; sched = {x: cell_o2a_from(x) for x in set(start.values())}
    for t_ in range(4):
        new = set()
        for g, x0 in start.items():
            for a, b in sched[x0][t_]:
                if (g, a) in inf and (g, b) not in inf: new.add((g, b))
        inf |= new; steps += 1
    return steps, len(inf) == n << m
def all_to_all(m, B):
    """cell phase first (5 exchange steps, unit messages), then m exchanges over the shared basis of each column pair;
    both columns of a pair use the same order (that of the column with i<j)"""
    n = 12; N = n << m; K = {(g, x): {(g, x)} for g in range(1 << m) for x in range(n)}; vol = 0; steps = 0
    order = {x: (B[x] if P[x][0] < P[x][1] else B[BAR[x]]) for x in range(n)}
    for st in CELL_A2A:
        big = 0
        for g in range(1 << m):
            for a, b in st:
                A, Bk = K[(g, a)], K[(g, b)]; big = max(big, len(A - Bk), len(Bk - A)); u = A | Bk; K[(g, a)] = u; K[(g, b)] = set(u)
        vol += big; steps += 1
    for t_ in range(m):
        big = 0; done = set()
        for g in range(1 << m):
            for x in range(n):
                if (g, x) in done: continue
                h = (g ^ order[x][t_], BAR[x]); A, Bk = K[(g, x)], K[h]; assert not (A & Bk)
                big = max(big, len(Bk)); u = A | Bk; K[(g, x)] = u; K[h] = set(u); done |= {(g, x), h}
        vol += big; steps += 1
    return steps, all(len(k) == N for k in K.values()), vol
if __name__ == '__main__':
    CELL_O2A, CELL_A2A, per = cell_schedules()
    ms = [int(a) for a in sys.argv[1:]] or sorted(BAS)
    for m in ms:
        t0 = time.time(); e = BAS[m]; B = MB.bases(m, e['C'], e['parts']); N = 12 << m; deg = m + 3
        Dm = np.stack([dist_from(m, B, s) for s in range(12)])            # [x][g][y] from (0,x)
        mask = np.ones_like(Dm, bool)
        for x in range(12): mask[x, 0, x] = False
        D = int(Dm.max()); Lavg = float(Dm[mask].mean())
        hist = np.bincount(Dm[mask].ravel()).tolist()
        W = weights(m, B); T2 = two_column(m, W)
        r = dict(m=m, N=N, degree=deg, degree_log=round(deg - np.log2(N), 3), links=N * deg // 2, D=D, L=Lavg, hist=hist,
                 two_column_exact=bool((T2[mask] == Dm[mask]).all()), two_column_bad=int((T2[mask] != Dm[mask]).sum()),
                 vt=check_vt(m, B), linear_cut=linear_cut(m, B), position_cut=position_cut(m), moore_D=moore(deg, N),
                 union_generators=len({b for bb in B for b in bb}))
        so, ok = one_to_all(m, B, 0); r['o2a_steps'] = so; r['o2a_ok'] = ok
        sa, oka, vol = all_to_all(m, B); r['a2a_steps'] = sa; r['a2a_ok'] = oka; r['a2a_vol'] = vol
        if m <= 5:
            G = MB.network(m, e['C'], e['parts'], paired=True); r['spectral_lb'] = spectral_lb(G)
            if m <= 4: r['kappa'] = nx.node_connectivity(G); r['lambda'] = nx.edge_connectivity(G)
            if m <= 4: r['bis_exact'] = bis_exact(G, 1200)
        elif m <= 7:
            G = MB.network(m, e['C'], e['parts'], paired=True); r['spectral_lb'] = spectral_lb(G)
        r['secs'] = round(time.time() - t0, 1); out[m] = r
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k != 'hist'}, flush=True)
        prev = json.load(open('props.json')) if __import__('os').path.exists('props.json') else {}
        prev.update({str(k): v for k, v in out.items()}); json.dump(prev, open('props.json', 'w'), indent=1, default=float)
