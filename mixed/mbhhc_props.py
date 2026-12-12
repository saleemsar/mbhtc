"""Checks for MB-HHC: degree and links equal to HHC, vertex-transitive automorphism, two-pair routing exactness,
one-to-all in m+3 = ceil(log2 N) steps, all-to-all in m+3 steps with N-1 messages, connectivity, bisection."""
import json, itertools, numpy as np, networkx as nx
from collections import deque
import mbhhc, fast
from mbhhc import PRISM, BAR, ORDER, rho
from mbhtc import apply_mat
BH = {json.loads(l)['m']: json.loads(l) for l in open('mbhhc_results.jsonl')}
CD = np.zeros((6, 6), int)
for s in range(6):
    d = [-1] * 6; d[s] = 0; q = deque([s])
    while q:
        u = q.popleft()
        for v in PRISM[u]:
            if d[v] < 0: d[v] = d[u] + 1; q.append(v)
    CD[s] = d
# cell schedules by search
PM = []
def rec(left, cur):
    if not left: PM.append(tuple(cur)); return
    a = left[0]
    for b in PRISM[a]:
        if b in left[1:]: rec([z for z in left if z not in (a, b)], cur + [(a, b)])
rec(list(range(6)), [])
def gossip(seq):
    K = [{v} for v in range(6)]; vol = 0
    for mt in seq:
        big = 0
        for a, b in mt: big = max(big, len(K[a] - K[b]), len(K[b] - K[a])); u = K[a] | K[b]; K[a] = set(u); K[b] = set(u)
        vol += big
    return all(len(k) == 6 for k in K), vol
G3 = min((gossip(s)[1], s) for s in itertools.product(PM, repeat=3) if gossip(s)[0])
def bcast_from(src):
    for seq in itertools.product(PM, repeat=3):
        inf = {src}
        for mt in seq:
            new = set()
            for a, b in mt:
                if a in inf and b not in inf: new.add(b)
                elif b in inf and a not in inf: new.add(a)
            inf |= new
        if len(inf) == 6: return seq
BC = {x: bcast_from(x) for x in range(6)}
out = {'matchings': len(PM), 'cell_gossip_steps': 3, 'cell_gossip_vol': G3[0], 'cell_bcast_3_steps_from_every_node': all(BC.values())}
for m in (4, 5, 6, 7, 8):
    B = mbhhc.bases(m, BH[m]['C']); G = 1 << m; N = 6 * G; M = mbhhc.M_of(m)
    vt = all({apply_mat(M, b) for b in B[x]} == set(B[rho(x)]) and BAR[rho(x)] == rho(BAR[x]) and {rho(y) for y in PRISM[x]} == set(PRISM[rho(x)]) for x in range(6))
    # distances from the 6 nodes of group 0
    T = np.zeros((6, G, 6), int)
    for s in range(6):
        dist = -np.ones(N, int); dist[s] = 0; q = deque([s])
        while q:
            u = q.popleft(); g, i = divmod(u, 6)
            for v in [g * 6 + j for j in PRISM[i]] + [(g ^ b) * 6 + BAR[i] for b in B[i]]:
                if dist[v] < 0: dist[v] = dist[u] + 1; q.append(v)
        T[s] = dist.reshape(G, 6)
    W = np.zeros((6, G), int)
    for i in range(6):
        for c in range(G): W[i][apply_mat(B[i], c)] = bin(c).count('1')
    INF = 10 ** 6; xor = np.arange(G)[:, None] ^ np.arange(G)[None, :]; Wp = {(x, p): np.where(W[x] % 2 == p, W[x], INF) for x in range(6) for p in (0, 1)}; end = lambda x, p: BAR[x] if p else x
    best = np.full((6, G, 6), INF)
    for x in range(6):
        for p1 in (0, 1): best = np.minimum(best, CD[:, x][:, None, None] + Wp[(x, p1)][None, :, None] + CD[end(x, p1), :][None, None, :])
        for y in range(6):
            for p1 in (0, 1):
                for p2 in (0, 1):
                    conv = np.min(Wp[(x, p1)][:, None] + Wp[(y, p2)][xor], axis=0)
                    best = np.minimum(best, CD[:, x][:, None, None] + CD[end(x, p1), y] + conv[None, :, None] + CD[end(y, p2), :][None, None, :])
    mask = np.ones_like(T, bool)
    for x in range(6): mask[x, 0, x] = False
    # one-to-all from (0, src): group phase along B_src, then cell phase
    ok_o2a = True
    for src in range(6):
        inf = {(0, src)}
        for b in B[src]: inf |= {(g ^ b, BAR[x]) for g, x in inf}
        start = {g: x for g, x in inf}; ok_o2a &= len(start) == G
        for t in range(3):
            new = set()
            for g, x0 in start.items():
                for a, b in BC[x0][t]:
                    if (g, a) in inf and (g, b) not in inf: new.add((g, b))
                    elif (g, b) in inf and (g, a) not in inf: new.add((g, a))
            inf |= new
        ok_o2a &= len(inf) == N
    # all-to-all: cell gossip, then m exchanges over the shared basis of each rung
    K = {(g, x): {(g, x)} for g in range(G) for x in range(6)}; vol = 0
    for mt in G3[1]:
        big = 0
        for g in range(G):
            for a, b in mt: A_, B_ = K[(g, a)], K[(g, b)]; big = max(big, len(A_ - B_), len(B_ - A_)); u = A_ | B_; K[(g, a)] = u; K[(g, b)] = set(u)
        vol += big
    order = {x: (B[x] if x < BAR[x] else B[BAR[x]]) for x in range(6)}
    for t in range(m):
        big = 0; done = set()
        for g in range(G):
            for x in range(6):
                if (g, x) in done: continue
                h = (g ^ order[x][t], BAR[x]); A_, B_ = K[(g, x)], K[h]; assert not (A_ & B_); big = max(big, len(B_)); u = A_ | B_; K[(g, x)] = u; K[h] = set(u); done |= {(g, x), h}
        vol += big
    r = dict(N=N, D=int(T.max()), L=float(T[mask].mean()), vt=bool(vt), two_pair_exact=bool((best[mask] == T[mask]).all()), two_pair_bad=int((best[mask] != T[mask]).sum()),
             o2a_steps=m + 3, o2a_ok=bool(ok_o2a), a2a_steps=m + 3, a2a_ok=all(len(k) == N for k in K.values()), a2a_vol=vol)
    if m <= 5:
        Gx = nx.Graph()
        for g in range(G):
            for x in range(6):
                for y in PRISM[x]: Gx.add_edge((g, x), (g, y))
                for b in B[x]: Gx.add_edge((g, x), (g ^ b, BAR[x]))
        r['degree'] = sorted(set(dict(Gx.degree()).values())); r['links'] = Gx.number_of_edges(); r['kappa'] = nx.node_connectivity(Gx)
        if m == 4:
            import properties as PR
            r['bis'] = PR.bis_exact(Gx, 240)
    out[m] = r; print(m, r, flush=True)
json.dump(out, open('data/mbhhc_props.json', 'w'), indent=1, default=str)
