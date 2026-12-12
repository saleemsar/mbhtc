"""Mixed-Basis Hyper Tetra-Cell MBHTC(m): N = 12*2^m nodes (g, x), g in Z_2^m, x = (i,j) a node of the
truncated tetrahedron.  Cell links: (g,(i,j))-(g,(i,k)), (g,(i,j))-(g,(j,i)).
Group links (paired columns): (g,x)-(g^b, xbar), xbar = (j,i), b in B_x, with B_xbar = B_x.
B_x = R(h_x) C where h_x in A4 is the even permutation with h(0)=i, h(1)=j, R = direct sum of the 4-dim
permutation representation (blocks of 4 bits permuted by h) and, for m not divisible by 4, a 1-, 2- or 3-dim
representation; C is one basis of Z_2^m with R(tau)C = C for tau = (01)(23), so that B_xbar = B_x (table bases.json).
paired=False gives the unpaired variant (g,x)-(g^b,x), kept for the ablation."""
import itertools, json, os
from collections import deque
HERE = os.path.dirname(os.path.abspath(__file__))
P = [(i, j) for i in range(4) for j in range(4) if i != j]; IX = {p: k for k, p in enumerate(P)}
A4 = [p for p in itertools.permutations(range(4)) if sum(p[a] > p[b] for a in range(4) for b in range(a + 1, 4)) % 2 == 0]
H_OF = {(p[0], p[1]): p for p in A4}
def cell_nbrs(x):
    i, j = x; return [(i, k) for k in range(4) if k not in (i, j)] + [(j, i)]
CELL = {IX[x]: [IX[y] for y in cell_nbrs(x)] for x in P}
BAR = [IX[(P[k][1], P[k][0])] for k in range(12)]
TAU = (1, 0, 3, 2)
def apply_mat(cols, v):
    r = 0; k = 0
    while v:
        if v & 1: r ^= cols[k]
        v >>= 1; k += 1
    return r
def rank(vs):
    rows = list(vs); r = 0
    for bit in range(max(v.bit_length() for v in rows) if rows else 0):
        piv = [k for k in range(r, len(rows)) if rows[k] >> bit & 1]
        if not piv: continue
        rows[r], rows[piv[0]] = rows[piv[0]], rows[r]
        for k in range(len(rows)):
            if k != r and rows[k] >> bit & 1: rows[k] ^= rows[r]
        r += 1
    return r
# GF(2) representations of A4
def rep1(p): return [1]
def rep2(p):   # A4 -> A4/V4 = Z3 acting on GF(4) by multiplication with w
    pair = lambda q: frozenset([frozenset([q[0], q[1]]), frozenset([q[2], q[3]])])
    P3 = [frozenset([frozenset([0, 1]), frozenset([2, 3])]), frozenset([frozenset([0, 2]), frozenset([1, 3])]), frozenset([frozenset([0, 3]), frozenset([1, 2])])]
    img = [P3.index(frozenset(frozenset(p[x] for x in s) for s in q)) for q in P3]
    k = [[0, 1, 2], [1, 2, 0], [2, 0, 1]].index(img); W = [0b01, 0b10]
    for _ in range(k): W = [apply_mat([0b10, 0b11], c) for c in W]
    return W
def rep3(p):   # even-weight words of the 4-dim permutation module (bit 3 = parity)
    full = lambda w: w | ((bin(w).count('1') & 1) << 3)
    perm = lambda w: sum(((w >> a) & 1) << p[a] for a in range(4))
    return [perm(full(1 << k)) & 0b111 for k in range(3)]
def rep4(p): return [1 << p[k] for k in range(4)]
REPS = {1: rep1, 2: rep2, 3: rep3, 4: rep4}
def parts_of(m): return [4] * (m // 4) + ([m % 4] if m % 4 else [])
def R(h, parts):
    cols = []; off = 0
    for d in parts:
        cols += [c << off for c in REPS[d](h)]; off += d
    return cols
def bases(m, C, parts=None):
    parts = parts or parts_of(m); out = [None] * 12
    for x in P:
        Rh = R(H_OF[x], parts); out[IX[x]] = [apply_mat(Rh, c) for c in C]
    return out
def stats(m, B, paired=True):
    n = 12; N = n << m; tot = 0; D = 0
    for s in range(n):
        dist = [-1] * N; dist[s] = 0; q = deque([s])
        while q:
            u = q.popleft(); g, i = divmod(u, n); du = dist[u] + 1
            for j in CELL[i]:
                v = g * n + j
                if dist[v] < 0: dist[v] = du; q.append(v)
            for b in B[i]:
                v = (g ^ b) * n + (BAR[i] if paired else i)
                if dist[v] < 0: dist[v] = du; q.append(v)
        D = max(D, max(dist)); tot += sum(dist)
    return D, tot / (n * (N - 1))
def load(name='bases_paired.json'):
    p = os.path.join(HERE, name)
    return {int(k): v for k, v in json.load(open(p)).items()} if os.path.exists(p) else {}
def network(m, C=None, parts=None, paired=True):
    import networkx as nx
    if C is None: e = load('bases_paired.json' if paired else 'bases.json')[m]; C, parts = e['C'], e['parts']
    B = bases(m, C, parts); G = nx.Graph()
    for g in range(1 << m):
        for x in P:
            for y in cell_nbrs(x): G.add_edge((g, x), (g, y))
            for b in B[IX[x]]: G.add_edge((g, x), (g ^ b, (x[1], x[0]) if paired else x))
    return G
