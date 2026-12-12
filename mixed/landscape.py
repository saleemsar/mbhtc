"""Degree-distance landscape near N = 1536: direct networks, router-level high-radix topologies and bounds.
Dragonfly (Kim et al. 2008): g = a*h + 1 groups of a fully connected routers, h global links per router, one global
link between every pair of groups (absolute arrangement). HyperX / generalised hypercube: Hamming graph K_S^L.
Slim Fly (Besta & Hoefler 2014): MMS graph, 2q^2 routers, degree (3q - delta)/2, diameter 2 (closed form)."""
import json, itertools, numpy as np
from scipy.sparse import csr_matrix
import scale_compare as SC
def dragonfly(a, h):
    g = a * h + 1; N = a * g; E = []
    for G in range(g):
        for i in range(a):
            for j in range(i + 1, a): E.append((G * a + i, G * a + j))
    # group G port p (0..a*h-1) connects to group (G + p + 1) mod g; port p belongs to router p // h
    for G in range(g):
        for p in range(a * h):
            T = (G + p + 1) % g; q = a * h - 1 - p          # the matching port of group T towards G
            u, v = G * a + p // h, T * a + q // h
            if u < v: E.append((u, v))
    E = np.array(sorted(set(E))); A = csr_matrix((np.ones(2 * len(E), np.int8), (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), shape=(N, N))
    deg = np.diff(A.indptr); assert deg.min() == deg.max() == a - 1 + h, (deg.min(), deg.max())
    return A
def moore_curve(N, degs): return [dict(deg=d, D=SC.moore(d, N)[0], L=SC.moore(d, N)[1]) for d in degs]
if __name__ == '__main__':
    pts = []
    T = json.load(open('data/topo.json'))
    for r in T:
        if r['target'] == 1536 and r['name'] not in ('Ring',): pts.append(dict(name=r['name'], N=r['N'], deg=r['deg'], D=r['D'], L=r['L'], kind='direct'))
    A = SC.rrg(1536, 10); D, L, _ = SC.graph_stats(A, 1536); pts.append(dict(name='Random regular', N=1536, deg=10, D=D, L=float(L), kind='random'))
    A = dragonfly(14, 7); D, L, _ = SC.graph_stats(A, A.shape[0]); pts.append(dict(name='Dragonfly', N=A.shape[0], deg=20, D=D, L=float(L), kind='router'))
    S, Ld = 12, 3; N = S ** Ld; pts.append(dict(name='HyperX', N=N, deg=Ld * (S - 1), D=Ld, L=Ld * (S - 1) / S * N / (N - 1), kind='router'))
    q = 27; N = 2 * q * q; k = (3 * q + 1) // 2; pts.append(dict(name='Slim Fly', N=N, deg=k, D=2, L=2 - k / (N - 1), kind='router'))
    import os
    if os.path.exists('data/scale.json'):
        sc = json.load(open('data/scale.json'))
        for r in sc.get('mbhhc', []):
            if r['N'] == 1536: pts.append(dict(name='MB-HHC', N=1536, deg=r['m'] + 3, D=r['D'], L=r['L'], kind='direct'))
    out = dict(points=pts, moore=moore_curve(1536, list(range(3, 96))))
    json.dump(out, open('data/landscape.json', 'w'), indent=1)
    for p in pts: print(f"{p['name']:16s} N={p['N']:5d} deg={p['deg']:3d} D={p['D']:3d} L={p['L']:.3f}")
