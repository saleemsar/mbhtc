"""Fast distance evaluation of mixed-basis networks with numpy.
Node (g, x): g in Z_2^m, x a cell node. One boolean array of 2^m groups per cell node; a BFS layer is a handful of
array operations. Translations g -> g^a are automorphisms of every mixed-basis network, so BFS from (0, x) for the
cell nodes x gives all distances; for vertex-transitive assignments one source suffices."""
import numpy as np
def bfs_layers(cell, bar, bases, m, src):
    """returns list c[t] = number of nodes at distance t from (0, src)"""
    n = len(cell); G = 1 << m; ar = np.arange(G, dtype=np.int64)
    perm = {}
    for x in range(n):
        for b in bases[x]:
            if b not in perm: perm[b] = ar ^ b
    V = np.zeros((n, G), bool); F = np.zeros((n, G), bool); F[src, 0] = True; V[src, 0] = True; counts = [1]
    while True:
        Nw = np.zeros((n, G), bool)
        for x in range(n):
            fx = F[x]
            if not fx.any(): continue
            for y in cell[x]: Nw[y] |= fx
            tgt = Nw[bar[x]] if bar is not None else Nw[x]
            for b in bases[x]: tgt |= fx[perm[b]]
        Nw &= ~V
        c = int(Nw.sum())
        if c == 0: break
        V |= Nw; F = Nw; counts.append(c)
    return counts
def stats(cell, bar, bases, m, sources=(0,)):
    n = len(cell); N = n << m; D = 0; tot = 0
    for s in sources:
        c = bfs_layers(cell, bar, bases, m, s); assert sum(c) == N, 'disconnected'
        D = max(D, len(c) - 1); tot += sum(t * k for t, k in enumerate(c))
    return D, tot / (len(sources) * (N - 1))
if __name__ == '__main__':
    import mbhtc as MB, time
    cell = [MB.CELL[x] for x in range(12)]
    for m, e in MB.load().items():
        B = MB.bases(m, e['C'], e['parts']); t = time.time(); s1 = stats(cell, MB.BAR, B, m); s12 = stats(cell, MB.BAR, B, m, range(12))
        print(m, s1, s12, (e['D'], round(e['L'], 6)), round(time.time() - t, 3), 's')
