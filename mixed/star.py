"""Truncated tetrahedron cell, node (i,j) = cluster i, port to j.  Group label: t blocks, each an even-weight
4-bit word (3 bits).  Cluster i uses in block b the 'star' generators {c, k} (pairs of points) with centre
c = tau_b(i), i.e. flips of bit pairs; star = basis of the even-weight space."""
import itertools
from explore import stats, std, rank
from explore2 import TT, P
# encode even-weight 4-bit word w (bits 0..3) in 3 bits: drop bit 3 (determined by parity)
def enc(w): return w & 0b111
def star(c):  # basis of even-weight space: pairs {c,k}
    return [enc((1<<c)|(1<<k)) for k in range(4) if k!=c]
def bases(t, taus):
    m=3*t; out=[]
    for (i,j) in P:
        B=[]
        for b in range(t):
            B += [v<<(3*b) for v in star(taus[b][i])]
        assert rank(B,m)==m
        out.append(B)
    return out
for t in (1,2,3):
    m=3*t; base=stats(TT,[std(m)]*12,m)
    same=stats(TT,bases(t,[[0,1,2,3]]*t),m)
    best=None
    for taus in itertools.product(list(itertools.permutations(range(4))), repeat=t-1):
        s=stats(TT,bases(t,[(0,1,2,3)]+list(taus)),m)
        if best is None or s<best[0]: best=(s,taus)
    print(f"t={t} m={m} N={12<<m}: plain D={base[0]} L={base[1]:.3f} | star same D={same[0]} L={same[1]:.3f} ({100*(1-same[1]/base[1]):.1f}%) | star best tau D={best[0][0]} L={best[0][1]:.3f} ({100*(1-best[0][1]/base[1]):.1f}%) {best[1]}",flush=True)
