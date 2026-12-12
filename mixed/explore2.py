import random, sys
from explore import stats, std, rand_basis, PRISM, rank
# truncated tetrahedron cell, nodes (i,j) i!=j in 0..3: triangle (i,j)-(i,k), cross (i,j)-(j,i)
P=[(i,j) for i in range(4) for j in range(4) if i!=j]; ix={p:k for k,p in enumerate(P)}
TT={ix[(i,j)]:[ix[(i,k)] for k in range(4) if k not in (i,j)]+[ix[(j,i)]] for (i,j) in P}
def search(cell, m, tries, rng):
    n=len(cell); best=None
    for t in range(tries):
        bs=[std(m)]+[rand_basis(m,rng) for _ in range(n-1)]
        s=stats(cell,bs,m)
        if best is None or s<best[0]: best=(s,bs)
    return best
rng=random.Random(2)
print("truncated tetrahedron cell (12 nodes, degree m+3 = log2N-0.585)")
for m in range(1,8):
    base=stats(TT,[std(m)]*12,m); b=search(TT,m,200 if m<=5 else 60,rng)
    print(f"m={m} N={12<<m:5d} deg={m+3} uncrossed-HTC D={base[0]} L={base[1]:.3f} | mixed D={b[0][0]} L={b[0][1]:.3f} ({100*(1-b[0][1]/base[1]):.1f}% lower)",flush=True)
