"""Mixed-basis hybrid networks: node (g,i), g in Z_2^m, i a cell node.
Cell links (g,i)-(g,i'); group links (g,i)-(g^b,i) for b in basis B_i of Z_2^m.
B_i = standard basis for all i gives HHC. Translation g -> g^h is an automorphism,
so BFS from (0,i) for every cell node i gives all distances."""
import random, itertools, sys
from collections import deque
PRISM = {0:[1,2,3],1:[0,2,4],2:[0,1,5],3:[0,4,5],4:[1,3,5],5:[2,3,4]}  # two triangles 012/345 + rungs (HHC cell)
def rank(vs, m):
    rows=list(vs); r=0
    for bit in range(m):
        piv=[k for k in range(r,len(rows)) if rows[k]>>bit&1]
        if not piv: continue
        rows[r],rows[piv[0]]=rows[piv[0]],rows[r]
        for k in range(len(rows)):
            if k!=r and rows[k]>>bit&1: rows[k]^=rows[r]
        r+=1
    return r
def stats(cell, bases, m):
    n=len(cell); G=1<<m; N=n*G; tot=0; D=0
    for s in range(n):
        dist=[-1]*N; dist[s]=0; q=deque([s])   # node id = g*n+i
        while q:
            u=q.popleft(); g,i=divmod(u,n); du=dist[u]+1
            for j in cell[i]:
                v=g*n+j
                if dist[v]<0: dist[v]=du; q.append(v)
            for b in bases[i]:
                v=(g^b)*n+i
                if dist[v]<0: dist[v]=du; q.append(v)
        D=max(D,max(dist)); tot+=sum(dist)
    return D, tot/(n*(N-1))
def std(m): return [1<<k for k in range(m)]
def rand_basis(m, rng):
    while True:
        B=[rng.randrange(1,1<<m) for _ in range(m)]
        if rank(B,m)==m: return B
if __name__=='__main__':
    rng=random.Random(1)
    for m in range(2,9):
        hhc=stats(PRISM,[std(m)]*6,m)
        best=None
        for t in range(400 if m<=6 else 120):
            bs=[std(m)]+[rand_basis(m,rng) for _ in range(5)]
            s=stats(PRISM,bs,m)
            if best is None or s<best[0]: best=(s,bs)
        print(f"m={m} N={6<<m:5d} deg={m+3}  HHC D={hhc[0]} L={hhc[1]:.3f} | mixed random best D={best[0][0]} L={best[0][1]:.3f} ({100*(1-best[0][1]/hhc[1]):.1f}% lower)", flush=True)
