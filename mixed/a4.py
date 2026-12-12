"""Vertex-transitive mixed-basis networks on the truncated tetrahedron cell.
Cell node x=(i,j) <-> h in A4 with h(0)=i, h(1)=j (A4 acts regularly on ordered pairs).
Group links of node h: basis B_h = R(h) C, R a GF(2) representation of A4, C a basis.
(g,x) -> (R(k)g, k.x) is an automorphism for every k in A4; with translations => vertex-transitive."""
import itertools, random, sys, json
from explore import stats, std, rank
from explore2 import TT, P
A4=[p for p in itertools.permutations(range(4)) if sum(p[a]>p[b] for a in range(4) for b in range(a+1,4))%2==0]
node_of={p:P.index((p[0],p[1])) for p in A4}
def apply_mat(cols,v):
    r=0;k=0
    while v:
        if v&1: r^=cols[k]
        v>>=1;k+=1
    return r
def rep3(p):   # even-weight words of 4 bits, coordinates bits 0..2 (bit3 = parity)
    def full(w): return w | ((bin(w).count('1')&1)<<3)
    def perm(w): return sum(((w>>a)&1)<<p[a] for a in range(4))
    return [perm(full(1<<k))&0b111 for k in range(3)]
def rep4(p): return [1<<p[k] for k in range(4)]
def z3(p):     # A4 -> Z3 : V4 kernel; class by image of the 3-cycle structure
    # map via action on the 3 pairings {01|23},{02|13},{03|12}
    pairings=[frozenset([frozenset([0,1]),frozenset([2,3])]),frozenset([frozenset([0,2]),frozenset([1,3])]),frozenset([frozenset([0,3]),frozenset([1,2])])]
    img=[pairings.index(frozenset(frozenset(p[x] for x in s) for s in q)) for q in pairings]
    return img
def rep2(p):   # Z3 acting on GF(4): find k with img = rotation^k
    img=z3(p); rots=[[0,1,2],[1,2,0],[2,0,1]]; k=rots.index(img)
    W=[0b01,0b10]; Mw=[0b10,0b11]  # multiplication by w: 1->w, w->w^2=w+1
    for _ in range(k): W=[apply_mat(Mw,c) for c in W]
    return W
def rep1(p): return [1]
REPS={1:rep1,2:rep2,3:rep3,4:rep4}
def dsum(parts,p):
    cols=[];off=0
    for d in parts:
        cols+=[c<<off for c in REPS[d](p)]; off+=d
    return cols
def bases(parts,C):
    out=[None]*12
    for p in A4:
        R=dsum(parts,p); out[node_of[p]]=[apply_mat(R,c) for c in C]
    return out
def partitions(m):
    def rec(left,maxd):
        if left==0: yield []; return
        for d in (4,3,2,1):
            if d<=left and d<=maxd: 
                for r in rec(left-d,d): yield [d]+r
    return list(rec(m,4))
def rand_basis(m,rng):
    while True:
        B=[rng.randrange(1,1<<m) for _ in range(m)]
        if rank(B,m)==m: return B
if __name__=='__main__':
    rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 7); res={}
    for m in range(2,8):
        base=stats(TT,[std(m)]*12,m); best=None
        tries=150 if m<=5 else 40
        for parts in partitions(m):
            if parts.count(1)>1: continue
            for t in range(tries):
                C=rand_basis(m,rng); s=stats(TT,bases(parts,C),m)
                if best is None or s<best[0]: best=(s,parts,C)
        (D,L),parts,C=best; res[m]=dict(D=D,L=L,parts=parts,C=C,plainD=base[0],plainL=base[1])
        print(f"m={m} N={12<<m}: plain D={base[0]} L={base[1]:.3f} | VT A4 D={D} L={L:.3f} ({100*(1-L/base[1]):.1f}%) R={parts} C={C}",flush=True)
    json.dump(res,open('a4_best.json','w'),indent=1)
