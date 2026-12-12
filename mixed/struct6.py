"""Prism cell, Z6 symmetry: positions ordered along a 6-cycle automorphism rho of the prism;
B_{rho^k(0)} = M^k * std with M^6 = I  => (g,i)->(Mg,rho(i)) is an automorphism => vertex-transitive."""
import random
from explore import stats, std, PRISM, rank
# rho: (a,b)->(a+1,b+1) on Z3xZ2 ; prism node = a + 3b  (triangles 012 / 345, rungs a<->a+3)
def rho(i): a,b=i%3,i//3; return (a+1)%3+3*((b+1)%2)
order=[0]; 
while len(order)<6: order.append(rho(order[-1]))
def matmul(A,B,m): # matrices as list of column ints
    return [apply(A,c,m) for c in B]
def apply(A,v,m):
    r=0
    for k in range(m):
        if v>>k&1: r^=A[k]
    return r
def ident(m): return [1<<k for k in range(m)]
def power(A,k,m):
    R=ident(m)
    for _ in range(k): R=matmul(A,R,m)
    return R
def rand_inv(m,rng):
    while True:
        S=[rng.randrange(1,1<<m) for _ in range(m)]
        if rank(S,m)==m: return S
def inverse(S,m):
    # brute force via gaussian elimination on augmented
    rows=[(S[k],1<<k) for k in range(m)]  # columns as vectors; solve S X = I
    # build matrix rows: row r has bits of each column
    A=[[S[c]>>r&1 for c in range(m)]+[int(r==c) for c in range(m)] for r in range(m)]
    for col in range(m):
        p=next(r for r in range(col,m) if A[r][col]); A[col],A[p]=A[p],A[col]
        for r in range(m):
            if r!=col and A[r][col]: A[r]=[x^y for x,y in zip(A[r],A[col])]
    return [sum(A[r][m+c]<<r for r in range(m)) for c in range(m)]
BLOCKS={1:[[1]], 2:[[0b10,0b11]], 3:[[0b010,0b100,0b011]]}  # companion matrices: x+1 (order1 ->I), x^2+x+1 (order 3), (x+1)^... 
def comp(poly, k):  # companion matrix columns for monic poly of degree k (poly bits low..high excluding top)
    cols=[1<<(c+1) for c in range(k-1)]+[poly]
    return cols
def rand_order6(m,rng):
    # block diag of companion matrices of x^2+x+1 (order3), x^2+1 (order2, unipotent), x^4+x^2+1=(x^2+x+1)^2 (order 6), 1x1 identity
    while True:
        blocks=[]; left=m
        while left>0:
            ch=[k for k in (1,2,4) if k<=left]; k=rng.choice(ch)
            if k==1: blocks.append([1])
            elif k==2: blocks.append(comp(rng.choice([0b11,0b01]),2))
            else: blocks.append(comp(0b0101,4))
            left-=k
        R=[];off=0
        for b in blocks:
            for c in b: R.append(c<<off)
            off+=len(b)
        S=rand_inv(m,rng); M=matmul(matmul(S,R,m),inverse(S,m),m)
        if power(M,6,m)==ident(m) and M!=ident(m): return M
def bases_from(M,m):
    bs=[None]*6
    for k,pos in enumerate(order): bs[pos]=power(M,k,m)
    return bs
if __name__=='__main__':
    rng=random.Random(5)
    for m in range(2,9):
        hhc=stats(PRISM,[std(m)]*6,m); best=None
        for t in range(300 if m<=6 else 80):
            M=rand_order6(m,rng); s=stats(PRISM,bases_from(M,m),m)
            if best is None or s<best[0]: best=(s,M)
        print(f"m={m} N={6<<m} HHC D={hhc[0]} L={hhc[1]:.3f} | VT mixed D={best[0][0]} L={best[0][1]:.3f} ({100*(1-best[0][1]/hhc[1]):.1f}%) M={best[1]}",flush=True)
