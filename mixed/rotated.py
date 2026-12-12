import itertools
from explore import stats, std, PRISM, rank
from explore2 import TT
def rot(v,r,m): r%=m; return ((v<<r)|(v>>(m-r)))&((1<<m)-1)
def basesC(name,m):
    if name=='bidiag': return [1<<j|(1<<(j+1) if j+1<m else 0) for j in range(m)]          # e_j+e_{j+1}, last e_m
    if name=='prefix': return [(1<<(j+1))-1 for j in range(m)]                               # e_1+..+e_j
    if name=='pairs':  return [ (1<<j)|(1<<(j+1)) if j%2==0 and j+1<m else 1<<j for j in range(m)]  # e_{2t}+e_{2t+1} and e_{2t+1}
    if name=='std': return std(m)
def make(cell_n, C, m, step, mode):
    bs=[]
    for k in range(cell_n):
        if mode=='rot': bs.append([rot(v,k*step,m) for v in C])
        if mode=='alt': bs.append([rot(v,(k//2)*step,m) for v in (C if k%2 else std(m))])
    return [b if rank(b,m)==m else None for b in bs]
for cellname,cell in (('prism',PRISM),('trunc.tetra',TT)):
    n=len(cell)
    for m in (4,6,8) if n==6 else (3,5,7):
        base=stats(cell,[std(m)]*n,m); res=[]
        for C in ('bidiag','prefix','pairs'):
            for mode in ('rot','alt'):
                for step in range(1,m):
                    bs=make(n,basesC(C,m),m,step,mode)
                    if None in bs: continue
                    res.append((stats(cell,bs,m),C,mode,step))
        res.sort(); s,C,mode,step=res[0]
        print(f"{cellname} m={m} N={n<<m}: plain D={base[0]} L={base[1]:.3f} | best simple rule {C}/{mode}/step{step}: D={s[0]} L={s[1]:.3f} ({100*(1-s[1]/base[1]):.1f}%)",flush=True)
