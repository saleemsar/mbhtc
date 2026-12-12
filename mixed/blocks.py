import random, json
from explore import stats, std, rank
from explore2 import TT
from a4 import bases, rand_basis
C4=[3,13,2,6]          # m=4 rule found by search
def blockdiag(Cs):
    out=[];off=0
    for C in Cs:
        k=max(c.bit_length() for c in C); k=max(k,len(C))
        out+= [c<<off for c in C]; off+=len(C)
    return out
rng=random.Random(3)
m=4; print('m=4 rule', stats(TT,bases([4],C4),4))
m=8
same=stats(TT,bases([4,4],blockdiag([C4,C4])),8); print('m=8 two equal blocks', same, flush=True)
best=None
for t in range(60):
    C2=rand_basis(4,rng); s=stats(TT,bases([4,4],blockdiag([C4,C2])),8)
    if best is None or s<best[0]: best=(s,C2)
print('m=8 block2 searched', best, flush=True)
bestg=None
for t in range(60):
    C=rand_basis(8,rng); s=stats(TT,bases([4,4],C),8)
    if bestg is None or s<bestg[0]: bestg=(s,C)
print('m=8 general C', bestg, flush=True)
print('m=8 plain', stats(TT,[std(8)]*12,8))
