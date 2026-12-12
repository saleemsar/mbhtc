import json, numpy as np
from collections import deque
from explore import stats
from explore2 import TT
from a4 import bases
best=json.load(open('a4_best.json'))
n=12
# cell distances
dc=np.zeros((n,n),int)
for s in range(n):
    d=[-1]*n; d[s]=0; q=deque([s])
    while q:
        u=q.popleft()
        for v in TT[u]:
            if d[v]<0: d[v]=d[u]+1; q.append(v)
    dc[s]=d
def true_dist(B,m):
    G=1<<m; out=np.zeros((n,G,n),int)   # out[x][delta][y]
    for s in range(n):
        dist=-np.ones(n*G,int); dist[s]=0; q=deque([s])
        while q:
            u=q.popleft(); g,i=divmod(u,n)
            for j in TT[i]:
                v=g*n+j
                if dist[v]<0: dist[v]=dist[u]+1; q.append(v)
            for b in B[i]:
                v=(g^b)*n+i
                if dist[v]<0: dist[v]=dist[u]+1; q.append(v)
        out[s]=dist.reshape(G,n)
    return out
for m in ('4','5','6','7'):
    r=best[m]; M=int(m); B=bases(r['parts'],r['C']); G=1<<M
    # W[i][u] = weight of u in basis B_i  (coordinates via enumeration of span)
    W=np.zeros((n,G),int)
    for i in range(n):
        for c in range(G):
            u=0
            for k in range(M):
                if c>>k&1: u^=B[i][k]
            W[i][u]=bin(c).count('1')
    T=true_dist(B,M)
    # one column: cost[x,delta,y] = min_i dc[x,i]+W[i,delta]+dc[i,y]
    one=np.min(dc[:,None,:,None]+W[None,:,:,None].transpose(0,2,1,3)*0 + 0, axis=1) if False else None
    one=np.full((n,G,n),10**6)
    for i in range(n):
        one=np.minimum(one, dc[:,i][:,None,None]+W[i][None,:,None]+dc[i,:][None,None,:])
    # two columns
    xor=np.arange(G)[:,None]^np.arange(G)[None,:]
    two=one.copy()
    for i in range(n):
        for j in range(n):
            if i==j: continue
            conv=np.min(W[i][:,None]+W[j][xor],axis=0)   # conv[delta]=min_u W_i[u]+W_j[u^delta]
            two=np.minimum(two, dc[:,i][:,None,None]+dc[i,j]+conv[None,:,None]+dc[j,:][None,None,:])
    mask=np.ones_like(T,bool); 
    for x in range(n): mask[x,0,x]=False
    Lt=T[mask].mean(); L1=one[mask].mean(); L2=two[mask].mean()
    print(f"m={m} N={12*G}: true D={T.max()} L={Lt:.3f} | 1-column D={one[mask].max()} L={L1:.3f} (+{100*(L1/Lt-1):.1f}%) | 2-column D={two[mask].max()} L={L2:.3f} (+{100*(L2/Lt-1):.2f}%) exact pairs {100*(two[mask]==T[mask]).mean():.1f}%",flush=True)
