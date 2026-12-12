"""Mixed-basis Hyper Tetra-Cell, m = 4 (N = 192): explicit rule, routing, broadcasting, all verified.
Cell: truncated tetrahedron, nodes (i,j) i!=j in {0,1,2,3}; triangle links (i,j)-(i,k); cross link (i,j)-(j,i).
Group label: 4 bits, bit c belongs to cluster c.  Node (i,j) with (i,j,k,l) even flips the bit sets
{j}, {i,j}, {j,k}, {0,1,2,3}-{j}."""
import itertools
from collections import deque
P=[(i,j) for i in range(4) for j in range(4) if i!=j]
def kl(i,j):
    k,l=[c for c in range(4) if c not in (i,j)]
    par=sum(a>b for a,b in itertools.combinations((i,j,k,l),2))%2
    return (k,l) if par==0 else (l,k)
def bits(s): return sum(1<<c for c in s)
def basis(i,j):
    k,l=kl(i,j); return [bits({j}), bits({i,j}), bits({j,k}), bits({i,k,l})]
LINKNAME=['{j}','{i,j}','{j,k}','all but j']
M=4; G=1<<M
def cell_nbrs(x):
    i,j=x; return [(i,k) for k in range(4) if k not in (i,j)]+[(j,i)]
def nbrs(v):
    g,x=v; return [(g,y) for y in cell_nbrs(x)]+[(g^b,x) for b in basis(*x)]
NODES=[(g,x) for g in range(G) for x in P]
def bfs(s):
    d={s:0}; par={s:None}; q=deque([s])
    while q:
        u=q.popleft()
        for w in nbrs(u):
            if w not in d: d[w]=d[u]+1; par[w]=u; q.append(w)
    return d,par
# ---- properties
assert all(len(set(nbrs(v)))==7 for v in NODES)
E={frozenset((v,w)) for v in NODES for w in nbrs(v)}
d0={x:bfs((0,x))[0] for x in P}
D=max(max(d.values()) for d in d0.values()); L=sum(sum(d.values()) for d in d0.values())/(12*(len(NODES)-1))
union=set(b for x in P for b in basis(*x))
# ---- two-column routing (coordinates in each basis by enumeration)
def coords(x):
    B=basis(*x); tab={}
    for c in range(G):
        u=0
        for k in range(M):
            if c>>k&1: u^=B[k]
        tab[u]=c
    return tab
CO={x:coords(x) for x in P}
dcell={x:{} for x in P}
for x in P:
    q=deque([x]); dcell[x][x]=0
    while q:
        u=q.popleft()
        for w in cell_nbrs(u):
            if w not in dcell[x]: dcell[x][w]=dcell[x][u]+1; q.append(w)
def cellpath(a,b):
    path=[a]
    while path[-1]!=b:
        path.append(min((w for w in cell_nbrs(path[-1])), key=lambda w: dcell[w][b]))
    return path
def route(s,t):
    """shortest path: cell to column x, flip u in basis B_x, cell to column y, flip rest in B_y, cell to target"""
    (g,a),(h,b)=s,t; delta=g^h; best=None
    for x in P:
        for y in P:
            for u in range(G):
                cost=dcell[a][x]+bin(CO[x][u]).count('1')+dcell[x][y]+bin(CO[y][u^delta]).count('1')+dcell[y][b]
                if best is None or cost<best[0]: best=(cost,x,y,u)
    cost,x,y,u=best; path=[]; g0=g
    for c in cellpath(a,x): path.append((g0,c))
    for k in range(M):
        if CO[x][u]>>k&1: g0^=basis(*x)[k]; path.append((g0,x))
    for c in cellpath(x,y)[1:]: path.append((g0,c))
    for k in range(M):
        if CO[y][u^delta]>>k&1: g0^=basis(*y)[k]; path.append((g0,y))
    for c in cellpath(y,b)[1:]: path.append((g0,c))
    return path
# ---- cell schedules by search over perfect matchings of the cell
cellE=[(a,b) for a in P for b in cell_nbrs(a) if a<b]
def matchings():
    out=[]
    def rec(left,cur):
        if not left: out.append(tuple(cur)); return
        a=left[0]
        for b in cell_nbrs(a):
            if b in left[1:]:
                rec([z for z in left if z not in (a,b)],cur+[(a,b)])
    rec(sorted(P),[]); return out
MATCH=matchings()
def cell_bcast(src):
    """4-step single-port broadcast inside the cell (any edges, not only perfect matchings)"""
    best=None
    def rec(inf,steps):
        nonlocal best
        if best: return
        if len(inf)==12: best=list(steps); return
        if len(steps)==4 or len(inf)*2**(4-len(steps))<12: return
        # choose for each informed node a distinct uninformed neighbour (max matching) - try greedy orders
        inf_l=sorted(inf); 
        def assign(k,used,st):
            if best: return
            if k==len(inf_l):
                if st: rec(inf|{b for _,b in st},steps+[st])
                return
            a=inf_l[k]
            for b in cell_nbrs(a):
                if b not in inf and b not in used: assign(k+1,used|{b},st+[(a,b)])
            if len(inf)+len(used) + (len(inf_l)-k-1) >= 12 or True: assign(k+1,used,st)
        assign(0,frozenset(),[])
    rec(frozenset([src]),[]); return best
def gossip(seq):
    K={v:{v} for v in P}; per=[]
    for m in seq:
        big=0
        for a,b in m: big=max(big,len(K[a]-K[b]),len(K[b]-K[a]))
        for a,b in m: u=K[a]|K[b]; K[a]=set(u); K[b]=set(u)
        per.append(big)
    return all(len(k)==12 for k in K.values()), per
def cell_a2a(T):
    best=None
    for seq in itertools.product(MATCH, repeat=T):
        ok,per=gossip(seq)
        if ok and (best is None or sum(per)<sum(best[1])): best=(seq,per)
    return best
if __name__=='__main__':
    print(f"N={len(NODES)} links={len(E)} degree=7  D={D} L={L:.3f}  distinct group-link targets from a group: {len(union)} of {G-1}")
    # routing check: every pair from (0,(0,1)) and all sources (translation-invariant) -> verify vs BFS
    bad=0
    for x in P:
        d,_=d0[x],None
        for t in NODES:
            if t==(0,x): continue
            p=route((0,x),t)
            assert p[0]==(0,x) and p[-1]==t and all(p[k+1] in nbrs(p[k]) for k in range(len(p)-1))
            bad+= len(p)-1!=d[t]
    print('two-column routing: non-shortest routes:', bad)
    print('perfect matchings of the cell:', len(MATCH))
    sb=cell_bcast((0,1)); print('cell one-to-all from (0,1) in', len(sb), 'steps:', sb)
    a5=cell_a2a(5); print('cell all-to-all, 5 steps, per-step data', a5[1] if a5 else None)
    a4=None
    for seq in itertools.product(MATCH, repeat=4):
        if gossip(seq)[0]: a4=seq; break
    print('cell all-to-all in 4 perfect-matching steps exists:', a4 is not None)
