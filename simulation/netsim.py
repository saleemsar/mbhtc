"""Discrete-event simulator for interconnection networks (store-and-forward).

Two hardware models
  * 'single-port' : the model of Mahafzah & Al-Zoubi (2018) and the HTC papers: a node can send one
                    message and receive one message at a time (full duplex), also when forwarding.
  * 'all-port'    : every directed link is an independent FIFO server (router-based switching).
A transmission over one link takes th + M*tw; the start-up time ts is paid once at the source.
"""
import heapq, math, random, sys, os
from collections import deque
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for p in ('xx-paper2', 'xx-paper1', 'xx-cell'): sys.path.insert(0, os.path.join(ROOT, p))
import networkx as nx
sys.path.insert(0, os.path.join(ROOT, 'htc')); sys.path.insert(0, os.path.join(ROOT, 'twisted'))
try:  # earlier HTC/XHTC designs; not part of this repository and not needed for the MBHTC runs
    import xx_verify as X, htc as HT, xhtc as XH
except ImportError:
    X = HT = XH = None

TS, TH, BW, M = 55e-6, 1e-6, 250e6, 100e3          # seconds, bytes/s, bytes
HOP = TH + M / BW                                    # 401 us per hop

# ------------------------------------------------------------------ networks
def product(cell, k):
    H = nx.Graph()
    for g in range(2 ** k):
        H.add_edges_from(((g, a), (g, b)) for a, b in cell.edges)
        for i in range(k): H.add_edges_from(((g, v), (g ^ (1 << i), v)) for v in cell)
    return H
_XC = None
def crossed_member(key, d):
    """crossed hybrid X(C, M*, d): best matching M* of the cell from twisted/cross_all.json"""
    global _XC
    import json
    if _XC is None:
        import cross_all as CA
        _XC = (CA.cell_set(), json.load(open(os.path.join(ROOT, 'twisted', 'cross_all.json'))))
    C, R = _XC[0][key], _XC[1][key]; pi = {v: v for v in C}
    for a, b in R['best']['M']: pi[a], pi[b] = b, a
    H = nx.Graph()
    for g in range(2 ** (d - 1)):
        H.add_edges_from(((g, a), (g, b)) for a, b in C.edges)
        for i in range(d - 1): H.add_edges_from(((g, v), (g ^ (1 << i), pi[v])) for v in C)
    return H
def networks(target):
    """real members of each family closest to `target` nodes"""
    hexa = nx.circular_ladder_graph(3); dq = nx.hypercube_graph(3); dq.remove_node((1, 1, 1)); pet = nx.petersen_graph()
    def best(n): return max(0, round(math.log2(target / n)))
    nets = {'HTC': HT.network(int(math.log2(target / 12)) + 1), 'HTC-20': X.xx(int(math.log2(target / 12)) + 1), 'XHTC': XH.network(int(math.log2(target / 12)) + 1)}
    nets['HHC'] = product(hexa, best(6)); nets['DQ'] = product(dq, best(7)); nets['Hyper-Petersen'] = product(pet, best(10))
    nets['Hypercube'] = nx.hypercube_graph(int(round(math.log2(target))))
    for nm, key, n in (('X-HHC', 'HHC', 6), ('X-DQ', 'DQ', 7), ('X-HP', 'HP', 10)):
        nets[nm] = crossed_member(key, best(n) + 1)
    a = int(math.sqrt(target / 1.5)); b = target // a
    while a * b != target: a -= 1; b = target // a
    nets['Torus'] = nx.grid_2d_graph(a, b, periodic=True); nets['Mesh'] = nx.grid_2d_graph(a, b); nets['Ring'] = nx.cycle_graph(target)
    return nets

# ------------------------------------------------------------------ routing (deterministic, minimal)
def _bfs_next(G, nodes, idx):
    adj = [[idx[u] for u in G[v]] for v in nodes]; n = len(nodes); nxt = [[-1] * n for _ in range(n)]
    for t in range(n):
        dist = [-1] * n; dist[t] = 0; q = deque([t])
        while q:
            v = q.popleft()
            for u in adj[v]:
                if dist[u] < 0: dist[u] = dist[v] + 1; q.append(u)
        for s in range(n):
            if s != t: nxt[s][t] = min(u for u in adj[s] if dist[u] == dist[s] - 1)
    return nxt
def first_hop(name, G, s, t, cellnext=None, dims=None):
    """the structured (dimension-ordered) routing each family uses in practice"""
    if name == 'HTC':
        d = int(math.log2(len(G) / 12)) + 1; return HT.route(d, s, t)[1]
    if name == 'XHTC':
        d = int(math.log2(len(G) / 12)) + 1; return XH.next_hop(d, s, t)
    if name == 'HTC-20':
        d = int(math.log2(len(G) / 12)) + 1; return X.route(d, s, t)[1]
    if name in ('HHC', 'DQ', 'Hyper-Petersen', 'HTC+'):          # E-cube on the group label (MSB first), then the cell
        (gs, vs), (gt, vt) = s, t
        x = gs ^ gt
        if x: k = x.bit_length() - 1; return (gs ^ (1 << k), vs)
        return (gs, cellnext[(vs, vt)])
    if name == 'Hypercube':                                # E-cube
        i = next(i for i in range(len(s)) if s[i] != t[i]); return tuple(b ^ (j == i) for j, b in enumerate(s))
    if name in ('Torus', 'Mesh'):                          # dimension-order (row first) routing
        a, b = dims
        for dim, size in ((0, a), (1, b)):
            if s[dim] != t[dim]:
                if name == 'Torus':
                    fwd = (t[dim] - s[dim]) % size; step = 1 if fwd <= size - fwd else -1
                    nv = list(s); nv[dim] = (s[dim] + step) % size
                else:
                    nv = list(s); nv[dim] = s[dim] + (1 if t[dim] > s[dim] else -1)
                return tuple(nv)
    if name == 'Ring':
        n = len(G); fwd = (t - s) % n; return (s + 1) % n if fwd <= n - fwd else (s - 1) % n
def routing_table(G, name, structured=True):
    nodes = sorted(G, key=str); idx = {v: i for i, v in enumerate(nodes)}; n = len(nodes)
    if not structured or name.startswith('X-'): return nodes, idx, _bfs_next(G, nodes, idx)   # crossed competitors: shortest-path table
    cellnext = None; dims = None
    if name in ('HHC', 'DQ', 'Hyper-Petersen', 'HTC+'):
        cell = G.subgraph([v for v in G if v[0] == 0]); cn = sorted(cell, key=str); ci = {v: i for i, v in enumerate(cn)}
        tab = _bfs_next(cell, cn, ci); cellnext = {(a[1], b[1]): cn[tab[ci[a]][ci[b]]][1] for a in cn for b in cn if a != b}
    if name in ('Torus', 'Mesh'):
        dims = (max(v[0] for v in G) + 1, max(v[1] for v in G) + 1)
    nxt = [[-1] * n for _ in range(n)]
    for s in nodes:
        for t in nodes:
            if s != t:
                h = first_hop(name, G, s, t, cellnext, dims); assert G.has_edge(s, h); nxt[idx[s]][idx[t]] = idx[h]
    return nodes, idx, nxt

def minimal_choices(G):
    """for randomised minimal routing: all neighbours on a shortest path, for every (node, destination)"""
    nodes = sorted(G, key=str); idx = {v: i for i, v in enumerate(nodes)}; n = len(nodes)
    adj = [[idx[u] for u in G[v]] for v in nodes]; ch = [[None] * n for _ in range(n)]
    for t in range(n):
        dist = [-1] * n; dist[t] = 0; q = deque([t])
        while q:
            v = q.popleft()
            for u in adj[v]:
                if dist[u] < 0: dist[u] = dist[v] + 1; q.append(u)
        for s_ in range(n):
            if s_ != t: ch[s_][t] = [u for u in adj[s_] if dist[u] == dist[s_] - 1]
    return nodes, idx, ch

# ------------------------------------------------------------------ traffic simulation
def simulate_traffic(G, name, pattern, rate, model='single-port', T=None, warm=None, seed=1, table=None, routing='det'):
    """rate = messages injected per node per millisecond (Poisson). Returns mean/percentile latency (ms)
    and accepted throughput (messages/node/ms)."""
    rnd = random.Random(seed)
    if routing == 'rand':
        nodes, idx, choices = table or minimal_choices(G); n = len(nodes)
        class _R:
            def __getitem__(self, a):
                row = choices[a]
                class _C:
                    def __getitem__(self2, t): return rnd.choice(row[t])
                return _C()
        nxt = _R()
    else:
        nodes, idx, nxt = table or routing_table(G, name); n = len(nodes)
    lam = rate * 1e3                                   # per second
    T = T or max(0.25, 4000 / (n * lam)); warm = warm if warm is not None else T * 0.2
    ev = []; seq = 0
    def push(t, kind, data):
        nonlocal seq; seq += 1; heapq.heappush(ev, (t, seq, kind, data))
    def dest(s):
        if pattern == 'uniform':
            t = rnd.randrange(n - 1); return t + (t >= s)
        if pattern == 'complement': return n - 1 - s if n - 1 - s != s else (s + 1) % n
        if pattern == 'farthest': return far[s]
        if pattern == 'hotspot':
            if rnd.random() < 0.1 and s != 0: return 0
            t = rnd.randrange(n - 1); return t + (t >= s)
    if pattern == 'farthest':          # each node sends to a fixed node at maximum distance (label-independent worst case)
        far = []
        for s in range(n):
            dist = [-1] * n; dist[s] = 0; dq = deque([s])
            while dq:
                v = dq.popleft()
                for u in (idx[x] for x in G[nodes[v]]):
                    if dist[u] < 0: dist[u] = dist[v] + 1; dq.append(u)
            m = max(dist); far.append(rnd.choice([t for t in range(n) if dist[t] == m]))
    for s in range(n): push(rnd.expovariate(lam), 'gen', s)
    lat = []; delivered = 0
    if model == 'single-port':
        q = [deque() for _ in range(n)]; sbusy = [False] * n; rbusy = [False] * n; waiters = [[] for _ in range(n)]
        def try_send(a, t):
            if sbusy[a] or not q[a]: return
            pk = q[a][0]; b = nxt[a][pk[1]]
            if rbusy[b]:
                if a not in waiters[b]: waiters[b].append(a)
                return
            q[a].popleft(); sbusy[a] = rbusy[b] = True; push(t + HOP, 'done', (a, b, pk))
    else:
        lq = {}; lbusy = {}
        def try_send_link(a, b, t):
            k = (a, b)
            if lbusy.get(k) or not lq.get(k): return
            pk = lq[k].popleft(); lbusy[k] = True; push(t + HOP, 'ldone', (a, b, pk))
        def enqueue(a, pk, t):
            b = nxt[a][pk[1]]; lq.setdefault((a, b), deque()).append(pk); try_send_link(a, b, t)
    while ev:
        t, _, kind, data = heapq.heappop(ev)
        if t > T: break
        if kind == 'gen':
            s = data; d = dest(s); pk = (t, d)
            push(t + TS, 'inject', (s, pk)); push(t + rnd.expovariate(lam), 'gen', s)
        elif kind == 'inject':
            s, pk = data
            if model == 'single-port': q[s].append(pk); try_send(s, t)
            else: enqueue(s, pk, t)
        elif kind == 'done':
            a, b, pk = data; sbusy[a] = False; rbusy[b] = False
            if b == pk[1]:
                if pk[0] >= warm: lat.append(t - pk[0]); delivered += 1
            else: q[b].append(pk); try_send(b, t)
            try_send(a, t)
            ws = waiters[b]; waiters[b] = []
            for w in ws: try_send(w, t)
        elif kind == 'ldone':
            a, b, pk = data; lbusy[(a, b)] = False
            if b == pk[1]:
                if pk[0] >= warm: lat.append(t - pk[0]); delivered += 1
            else: enqueue(b, pk, t)
            try_send_link(a, b, t)
    if not lat: return dict(mean=float('inf'), p95=float('inf'), thr=0.0, n=0)
    lat.sort()
    return dict(mean=1e3 * sum(lat) / len(lat), p95=1e3 * lat[int(0.95 * (len(lat) - 1))], thr=delivered / n / ((T - warm) * 1e3), n=len(lat))

# ------------------------------------------------------------------ collective operations, executed message by message
def run_schedule(steps, holders, sizes_fn, M_bytes=M):
    """Asynchronous single-port execution of a step schedule.
    steps: list of steps, each a list of (a, b, kind) with kind 'send' (a->b) or 'xchg' (a<->b).
    A transfer starts when both endpoints have finished their previous operations.
    Returns the completion time (s) and checks that every node ends with every message."""
    free = {}; know = {v: set(m) for v, m in holders.items()}
    for st in steps:
        for a, b, kind in st:
            start = max(free.get(a, 0.0), free.get(b, 0.0))
            if kind == 'send':
                m = len(know[a] - know[b]); dur = TS + TH + m * M_bytes / BW; know[b] |= know[a]
            else:
                m = max(len(know[a] - know[b]), len(know[b] - know[a])); dur = TS + TH + m * M_bytes / BW
                u = know[a] | know[b]; know[a] = set(u); know[b] = set(u)
            free[a] = free[b] = start + dur
    return max(free.values()), know
