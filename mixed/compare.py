"""Comparison data for the MBHTC paper: topology (measured on generated graphs), distance curves, the
communication model of the first study (closed forms at equal N), and the simulation summary."""
import os, sys, json, math
import numpy as np, networkx as nx
from scipy.sparse.csgraph import shortest_path
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
import mbhtc as MB, crossedcube as CQ
TS, TH, TWM = 55e-6, 1e-6, 400e-6; HOP = TH + TWM
BAS = MB.load()
def product(cell, k):
    H = nx.Graph()
    for g in range(2 ** k):
        H.add_edges_from(((g, a), (g, b)) for a, b in cell.edges)
        for i in range(k): H.add_edges_from(((g, v), (g ^ (1 << i), v)) for v in cell)
    return H
hexa = nx.circular_ladder_graph(3); dq = nx.hypercube_graph(3); dq.remove_node((1, 1, 1)); pet = nx.petersen_graph()
def cqg(n):
    A = CQ.adj(n); G = nx.Graph(); G.add_edges_from((u, v) for u in range(1 << n) for v in A[u]); return G
def stats(G):
    A = nx.to_scipy_sparse_array(G); D = shortest_path(A, unweighted=True, directed=False); N = len(G)
    return dict(N=N, links=G.number_of_edges(), lpn=G.number_of_edges() / N, deg=max(d for _, d in G.degree()), D=int(D.max()), L=float(D.sum() / (N * (N - 1))))
# ---------------- distance curves (graphs up to ~2048 nodes)
curves = {'MBHTC': [], 'HHC': [], 'DQ': [], 'Hyper-Petersen': [], 'Hypercube': [], 'Crossed cube': []}
for m in range(3, 8):
    e = BAS[m]; curves['MBHTC'].append(dict(N=12 << m, links=(12 << m) * (m + 3) // 2, deg=m + 3, D=e['D'], L=e['L']))
for k in range(4, 9): curves['HHC'].append(stats(product(hexa, k)))
for k in range(4, 9): curves['DQ'].append(stats(product(dq, k)))
for k in range(3, 8): curves['Hyper-Petersen'].append(stats(product(pet, k)))
for n in range(7, 12): curves['Hypercube'].append(stats(nx.hypercube_graph(n)))
for n in range(7, 12):
    D, L = CQ.stats(n); N = 1 << n; curves['Crossed cube'].append(dict(N=N, links=N * n // 2, deg=n, D=D, L=L))
for k, v in curves.items(): print(k, [(r['N'], r['D'], round(r['L'], 3)) for r in v], flush=True)
json.dump(curves, open('data/curves.json', 'w'), indent=1)
# ---------------- topology table at the members nearest to 96 and 1536 nodes
T = json.load(open(os.path.join(ROOT, 'twisted', 'topo_cmp.json'))); rows = []
for t in (96, 1536):
    m = {96: 3, 1536: 7}[t]; e = BAS[m]; N = 12 << m
    rows.append(dict(target=t, name='MBHTC', N=N, lpn=(m + 3) / 2, deg=m + 3, D=e['D'], L=e['L'], bis='N/2'))
    for r in T:
        if r['target'] == t and r['name'] != '\\XX':
            rows.append(dict(target=t, name={'hyper-Petersen': 'Hyper-Petersen', 'hypercube': 'Hypercube', 'torus': 'Torus', 'mesh': 'Mesh', 'ring': 'Ring'}.get(r['name'], r['name']),
                             N=r['N'], lpn=r['lpn'], deg=r['deg'], D=r['D'], L=r['L'], bis=r['bis']))
    c = [x for x in curves['Crossed cube'] if x['N'] == {96: 128, 1536: 2048}[t]][0]
    rows.insert(5 + (0 if t == 96 else 0) + len([x for x in rows if x['target'] != t]), dict(target=t, name='Crossed cube', N=c['N'], lpn=c['links'] / c['N'], deg=c['deg'], D=c['D'], L=c['L'], bis='\\le N/2'))
json.dump(rows, open('data/topo.json', 'w'), indent=1)
# ---------------- communication model at equal N (first study's model and closed forms)
sys.path.insert(0, os.path.join(ROOT, 'xx-paper2')); cwd = os.getcwd(); os.chdir(os.path.join(ROOT, 'xx-paper2'))
import plots as PL
os.chdir(cwd)
def mb(m):
    N = 12 << m; e = BAS[m]
    lean = (m + 6) * (TS + TH) + (N - 1) * TWM; fast = (m + 5) * (TS + TH) + (N + 1) * TWM
    return dict(N=N, links=N * (m + 3) / 2, o2o_steps=e['D'], o2o_lat=TS + e['D'] * HOP, o2o_avg=TS + e['L'] * HOP,
                o2a_steps=m + 4, o2a_lat=(m + 4) * (TS + HOP), a2a_steps=m + 5, a2a_lat=min(lean, fast))
def cq(N):
    n = math.log2(N); d = math.ceil((n + 1) / 2)
    return dict(N=N, links=N * n / 2, o2o_steps=d, o2o_lat=TS + d * HOP, o2a_steps=n, o2a_lat=n * (TS + HOP), a2a_steps=n, a2a_lat=n * (TS + TH) + (N - 1) * TWM)
comm = {}
KEYS = ('links', 'o2o_steps', 'o2o_lat', 'o2a_steps', 'o2a_lat', 'a2a_steps', 'a2a_lat')
for m in range(3, 8):
    x = mb(m); N = x['N']; row = {'MBHTC': x}
    for c in ('HHC', 'DQ', 'Hyper-Petersen', 'Hypercube', 'Torus', 'Mesh', 'Ring'):
        row[c] = {k: PL.at(c, k, N)[0] for k in KEYS}; row[c]['interp'] = PL.at(c, 'links', N)[1]
    row['Crossed cube'] = cq(N); row['Crossed cube']['interp'] = True
    comm[N] = row
    print(N, {c: round(100 * (r['o2o_lat'] - x['o2o_lat']) / r['o2o_lat'], 1) for c, r in row.items()}, flush=True)
json.dump(comm, open('data/comm.json', 'w'), indent=1)
# ---------------- simulation summary: saturation throughput, best of deterministic and randomised minimal routing
old = {}
for f, rt in (('traffic.json', 'det'), ('traffic_rand.json', 'rand')):
    for r in json.load(open(os.path.join(ROOT, 'simulation', f))):
        if r['net'] in ('HHC', 'DQ', 'Hyper-Petersen', 'Hypercube', 'Torus', 'Mesh', 'Ring'): old.setdefault((r['size'], r['pattern'], r['model'], r['net']), []).append((rt, r))
for f in ('traffic_mbhtc.json', 'traffic_cq.json'):
    for r in json.load(open(f)): old.setdefault((r['size'], r['pattern'], r['model'], r['net']), []).append((r['routing'], r))
sim = []
for (size, pat, model, net), lst in sorted(old.items()):
    best = max(lst, key=lambda t: max(p['thr'] for p in t[1]['points']))
    r = best[1]; sim.append(dict(size=size, pattern=pat, model=model, net=net, N=r['N'], links=r['links'], routing=best[0], thr=max(p['thr'] for p in r['points']),
                                 low=r['points'][0]['mean'], points=[(p['rate'], p['mean'], p['thr']) for p in r['points']],
                                 other=[dict(routing=t[0], points=[(p['rate'], p['mean'], p['thr']) for p in t[1]['points']]) for t in lst]))
json.dump(sim, open('data/sim.json', 'w'), indent=1)
for s in sim:
    if s['size'] == 96 and s['pattern'] == 'uniform': print(s['model'], s['net'], s['N'], s['routing'], round(s['thr'], 3), round(s['low'], 3))
