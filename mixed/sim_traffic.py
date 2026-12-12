"""Latency and throughput under load for MBHTC and the crossed cube, with the simulator, settings and seeds of
the first study (simulation/netsim.py, simulation/traffic.py); the original networks are taken from that run."""
import json, sys, os, numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.join(HERE, '..', 'simulation'))
import mbhtc, crossedcube as CQ
import netsim as S, networkx as nx
CONF = [(96, p, m) for p in ('uniform', 'farthest', 'hotspot') for m in ('single-port', 'all-port')] + [(384, 'uniform', m) for m in ('single-port', 'all-port')]
RATES = {'single-port': list(np.round(np.geomspace(0.02, 1.6, 14), 4)), 'all-port': list(np.round(np.geomspace(0.05, 12.0, 15), 4))}
def net(name, size):
    if name == 'MBHTC': return mbhtc.network({96: 3, 384: 5}[size])
    n = {96: 7, 384: 9}[size]; A = CQ.adj(n); G = nx.Graph(); G.add_edges_from((u, v) for u in range(1 << n) for v in A[u]); return G
def job(args):
    size, name, pattern, model, routing = args
    G = net(name, size); tab = S.routing_table(G, name, structured=False) if routing == 'det' else S.minimal_choices(G); res = []
    for rate in RATES[model]:
        r = S.simulate_traffic(G, name, pattern, rate, model=model, table=tab, seed=7, routing=routing)
        res.append(dict(rate=float(rate), **r))
        if r['mean'] > 60 * res[0]['mean']: break
    return dict(size=size, net=name, pattern=pattern, model=model, routing=routing, N=G.number_of_nodes(), links=G.number_of_edges(), points=res)
if __name__ == '__main__':
    jobs = [(s, n, p, m, r) for s, p, m in CONF for n in ('MBHTC',) for r in ('det', 'rand')]
    out = []
    with Pool(2) as pool:
        for r in pool.imap_unordered(job, jobs):
            out.append(r); print(r['size'], r['net'], r['pattern'], r['model'], r['routing'], 'max thr %.3f' % max(p['thr'] for p in r['points']), flush=True)
            json.dump(out, open(os.path.join(HERE, 'traffic_mbhtc.json'), 'w'), indent=1)
