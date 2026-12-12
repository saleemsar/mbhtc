"""Traffic simulation of MB-HHC (HHC's cell with mixed bases; same nodes and links as HHC) and of a random regular graph
with the size and degree of MBHTC, with the simulator, settings and seeds of sim_traffic.py."""
import json, sys, os, numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.join(HERE, '..', 'simulation'))
import mbhhc
import netsim as S, networkx as nx
CONF = [(96, p, m) for p in ('uniform', 'farthest', 'hotspot') for m in ('single-port', 'all-port')] + [(384, 'uniform', m) for m in ('single-port', 'all-port')]
RATES = {'single-port': list(np.round(np.geomspace(0.02, 1.6, 14), 4)), 'all-port': list(np.round(np.geomspace(0.05, 12.0, 15), 4))}
BH = {json.loads(l)['m']: json.loads(l) for l in open(os.path.join(HERE, 'mbhhc_results.jsonl'))}
def net(name, size):
    if name == 'MB-HHC':
        m = {96: 4, 384: 6}[size]; B = mbhhc.bases(m, BH[m]['C']); G = nx.Graph()
        for g in range(1 << m):
            for x in range(6):
                for y in mbhhc.PRISM[x]: G.add_edge((g, x), (g, y))
                for b in B[x]: G.add_edge((g, x), (g ^ b, mbhhc.BAR[x]))
        assert set(dict(G.degree()).values()) == {m + 3}
        return G
    return nx.random_regular_graph({96: 6, 384: 8}[size], size, seed=2026)
def job(a):
    size, name, pattern, model, routing = a
    G = net(name, size); tab = S.routing_table(G, name, structured=False) if routing == 'det' else S.minimal_choices(G); res = []
    for rate in RATES[model]:
        r = S.simulate_traffic(G, name, pattern, rate, model=model, table=tab, seed=7, routing=routing); res.append(dict(rate=float(rate), **r))
        if r['mean'] > 60 * res[0]['mean']: break
    return dict(size=size, net=name, pattern=pattern, model=model, routing=routing, N=G.number_of_nodes(), links=G.number_of_edges(), points=res)
if __name__ == '__main__':
    jobs = [(s, n, p, m, r) for s, p, m in CONF for n in ('MB-HHC', 'Random regular') for r in ('det', 'rand')]; out = []
    with Pool(4) as pool:
        for r in pool.imap_unordered(job, jobs):
            out.append(r); print(r['size'], r['net'], r['pattern'], r['model'], r['routing'], 'max thr %.3f' % max(p['thr'] for p in r['points']), flush=True)
            json.dump(out, open(os.path.join(HERE, 'traffic_extra.json'), 'w'), indent=1)
