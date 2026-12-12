"""One-to-one: simulated mean latency (uniform traffic, Poisson, randomised minimal routing) against the formula
t_s + Lbar (t_h + M t_w), at very low load and at increasing load; 10 seeds per point."""
import json, sys, os, math, statistics as st
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.join(HERE, '..', 'simulation'))
import mbhtc as MB
import netsim as S
BAS = MB.load(); RATES = {'single-port': [0.01, 0.05, 0.1, 0.2, 0.3], 'all-port': [0.01, 0.5, 1.0, 2.0, 3.0]}
if '--low' in sys.argv: RATES = {'single-port': [0.01], 'all-port': [0.01]}; sys.argv.remove('--low')
def job(a):
    m, model, rate = a; G = MB.network(m); rt = 'rand' if m <= 5 else 'det'; tab = S.minimal_choices(G) if rt == 'rand' else S.routing_table(G, 'MBHTC', structured=False); res = []
    for seed in range(1, 11):
        r = S.simulate_traffic(G, 'MBHTC', 'uniform', rate, model=model, table=tab, seed=seed, routing=rt); res.append(r['mean'])
    mu = st.mean(res); ci = 1.96 * st.stdev(res) / math.sqrt(len(res))
    formula = 1e3 * (S.TS + BAS[m]['L'] * S.HOP)
    return dict(m=m, N=12 << m, model=model, rate=rate, sim=mu, ci95=ci, formula=formula, gap_pct=100 * (mu - formula) / formula)
if __name__ == '__main__':
    ms = [int(x) for x in sys.argv[1:]] or sorted(BAS)
    jobs = [(m, model, r) for m in ms for model in RATES for r in RATES[model]]
    out = []
    with Pool(2) as p:
        for r in p.imap(job, jobs):
            out.append(r); print(f"N={r['N']} {r['model']:11s} load {r['rate']:<5} sim {r['sim']:.4f}±{r['ci95']:.4f} ms  formula {r['formula']:.4f} ms  gap {r['gap_pct']:+.2f}%", flush=True)
    old = json.load(open('o2o_check.json')) if os.path.exists('o2o_check.json') else []
    old = [o for o in old if o['m'] not in ms]
    json.dump(old + out, open('o2o_check.json', 'w'), indent=1)
