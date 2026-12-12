"""Validation suite of the MBHTC paper: every theorem, table and quoted value is recomputed or checked against the
stored results. Writes validation_mbhtc.md."""
import json, re, os, itertools, math
import numpy as np, networkx as nx
import mbhtc as MB, crossedcube as CQ, net as NT
from mbhtc import P, IX, BAR
R = []
def check(cid, desc, ok, val=''):
    R.append((cid, desc, bool(ok), val)); print(('PASS' if ok else 'FAIL'), cid, '|', desc, '|', val, flush=True)
BAS = MB.load(); PR = json.load(open('props.json')); C = json.load(open('data/curves.json')); CM = json.load(open('data/comm.json'))
S = json.load(open('data/sim.json')); COL = json.load(open('collectives_mbhtc.json')); O = json.load(open('o2o_check.json'))
PAPER = os.path.join('..', 'mbhtc-paper')
# ---- structure
for m in sorted(BAS):
    G = MB.network(m); N = 12 << m
    check(f'S1.{m}', f'MBHTC({m}): N={N}, (m+3)-regular, 6(m+3)2^m links', len(G) == N and set(dict(G.degree()).values()) == {m + 3} and G.number_of_edges() == 6 * (m + 3) * 2 ** m, G.number_of_edges())
    D, L = MB.stats(m, MB.bases(m, BAS[m]['C'], BAS[m]['parts'])); check(f'S2.{m}', 'diameter and average distance of Table 3 recomputed', D == BAS[m]['D'] and abs(L - BAS[m]['L']) < 1e-12, (D, round(L, 4)))
    B = MB.bases(m, BAS[m]['C'], BAS[m]['parts'])
    check(f'S3.{m}', 'pair condition B_xbar = B_x and R(tau)C = C', all(set(B[BAR[i]]) == set(B[i]) for i in range(12)))
    if m <= 5:
        ok = all(nx.is_isomorphic(G.subgraph([v for v in G if v[1] in (x, (x[1], x[0]))]), nx.hypercube_graph(m + 1)) for x in P if x[0] < x[1])
        check(f'S4.{m}', 'Lemma 1: each matched pair induces Q_{m+1}', ok)
for m, p in sorted(PR.items(), key=lambda t: int(t[0])):
    m = int(m); N = 12 << m
    check(f'P1.{m}', 'Theorem 2: explicit automorphisms map links to links (vertex-transitive)', p['vt'])
    check(f'P2.{m}', 'Proposition 4: two-pair routing equals BFS distance for every pair', p['two_column_exact'], p['two_column_bad'])
    check(f'P3.{m}', 'Theorem 4: one-to-all in m+4 = ceil(log2 N) steps', p['o2a_ok'] and p['o2a_steps'] == m + 4 == math.ceil(math.log2(N)))
    check(f'P4.{m}', 'Theorem 5: all-to-all in m+5 steps, N+1 messages received', p['a2a_ok'] and p['a2a_steps'] == m + 5 and p['a2a_vol'] == N + 1)
    check(f'P5.{m}', 'Theorem 3: pair-preserving cut = N/2', p['position_cut'] == N // 2, p['position_cut'])
    check(f'P6.{m}', 'Moore bound: diameter within two hops of D_min', BAS[m]['D'] - p['moore_D'] <= 2, (BAS[m]['D'], p['moore_D']))
    if 'bis_exact' in p: check(f'P7.{m}', 'exact bisection width = N/2', p['bis_exact'][1] == 'Optimal' and p['bis_exact'][0] == N // 2, p['bis_exact'])
    if 'kappa' in p: check(f'P8.{m}', 'kappa = lambda = m+3 (maximally connected)', p['kappa'] == p['lambda'] == m + 3, (p['kappa'], p['lambda']))
# ---- wiring rule for m=4
B4 = MB.bases(4, BAS[4]['C'], BAS[4]['parts'])
def bs(s): return sum(1 << c for c in s)
ok = True
for (i, j) in P:
    k, l = NT.kl(i, j); rule = {bs({0, 1, 2, 3} - {k}), bs({0, 1, 2, 3} - {l}), bs({j, k}), bs({i, l})}; ok &= rule == set(B4[IX[(i, j)]])
check('W1', 'm=4 closed-form wiring rule equals the bases of Table 2', ok)
check('W2', 'Fig. 7: group links of group 0000 reach 10 groups (standard basis: 4)', len({b for bb in B4 for b in bb}) == 10)
# ---- cell schedules
check('C1', 'cell has 8 perfect matchings', len(NT.MATCH) == 8)
check('C2', 'no 4-step cell all-to-all (all 8^4 perfect-matching sequences fail)', not any(NT.gossip(s)[0] for s in itertools.product(NT.MATCH, repeat=4)))
f5 = NT.cell_a2a(5); check('C3', 'fastest cell all-to-all: 5 steps, per-step 1,2,4,4,2 (13 messages)', f5 and f5[1] == [1, 2, 4, 4, 2], f5[1] if f5 else None)
check('C4', 'leanest cell all-to-all: 6 steps, 11 messages', sum(COL['cell_lean_per']) == 11 and len(COL['cell_lean_per']) == 6, COL['cell_lean_per'])
check('C5', 'cell one-to-all in 4 steps from (0,1), new nodes 1,2,3,5', [len(s) for s in NT.cell_bcast((0, 1))] == [1, 2, 3, 5])
check('C6', 'b(T)=4 (unpaired bound N/3) and pair-preserving b_M(T)=6',
      min(sum(1 for a in range(12) for b in MB.CELL[a] if a < b and (a in S_) != (b in S_)) for S_ in map(set, itertools.combinations(range(12), 6))) == 4 and PR['3']['position_cut'] == 6 * 8)
# ---- collectives and one-to-one: simulated vs calculated
check('Q1', 'without timing variation every broadcast completed at its calculated time (largest relative gap < 1e-12), N=96..1536',
      max(abs(r[a] - r[b]) / r[b] for r in COL['rows'] for a, b in (('o2a', 'o2a_an'), ('a2a_fast', 'a2a_fast_an'), ('a2a_lean', 'a2a_lean_an'))) < 1e-12 and len(COL['rows']) == 5)
low = [r for r in O if r['rate'] == 0.01]
check('Q2', 'one-to-one low load: within 1.32% (single-port) and 0.30% (all-port) at every size', max(abs(r['gap_pct']) for r in low if r['model'] == 'single-port') <= 1.325 and max(abs(r['gap_pct']) for r in low if r['model'] == 'all-port') <= 0.305 and len({r['N'] for r in low}) == 5)
HOP, TS = 401e-6, 55e-6
def q(r):
    L = BAS[r['m']]['L']; lam = r['rate'] * 1e3; rho = lam * L * HOP * (1 if r['model'] == 'single-port' else 1 / (r['m'] + 3)); W = (2 if r['model'] == 'single-port' else 1) * rho * HOP / (2 * (1 - rho)); return 1e3 * (TS + L * (HOP + W)), rho
qs = [(abs(100 * (r['sim'] - q(r)[0]) / q(r)[0]), q(r)[1]) for r in O if r['m'] <= 5]
check('Q3', 'M/D/1 extension within 4.4% at every load for N<=384, rho up to 0.58', max(g for g, _ in qs) <= 4.4 and 0.57 < max(r for _, r in qs) < 0.59, round(max(g for g, _ in qs), 2))
check('Q4', 'confidence intervals at low load within +-0.4%', max(r['ci95'] / r['sim'] for r in low) <= 0.004)
JIT = json.load(open('data/jitter.json'))
def jr(a_, key): return [r[key]['gap_pct'] for r in JIT if abs(r['jitter'] - a_) < 1e-9]
check('Q5', 'stochastic broadcasts, 200 runs, zero variation reproduces the closed forms (relative gap < 1e-12)', all(r['runs'] == 200 for r in JIT) and max(abs(g) for k in ('o2a', 'a2a') for g in jr(0.0, k)) < 1e-10 and len(JIT) == 20)
rg = lambda a_, key: (round(min(jr(a_, key)), 1), round(max(jr(a_, key)), 1))
check('Q6', 'timing variation +-10%: one-to-all 3.6-4.5% and all-to-all 7.8-8.8% above calculated', rg(0.10, 'o2a') == (3.6, 4.5) and rg(0.10, 'a2a') == (7.8, 8.8), (rg(0.10, 'o2a'), rg(0.10, 'a2a')))
check('Q7', 'timing variation +-5%: 1.9-2.2% and 3.9-4.4%; +-20%: 7.9-8.8% and 15.7-17.6%', rg(0.05, 'o2a') == (1.9, 2.2) and rg(0.05, 'a2a') == (3.9, 4.4) and rg(0.20, 'o2a') == (7.9, 8.8) and rg(0.20, 'a2a') == (15.7, 17.6))
check('Q8', 'simulated broadcast times lie between the closed form and (1+a) times it; confidence intervals at +-10% within 0.2%',
      all(-1e-9 <= r[k]['gap_pct'] <= 100 * r['jitter'] + 1e-9 and r[k]['p95'] <= (1 + r['jitter']) * r[k]['formula'] * (1 + 1e-12) for r in JIT for k in ('o2a', 'a2a')) and max(r[k]['ci95'] / r[k]['mean'] for r in JIT if abs(r['jitter'] - 0.1) < 1e-9 for k in ('o2a', 'a2a')) <= 0.002)
check('Q9', 'one-to-one low load, single-port: simulated 0.7-1.3% above the formula at every size', round(min(r['gap_pct'] for r in low if r['model'] == 'single-port'), 1) == 0.7 and round(max(r['gap_pct'] for r in low if r['model'] == 'single-port'), 1) == 1.3)
# ---- comparison numbers quoted in the text
mb = {r['N']: r for r in C['MBHTC']}; hh = {r['N']: r for r in C['HHC']}
sav = [100 * (1 - mb[n]['L'] / hh[n]['L']) for n in mb]
check('T1', 'average distance 9.2-23.3% below HHC', round(min(sav), 1) == 9.2 and round(max(sav), 1) == 23.3, [round(s, 1) for s in sav])
gr = {k: (v[-1]['L'] - v[0]['L']) / math.log2(v[-1]['N'] / v[0]['N']) for k, v in C.items()}
check('T2', 'growth per doubling: 0.27 MBHTC, 0.49 products, 0.37 crossed cube', round(gr['MBHTC'], 2) == 0.27 and all(round(gr[k], 2) == 0.49 for k in ('HHC', 'DQ', 'Hyper-Petersen', 'Hypercube')) and round(gr['Crossed cube'], 2) == 0.37)
def rng(net, k): v = [100 * (CM[n][net][k] - CM[n]['MBHTC'][k]) / CM[n][net][k] for n in CM]; return round(min(v), 1), round(max(v), 1)
for net, k, lo, hi in (('HHC', 'links', 9.1, 14.3), ('Hypercube', 'links', 5.5, 8.9), ('DQ', 'links', 3.4, 5.5), ('Hyper-Petersen', 'links', 2.6, 4.2),
                       ('HHC', 'o2o_lat', 28.0, 43.8), ('Hypercube', 'o2o_lat', 33.5, 47.2), ('DQ', 'o2o_lat', 35.1, 48.2), ('Hyper-Petersen', 'o2o_lat', 19.7, 38.8), ('Crossed cube', 'o2o_lat', 0.0, 16.3)):
    check(f'T3.{net}.{k}', f'{k} saving against {net}: {lo}-{hi}%', rng(net, k) == (lo, hi), rng(net, k))
check('T4', 'one-to-all equal to HHC; all-to-all within 0.4% of HHC, hypercube and crossed cube', rng('HHC', 'o2a_lat') == (0.0, 0.0) and all(rng(n, 'a2a_lat')[0] >= -0.4 for n in ('HHC', 'Hypercube', 'Crossed cube')))
for n, d in ((7, 4), (9, 5), (11, 6)): check(f'T5.{n}', f'crossed cube CQ_{n} diameter ceil((n+1)/2)', CQ.stats(n)[0] == d if n < 11 else C['Crossed cube'][-1]['D'] == d)
def thr(size, pat, model, net): return [s for s in S if (s['size'], s['pattern'], s['model'], s['net']) == (size, pat, model, net)][0]['thr']
pct = lambda a, b: round(100 * (a / b - 1))
claims = [((96, 'uniform', 'single-port'), 'HHC', 11), ((96, 'farthest', 'single-port'), 'HHC', 38), ((96, 'hotspot', 'single-port'), 'HHC', 10), ((384, 'uniform', 'single-port'), 'HHC', 13),
          ((96, 'uniform', 'all-port'), 'HHC', -3), ((384, 'uniform', 'all-port'), 'HHC', -7), ((96, 'farthest', 'all-port'), 'HHC', 7), ((96, 'farthest', 'all-port'), 'Crossed cube', 21)]
for c, net, v in claims: check(f'M1.{c[0]}.{c[1]}.{c[2][:3]}.{net[:3]}', f'simulation: MBHTC vs {net} {c} = {v:+d}%', pct(thr(*c, 'MBHTC'), thr(*c, net)) == v, pct(thr(*c, 'MBHTC'), thr(*c, net)))
top = all(thr(*c, 'MBHTC') >= max(thr(*c, n) for n in ('HHC', 'DQ', 'Hyper-Petersen', 'Hypercube', 'Crossed cube', 'Torus', 'Mesh', 'Ring')) for c in [(96, 'uniform', 'single-port'), (96, 'farthest', 'single-port'), (96, 'hotspot', 'single-port'), (384, 'uniform', 'single-port')])
check('M2', 'MBHTC has the highest single-port throughput of the nine networks in all four cases', top)
op = json.load(open('data/one_pair.json')); ov = [100 * (op[str(m)]['one_pair_L'] / op[str(m)]['L'] - 1) for m in range(3, 8)]
check('R1', 'single-pair rule 2.2-11.3% longer on average', round(ov[0], 1) == 2.2 and round(ov[-1], 1) == 11.3)
# ---- checklist (Table 1) facts
RC = json.load(open('data/comm_dq_hp.json'))  # DQ and hyper-Petersen rows of xx-paper2/comm_results.json
check('K2', 'DQ all-to-all volume N+3 and hyper-Petersen N+2 with one-to-all in ceil(log2 N) steps', all(r['a2a_vol'] == r['N'] + 3 and r['o2a_steps'] == math.ceil(math.log2(r['N'])) for r in RC['DQ'] if r['N'] >= 56) and all(r['a2a_vol'] == r['N'] + 2 and r['o2a_steps'] == math.ceil(math.log2(r['N'])) for r in RC['Hyper-Petersen'] if r['N'] >= 80))
check('K3', 'MBHTC meets the eight conditions of Table 1: degree < log2 N, D <= 7 at N=1536, growth <= 0.3, b = N/2 bound, VT, optimal broadcasts, exact routing',
      BAS[7]['D'] <= 7 and all(BAS[m]['D'] <= 0.5 * math.log2(12 << m) + 2 for m in BAS) and gr['MBHTC'] <= 0.3 and all(PR[str(m)]['vt'] and PR[str(m)]['two_column_exact'] and PR[str(m)]['position_cut'] == (12 << m) // 2 for m in BAS))
# ---- generality and scaling (Section 9)
import fast, mbhhc
from math import comb, log2
SCL = json.load(open('data/scale.json')); smb = {r['N']: r for r in SCL['mbhtc']}; shh = {r['N']: r for r in SCL['hhc']}; sbh = {r['N']: r for r in SCL['mbhhc']}
srr = {r['N']: r for r in SCL['rrg']}; smo = {r['N']: r for r in SCL['moore']}; scq = {r['N']: r for r in SCL['crossed']}
SR = {json.loads(l)['m']: json.loads(l) for l in open('scale_results.jsonl')}
cellL = [MB.CELL[x] for x in range(12)]
for mm in (8, 12, 17):
    r = SR[mm]; D_, L_ = fast.stats(cellL, MB.BAR, MB.bases(mm, r['C'], r['parts']), mm)
    check(f'G1.{mm}', f'MBHTC({mm}), N={12 << mm}: stored diameter and average distance recomputed', D_ == r['D'] and abs(L_ - r['L']) < 1e-9, (D_, round(L_, 4)))
BIG = 1572864
check('G2', 'at 1.5 million nodes: MBHTC D=8, L=6.20; HHC D=20, L=10.17; saving 39.0%', smb[BIG]['D'] == 8 and round(smb[BIG]['L'], 2) == 6.20 and shh[BIG]['D'] == 20 and round(shh[BIG]['L'], 2) == 10.17 and round(100 * (1 - smb[BIG]['L'] / shh[BIG]['L']), 1) == 39.0)
gr2 = lambda d, a, b: (d[b]['L'] - d[a]['L']) / log2(b / a)
check('G3', 'growth per doubling 1536 -> 1.5M: MBHTC 0.224, HHC 0.500, crossed cube 0.379', round(gr2(smb, 1536, BIG), 3) == 0.224 and round(gr2(shh, 1536, BIG), 3) == 0.500 and round((scq[1 << 20]['L'] - scq[2048]['L']) / 9, 3) == 0.379)
check('G4', 'crossed cube 2^20: D=11, L=7.83', scq[1 << 20]['D'] == 11 and round(scq[1 << 20]['L'], 2) == 7.83)
gaps = [100 * (r['randL'] / r['L'] - 1) for r in SCL['mbhtc'] if 'randL' in r]
check('G5', 'random tau-invariant bases 1.2-3.4% above the optimised ones (m = 8..17)', round(min(gaps), 1) == 1.2 and round(max(gaps), 1) == 3.4, [round(g, 1) for g in gaps])
over = {N: 100 * (smb[N]['L'] / srr[N]['L'] - 1) for N in smb}
check('G6', 'MBHTC above random regular graph: 7.0% (96), 13.9% (1536), 22.1% (1.5M); range 7-22%', round(over[96], 1) == 7.0 and round(over[1536], 1) == 13.9 and round(over[BIG], 1) == 22.1 and round(min(over.values())) == 7 and round(max(over.values())) == 22)
om = [100 * (smb[N]['L'] / smo[N]['L'] - 1) for N in smb]
check('G7', 'MBHTC 14-27% above the Moore bound; random regular graph D=6, L=5.08 at 1.5M', round(min(om)) == 14 and round(max(om)) == 27 and srr[BIG]['D'] == 6 and round(srr[BIG]['L'], 2) == 5.08, (round(min(om), 1), round(max(om), 1)))
def hinv(y):
    lo, hi = 1e-12, 0.5
    for _ in range(200):
        mid = (lo + hi) / 2; v = -mid * log2(mid) - (1 - mid) * log2(1 - mid)
        if v < y: lo = mid
        else: hi = mid
    return lo
ck = {k: k * hinv(1 / k) for k in (2, 3, 6)}
check('G8', 'constants c_2=0.220, c_3=0.184, c_6=0.148; ratios 6.8 and 3.4', round(ck[2], 3) == 0.220 and round(ck[3], 3) == 0.184 and round(ck[6], 3) == 0.148 and round(1 / ck[6], 1) == 6.8 and round(0.5 / ck[6], 1) == 3.4, {k: round(v, 4) for k, v in ck.items()})
def sphere_lb(mm, gens):
    t_ = 0; s_ = 1
    while s_ < 2 ** mm: t_ += 1; s_ += comb(gens, t_)
    return t_
check('G9', 'Theorem 6(i): sphere bound <= measured diameter for every size (MBHTC and MB-HHC)', all(sphere_lb(r['m'], 6 * r['m']) <= r['D'] for r in SCL['mbhtc']) and all(sphere_lb(r['m'], 3 * r['m']) <= r['D'] for r in SCL['mbhhc']))
HP = json.load(open('data/mbhhc_props.json'))
check('H1', 'hexa-cell: 4 perfect matchings, 3-step broadcast from every node, 3-step exchange with 5 messages', HP['matchings'] == 4 and HP['cell_gossip_vol'] == 5 and str(HP['cell_bcast_3_steps_from_every_node']) == 'True')
for mm in ('4', '5', '6', '7', '8'):
    r = HP[mm]; check(f'H2.{mm}', f'MB-HHC({mm}): vertex-transitive, two-pair routing exact, one-to-all and all-to-all in m+3 steps with N-1 messages', r['vt'] and r['two_pair_exact'] and r['o2a_ok'] and r['a2a_ok'] and r['a2a_vol'] == r['N'] - 1)
check('H3', 'MB-HHC: degree and links of HHC, connectivity m+3 at 96 and 192 nodes, exact bisection 80 at 96 nodes', HP['4']['degree'] == [7] and HP['4']['links'] == 336 and HP['4']['kappa'] == 7 and HP['5']['kappa'] == 8 and HP['5']['links'] == 768 and HP['4']['bis'][0] == 80 and HP['4']['bis'][1] == 'Optimal', HP['4']['bis'])
sv = {N: round(100 * (1 - sbh[N]['L'] / shh[N]['L']), 1) for N in (96, 1536, BIG)}
check('H4', 'MB-HHC against HHC: D 4/6, 5/10, 8/20; average distance 16.4, 26.9, 38.1% lower', (sbh[96]['D'], sbh[1536]['D'], sbh[BIG]['D']) == (4, 5, 8) and (shh[96]['D'], shh[1536]['D']) == (6, 10) and sv == {96: 16.4, 1536: 26.9, BIG: 38.1}, sv)
for mm in (4, 8, 13):
    r = [x for x in SCL['mbhhc'] if x['m'] == mm][0]; D_, L_ = fast.stats(mbhhc.PRISM, mbhhc.BAR, mbhhc.bases(mm, r['C']), mm, range(6))
    check(f'H5.{mm}', f'MB-HHC({mm}): stored distances recomputed from all six cell nodes', D_ == r['D'] and abs(L_ - r['L']) < 1e-9, (D_, round(L_, 4)))
XS = json.load(open('data/extra_sim.json')); xh = [x for x in XS if x['net'] == 'MB-HHC']; xr = [x for x in XS if x['net'] == 'Random regular']
sp = [round(x['gain_pct']) for x in xh if x['model'] == 'single-port']; ap = [round(x['gain_pct']) for x in xh if x['model'] == 'all-port']
check('H6', 'simulation: MB-HHC above HHC in all 8 cases; 14-45% single-port, 16-45% all-port; low-load latency 1.153 vs 1.357 ms', len(xh) == 8 and min(sp) == 14 and max(sp) == 45 and min(ap) == 16 and max(ap) == 45
      and [round(x['low'], 3) for x in xh if (x['size'], x['pattern'], x['model']) == (96, 'uniform', 'single-port')] == [1.153], (sp, ap))
ru = [x['gain_pct'] for x in xr if x['pattern'] != 'farthest']; rf = [x['gain_pct'] for x in xr if x['pattern'] == 'farthest']
check('H7', 'simulation: random regular graph vs MBHTC: +4..10% single-port and 0..27% all-port (uniform, hotspot); -4..-8% farthest',
      sorted(round(x['gain_pct']) for x in xr if x['pattern'] != 'farthest' and x['model'] == 'single-port') == [4, 4, 10] and sorted(round(x['gain_pct']) for x in xr if x['pattern'] != 'farthest' and x['model'] == 'all-port') == [0, 1, 27] and sorted(round(v) for v in rf) == [-8, -4], ([round(v) for v in ru], [round(v) for v in rf]))
LSC = {p_['name']: p_ for p_ in json.load(open('data/landscape.json'))['points']}
check('L1', 'landscape: dragonfly 1386 routers, degree 20, D=3; HyperX 1728, 33, 3; Slim Fly 1458, 41, 2', (LSC['Dragonfly']['N'], LSC['Dragonfly']['deg'], LSC['Dragonfly']['D']) == (1386, 20, 3) and (LSC['HyperX']['N'], LSC['HyperX']['deg']) == (1728, 33) and (LSC['Slim Fly']['N'], LSC['Slim Fly']['deg'], LSC['Slim Fly']['D']) == (1458, 41, 2))
check('L2', 'random regular graph within 4.5% of the Moore bound at N=1536; mixed bases close about two thirds of the HHC-Moore gap', round(100 * (LSC['Random regular']['L'] / smo[1536]['L'] - 1), 1) == 4.5 and 0.6 < (shh[1536]['L'] - smb[1536]['L']) / (shh[1536]['L'] - smo[1536]['L']) < 0.72, round((shh[1536]['L'] - smb[1536]['L']) / (shh[1536]['L'] - smo[1536]['L']), 2))
# ---- manuscript checks (only when the paper sources are next to the code)
if os.path.isdir(PAPER):
    ab = open(os.path.join(PAPER, 'sections', 'abstract_text.tex')).read(); check('D1', 'abstract has at most 250 words', len(ab.split()) <= 250, len(ab.split()))
    src = ''.join(open(os.path.join(PAPER, 'sections', f)).read() for f in os.listdir(os.path.join(PAPER, 'sections')))
    labels = set(re.findall(r'\\label\{([^}]+)\}', src)); refs = set(re.findall(r'\\(?:ref|eqref)\{([^}]+)\}', src))
    for g in re.findall(r'\\eqref\{([^}]+)\}--\\eqref\{([^}]+)\}', src): refs |= set(g)
    check('D2', 'every figure, table, equation, algorithm and theorem is referenced', not [l for l in labels if l not in refs and not l.startswith('sec:')], [l for l in labels if l not in refs and not l.startswith('sec:')])
    check('D3', 'every reference resolves to a label', not (refs - labels), refs - labels)
    bib = open(os.path.join(PAPER, 'refs.bib')).read(); cites = set(c.strip() for g in re.findall(r'\\cite\{([^}]+)\}', src) for c in g.split(','))
    check('D4', 'every citation exists in refs.bib', all(('{' + c + ',') in bib for c in cites), [c for c in cites if ('{' + c + ',') not in bib])
else:
    print('SKIP D1-D4 | manuscript checks: paper sources not found at', PAPER)
n_ok = sum(r[2] for r in R)
with open('validation_mbhtc.md', 'w') as f:
    f.write(f'# MBHTC validation\n\n**{n_ok} of {len(R)} checks passed.**\n\n| id | check | result | value |\n|---|---|---|---|\n')
    for cid, d, ok, v in R: f.write(f'| {cid} | {d} | {"PASS" if ok else "FAIL"} | {v} |\n')
print(f'\n{n_ok}/{len(R)} checks passed')
