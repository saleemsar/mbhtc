"""LaTeX tables of the MBHTC paper, generated from the data files (no number typed by hand)."""
import json, os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'mbhtc-paper'); os.makedirs(OUT, exist_ok=True)
BAS = {int(k): v for k, v in json.load(open('bases_paired.json')).items()}
def bits(v, m): return ''.join(str(v >> c & 1) for c in range(m))
# bases
L = [r'\begin{tabular}{rrl l}', r'\toprule', r'$m$ & $N$ & $R$ & $C_m$\\\midrule']
for m, e in sorted(BAS.items()):
    L.append(f"{m} & {12 << m} & {'+'.join(map(str, e['parts']))} & \\texttt{{{' '.join(bits(c, m) for c in e['C'])}}}\\\\")
L += [r'\bottomrule', r'\end{tabular}']; open(f'{OUT}/tab_bases.tex', 'w').write('\n'.join(L))
# properties
P = json.load(open('props.json')) if os.path.exists('props.json') else {}
L = [r'\begin{tabular}{rrrrrrrrr}', r'\toprule', r'$m$ & $N$ & degree & links & $D$ & $D_{\min}$ & $\bar L$ & $b$ & $\kappa=\lambda$\\\midrule']
for m, e in sorted(BAS.items()):
    p = P.get(str(m), {}); N = 12 << m
    bis = p.get('bis_exact'); b = (f"{bis[0]}" if bis and bis[1] == 'Optimal' else None)
    bcell = (f"{b} ($=N/2$)" if b and int(b) == N // 2 else b) if b else (f"$\\le{p['position_cut']}$, $\\ge{p['spectral_lb']:.0f}$" if p else '--')
    kap = str(p['kappa']) if 'kappa' in p and p.get('kappa') == p.get('lambda') else '--'
    L.append(f"{m} & {N} & {m + 3} & {N * (m + 3) // 2} & {e['D']} & {p.get('moore_D', '--')} & {e['L']:.3f} & {bcell} & {kap}\\\\")
L += [r'\bottomrule', r'\end{tabular}']; open(f'{OUT}/tab_props.tex', 'w').write('\n'.join(L))
# topology comparison
T = json.load(open('data/topo.json'))
L = [r'\begin{tabular}{l rrrrrl}', r'\toprule', r'Network & $N$ & links/node & degree & $D$ & $\bar L$ & $b$\\']
order = ['MBHTC', 'HHC', 'DQ', 'Hyper-Petersen', 'Hypercube', 'Crossed cube', 'Torus', 'Mesh', 'Ring']
for t in (96, 1536):
    L += [r'\midrule', r'\multicolumn{7}{l}{\emph{members nearest to $N=' + str(t) + r'$}}\\']
    for nm in order:
        r = [x for x in T if x['target'] == t and x['name'] == nm][0]
        cells = [str(r['N']), f"{r['lpn']:.2f}", str(r['deg']), str(r['D']), f"{r['L']:.2f}", '$' + r['bis'] + '$']
        if nm == 'MBHTC': L.append(r'\textbf{\MB} & ' + ' & '.join('\\textbf{' + c + '}' if '$' not in c else c for c in cells) + r'\\')
        else: L.append(nm + ' & ' + ' & '.join(cells) + r'\\')
L += [r'\bottomrule', r'\end{tabular}']; open(f'{OUT}/tab_topo.tex', 'w').write('\n'.join(L))
# MBHTC against torus, mesh and ring
CM = json.load(open('data/comm.json'))
L = [r'\begin{tabular}{l rrr rrr}', r'\toprule', r' & \multicolumn{3}{c}{steps} & \multicolumn{3}{c}{latency (ms)}\\', r'\cmidrule(lr){2-4}\cmidrule(lr){5-7}',
     r'Network & one-to-one & one-to-all & all-to-all & one-to-one & one-to-all & all-to-all\\']
for N in ('96', '1536'):
    L += [r'\midrule', r'\multicolumn{7}{l}{\emph{$N=' + N + r'$}}\\']
    for nm in ('MBHTC', 'Torus', 'Mesh', 'Ring'):
        r = CM[N][nm]; a2s = r['a2a_steps'] + (1 if nm == 'MBHTC' else 0)   # MBHTC: least-data schedule (m+6) is the one in Eq. (3) at M=100 KB
        cells = [f"{r['o2o_steps']:.0f}", f"{r['o2a_steps']:.0f}", f"{a2s:.0f}", f"{1e3*r['o2o_lat']:.3f}", f"{1e3*r['o2a_lat']:.3f}", f"{1e3*r['a2a_lat']:.2f}"]
        L.append((r'\textbf{\MB}' if nm == 'MBHTC' else nm) + ' & ' + ' & '.join(cells) + r'\\')
L += [r'\bottomrule', r'\end{tabular}']; open(f'{OUT}/tab_sparse.tex', 'w').write('\n'.join(L))
# ranges for the text
def rng(net, k, inv=False):
    v = [100 * (CM[n][net][k] - CM[n]['MBHTC'][k]) / CM[n][net][k] for n in sorted(CM, key=int)]
    return f"{min(v):.1f}..{max(v):.1f}"
for net in ('HHC', 'DQ', 'Hyper-Petersen', 'Hypercube', 'Crossed cube', 'Torus', 'Mesh', 'Ring'):
    print(f"{net:15s} links {rng(net,'links')}  o2o {rng(net,'o2o_lat')}  o2a {rng(net,'o2a_lat')}  a2a {rng(net,'a2a_lat')}  steps o2o {rng(net,'o2o_steps')} o2a {rng(net,'o2a_steps')} a2a {rng(net,'a2a_steps')}")
# wiring rule of MBHTC(4) as a table
import mbhtc as MB
B4 = MB.bases(4, BAS[4]['C'], BAS[4]['parts'])
def bset(b): return '\\{' + ','.join(str(c) for c in range(4) if b >> c & 1) + '\\}'
L = [r'\begin{tabular}{l llll}', r'\toprule', r'Pair & all bits but $k$ & all bits but $l$ & $\{j,k\}$ & $\{i,l\}$\\\midrule']
for x in [x for x in MB.P if x[0] < x[1]]:
    i, j = x; L.append(f"$({i},{j})$, $({j},{i})$ & " + ' & '.join(f'${bset(b)}$' for b in B4[MB.IX[x]]) + r'\\')
L += [r'\bottomrule', r'\end{tabular}']; open(f'{OUT}/tab_rule.tex', 'w').write('\n'.join(L))
# large-scale table
SCL = json.load(open('data/scale.json'))
def at(rows, N): return [r for r in rows if r['N'] == N][0]
L = [r'\begin{tabular}{r rr rr rr rr rr}', r'\toprule',
     r' & \multicolumn{2}{c}{\MB} & \multicolumn{2}{c}{MB-HHC} & \multicolumn{2}{c}{HHC} & \multicolumn{2}{c}{random regular} & \multicolumn{2}{c}{Moore bound}\\',
     r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(lr){10-11}', r'$N$ & $D$ & $\bar L$ & $D$ & $\bar L$ & $D$ & $\bar L$ & $D$ & $\bar L$ & $D$ & $\bar L$\\\midrule']
for N in (96, 1536, 12288, 98304, 786432, 1572864):
    a, b, h, r, mo = at(SCL['mbhtc'], N), at(SCL['mbhhc'], N), at(SCL['hhc'], N), at(SCL['rrg'], N), at(SCL['moore'], N)
    L.append(f"{N:,}".replace(',', r'\,') + f" & \\textbf{{{a['D']}}} & \\textbf{{{a['L']:.2f}}} & {b['D']} & {b['L']:.2f} & {h['D']} & {h['L']:.2f} & {r['D']} & {r['L']:.2f} & {mo['D']} & {mo['L']:.2f}\\\\")
L += [r'\bottomrule', r'\end{tabular}']; open(f'{OUT}/tab_scale.tex', 'w').write('\n'.join(L))
# ---- simulated against calculated times (stochastic broadcasts at +-10% timing variation per transfer)
import json as _j
_J = _j.load(open('data/jitter.json')); _O = _j.load(open('o2o_check.json'))
_low = {r['N']: r for r in _O if r['model'] == 'single-port' and r['rate'] == 0.01}
_Ns = sorted(_low); _R = {n: next(r for r in _J if r['N'] == n and abs(r['jitter'] - 0.10) < 1e-9) for n in _Ns}
_L = ['\\begin{tabular}{ll ' + 'r' * len(_Ns) + '}', '\\toprule', 'Operation & $N$ & ' + ' & '.join(str(n) for n in _Ns) + '\\\\\\midrule']
def _blk(name, sim, ci, calc, gap, f):
    return [name + ' & simulated & ' + ' & '.join(f.format(sim(n)) for n in _Ns) + '\\\\',
            ' & 95\\% interval & ' + ' & '.join('$\\pm$' + f.format(ci(n)) for n in _Ns) + '\\\\',
            ' & calculated & ' + ' & '.join(f.format(calc(n)) for n in _Ns) + '\\\\',
            ' & gap & ' + ' & '.join(f'$+${gap(n):.1f}\\%' for n in _Ns) + '\\\\']
_L += _blk('One-to-one, low load', lambda n: _low[n]['sim'], lambda n: _low[n]['ci95'], lambda n: _low[n]['formula'], lambda n: _low[n]['gap_pct'], '{:.3f}') + ['\\midrule']
_L += _blk('One-to-all, $\\pm10\\%$', lambda n: 1e3 * _R[n]['o2a']['mean'], lambda n: 1e3 * _R[n]['o2a']['ci95'], lambda n: 1e3 * _R[n]['o2a']['formula'], lambda n: _R[n]['o2a']['gap_pct'], '{:.3f}') + ['\\midrule']
_L += _blk('All-to-all, $\\pm10\\%$', lambda n: 1e3 * _R[n]['a2a']['mean'], lambda n: 1e3 * _R[n]['a2a']['ci95'], lambda n: 1e3 * _R[n]['a2a']['formula'], lambda n: _R[n]['a2a']['gap_pct'], '{:.2f}')
_L += ['\\bottomrule', '\\end{tabular}']
open(f'{OUT}/tab_simcalc.tex', 'w').write('\n'.join(_L))
