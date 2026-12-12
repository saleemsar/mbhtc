"""Result figures, third edition: absolute values with MBHTC drawn as the emphasised series, direct value labels,
shaded 'MBHTC ahead' zones, and the stochastic simulated-against-calculated figure. Print width, overlap check."""
import json, math, sys, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import figcheck, mbhtc as MB
W = 5.15
BLUE, ORANGE, PURPLE, AQUA, GREY, LGREY, INK, INK2 = '#2a78d6', '#eb6834', '#7a5fc9', '#1baf7a', '#8d8c88', '#c8c7c3', '#0b0b0b', '#52514e'
TINT = '#e9f2fc'
plt.rcParams.update({'font.size': 8.2, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'axes.titlesize': 8.4, 'axes.labelsize': 8, 'xtick.labelsize': 7.2, 'ytick.labelsize': 7.2,
                     'legend.fontsize': 7.1, 'axes.edgecolor': '#bdbcb8', 'axes.linewidth': .6, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK2, 'grid.color': '#ecebe7', 'grid.linewidth': .6})
ONLY = set(sys.argv[1:]); ISSUES = {}
def want(n): return not ONLY or n in ONLY
def save(fig, name):
    ISSUES[name] = figcheck.check(fig, name); fig.savefig(f'figures_v2/{name}.pdf', bbox_inches='tight'); fig.savefig(f'figures_v2/{name}.png', dpi=200, bbox_inches='tight'); plt.close(fig)
COL = {'MBHTC': BLUE, 'HHC': ORANGE, 'Crossed cube': PURPLE, 'Hyper-Petersen': GREY, 'DQ': GREY, 'Hypercube': GREY}
MRK = {'MBHTC': 'o', 'HHC': 's', 'Crossed cube': 'D', 'Hyper-Petersen': '^', 'DQ': 'v', 'Hypercube': 'P'}
C = json.load(open('data/curves.json')); CM = json.load(open('data/comm.json')); S = json.load(open('data/sim.json')); Ns = sorted(int(n) for n in CM)
def Lat(net, N_=1536):
    rows = C[net]
    for r in rows:
        if r['N'] == N_: return r['L']
    xs = [math.log2(r['N']) for r in rows]; x = math.log2(N_)
    for a, b, ra, rb in zip(xs, xs[1:], rows, rows[1:]):
        if a <= x <= b: return ra['L'] + (x - a) / (b - a) * (rb['L'] - ra['L'])
def hbars(ax, names, vals, fmt, better, labels=True, xpad=1.22):
    """horizontal bars, one per network; MBHTC saturated, the others lighter; value at the bar end"""
    for i, (n, v) in enumerate(zip(names, vals)):
        ax.barh(i, v, height=0.68, color=COL[n], alpha=1.0 if n == 'MBHTC' else 0.5, zorder=2, lw=0)
        ax.text(v + max(vals) * 0.03, i, fmt(v), va='center', ha='left', fontsize=7.2, color=INK, weight='bold' if n == 'MBHTC' else 'normal')
    ax.set_ylim(len(names) - 0.45, -0.55); ax.set_xlim(0, max(vals) * xpad); ax.set_yticks(range(len(names)), names if labels else [''] * len(names))
    ax.tick_params(axis='y', length=0); ax.set_xticks([]); ax.spines['bottom'].set_visible(False)
    if labels: ax.get_yticklabels()[0].set_weight('bold'); ax.get_yticklabels()[0].set_color(BLUE)
# ================================================================== at a glance: six measures, absolute values
if want('res_glance'):
    nets = ['MBHTC', 'HHC', 'Crossed cube', 'Hypercube']; c = CM['1536']
    thr = lambda model: [next(s['thr'] for s in S if (s['size'], s['pattern'], s['model'], s['net']) == (384, 'uniform', model, n)) for n in nets]
    panels = [('(a) links per node', [c[n]['links'] / 1536 for n in nets], lambda v: f'{v:.2f}', 'low'),
              ('(b) diameter', [c[n]['o2o_steps'] for n in nets], lambda v: f'{v:.0f}' if abs(v - round(v)) < 1e-9 else f'{v:.1f}', 'low'),
              ('(c) average distance', [Lat(n) for n in nets], lambda v: f'{v:.2f}', 'low'),
              ('(d) worst latency (ms)', [1e3 * c[n]['o2o_lat'] for n in nets], lambda v: f'{v:.2f}', 'low'),
              ('(e) throughput, 1-port', thr('single-port'), lambda v: f'{v:.2f}', 'high'),
              ('(f) throughput, all-port', thr('all-port'), lambda v: f'{v:.2f}', 'high')]
    fig, axs = plt.subplots(2, 3, figsize=(W, 2.9))
    for k, (ax, (title, vals, fmt, better)) in enumerate(zip(axs.ravel(), panels)):
        hbars(ax, nets, vals, fmt, better, labels=(k % 3 == 0))
        ax.set_title(title, loc='left', fontsize=7.6, pad=11)
        ax.text(0, 1.02, 'lower is better' if better == 'low' else 'higher is better', transform=ax.transAxes, fontsize=6.3, color=INK2, va='bottom', ha='left')
    fig.tight_layout(w_pad=0.9, h_pad=1.2); save(fig, 'res_glance')
# ================================================================== communication cost: saving by MBHTC against each network
if want('res_comm_ratio'):
    fig, axs = plt.subplots(2, 2, figsize=(W, 3.9)); axs = axs.ravel()
    panels = (('links', '(a) links'), ('o2o_lat', '(b) one-to-one latency, worst case'), ('o2a_lat', '(c) one-to-all latency'), ('a2a_lat', '(d) all-to-all latency'))
    others = ('Hypercube', 'DQ', 'Hyper-Petersen', 'Crossed cube', 'HHC')
    for ax, (k, t) in zip(axs, panels):
        ys_all = []
        for net in others:
            ys = [100 * (CM[str(n)][net][k] - CM[str(n)]['MBHTC'][k]) / CM[str(n)][net][k] for n in Ns]; ys_all += ys
            ax.plot(Ns, ys, color=COL[net], marker=MRK[net], ms=4, lw=1.5 if net in ('HHC', 'Crossed cube') else 1.0, mfc='white', mew=1.0, zorder=3)
        lo, hi = min(ys_all + [0]), max(ys_all + [0]); pad = 0.12 * (hi - lo); ax.set_ylim(lo - pad, hi + pad * 2.2)
        ax.axhspan(0, hi + pad * 2.2, color=TINT, zorder=0, lw=0); ax.axhline(0, color=BLUE, lw=1.8, zorder=2)
        ax.set_xscale('log', base=2); ax.set_xticks(Ns, [str(n) for n in Ns]); ax.minorticks_off(); ax.set_xlim(80, 1850)
        ax.set_title(t, loc='left'); ax.tick_params(axis='x', labelsize=6.8); ax.yaxis.set_major_formatter(lambda v, _: '0' if abs(v) < 1e-9 else (f'{v:+.0f}%' if abs(v - round(v)) < 1e-9 else f'{v:+.1f}%'))
    axs[0].text(0.985, 0.965, 'shaded: MBHTC lower', transform=axs[0].transAxes, ha='right', va='top', fontsize=6.8, color=BLUE)
    for ax in axs[2:]: ax.set_xlabel('network size $N$')
    for ax in axs[::2]: ax.set_ylabel('saving by MBHTC')
    hs = [Line2D([], [], color=BLUE, lw=1.8, label='MBHTC (0%)')] + [Line2D([], [], color=COL[n], marker=MRK[n], ms=4, mfc='white', lw=1.5 if n in ('HHC', 'Crossed cube') else 1.0, label='against ' + n) for n in others[::-1]]
    fig.legend(handles=hs, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.075), columnspacing=1.2)
    fig.tight_layout(h_pad=1.2, w_pad=1.0, rect=(0, 0.055, 1, 1)); save(fig, 'res_comm_ratio')
# ================================================================== saturation throughput: absolute values, small multiples
CASES = [(96, 'uniform'), (96, 'farthest'), (96, 'hotspot'), (384, 'uniform')]
if want('res_throughput'):
    nets = ['MBHTC', 'HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube']
    fig, axs = plt.subplots(2, 4, figsize=(W, 3.35))
    for r_, model in enumerate(('single-port', 'all-port')):
        for c_, (size, pat) in enumerate(CASES):
            ax = axs[r_, c_]; row = {s['net']: s['thr'] for s in S if (s['size'], s['pattern'], s['model']) == (size, pat, model)}
            vals = [row[n] for n in nets]; hbars(ax, nets, vals, lambda v: f'{v:.2f}', 'high', labels=(c_ == 0), xpad=1.42)
            ax.set_title(f'{pat}, $N$≈{size}', loc='left', fontsize=7.4)
        axs[r_, 0].text(-0.02, 1.2 if r_ == 0 else 1.2, f'({"a" if r_ == 0 else "b"}) {model} nodes: saturation throughput (msg/node/ms)', transform=axs[r_, 0].transAxes, fontsize=8.2, color=INK, ha='left', va='bottom')
    fig.subplots_adjust(left=0.2, right=0.995, top=0.88, bottom=0.02, wspace=0.12, hspace=0.62); save(fig, 'res_throughput')
# ================================================================== latency against load, lens on the low-load region
if want('res_latency_load'):
    order = ('Hypercube', 'DQ', 'Hyper-Petersen', 'Crossed cube', 'HHC', 'MBHTC')
    def draw(ax, net, pts, ms=3.8):
        big = net == 'MBHTC'
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=COL[net], marker=MRK[net], ms=ms + (0.8 if big else 0), lw=2.2 if big else (1.4 if net in ('HHC', 'Crossed cube') else 0.9),
                mfc=COL[net] if big else 'white', mew=1.0, zorder=5 if big else 2)
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.85))
    for ax, model, xmax in ((axs[0], 'single-port', 0.45), (axs[1], 'all-port', 3.9)):
        row = {s['net']: s for s in S if (s['size'], s['pattern'], s['model']) == (96, 'uniform', model)}
        for net in order: draw(ax, net, [p for p in row[net]['points'] if p[1] < 6.5])
        ax.set_ylim(1.0, 6.0); ax.set_xlim(0, xmax); ax.grid(axis='y')
        ax.set_title(f'({"a" if model == "single-port" else "b"}) {model} nodes', loc='left'); ax.set_xlabel('offered load (msg/node/ms)')
        lim = (0.0, 0.16, 1.15, 1.75) if model == 'single-port' else (0.0, 1.2, 1.15, 1.75)
        ins = ax.inset_axes([0.09, 0.5, 0.5, 0.46]); ins.set_xlim(*lim[:2]); ins.set_ylim(*lim[2:])
        for sp in ins.spines.values(): sp.set_visible(True); sp.set_color('#9a9996'); sp.set_linewidth(0.8)
        ins.tick_params(labelsize=5.8); ins.grid(True); ins.set_facecolor('#fbfbfa'); ax.indicate_inset_zoom(ins, edgecolor='#9a9996', alpha=0.9)
        for net in order: draw(ins, net, [p for p in row[net]['points'] if p[0] <= lim[1] * 1.05], ms=3.2)
    axs[0].set_ylabel('mean latency (ms)')
    hs = [Line2D([], [], color=COL[n], marker=MRK[n], ms=4.6 if n == 'MBHTC' else 3.8, lw=2.2 if n == 'MBHTC' else 1.2, mfc=COL[n] if n == 'MBHTC' else 'white', label=n) for n in order[::-1]]
    fig.legend(handles=hs, loc='lower center', ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.07), fontsize=6.9, handlelength=1.6, columnspacing=0.8)
    fig.tight_layout(w_pad=1.0, rect=(0, 0.07, 1, 1)); save(fig, 'res_latency_load')
# ================================================================== simulated against calculated (stochastic simulation)
if want('fig_sim_vs_calc'):
    O = json.load(open('o2o_check.json')); BAS = MB.load(); HOP, TS = 401e-6, 55e-6; J = json.load(open('data/jitter.json'))
    def queue(r):
        L = BAS[r['m']]['L']; lam = r['rate'] * 1e3; deg = r['m'] + 3
        rho = lam * L * HOP * (1 if r['model'] == 'single-port' else 1 / deg); Wt = (2 if r['model'] == 'single-port' else 1) * rho * HOP / (2 * (1 - rho))
        return 1e3 * (TS + L * (HOP + Wt))
    fig, axs = plt.subplots(2, 2, figsize=(W, 4.75)); SZ = ((3, BLUE), (4, ORANGE), (5, PURPLE))
    for p_, (a, model) in enumerate(zip(axs[0], ('single-port', 'all-port'))):
        for mm, col in SZ:
            rs = sorted([r for r in O if r['m'] == mm and r['model'] == model], key=lambda r: r['rate'])
            x = [r['rate'] for r in rs]; xs = np.linspace(min(x), max(x), 60); tm = dict(rs[0]); q = []
            for v in xs: tm['rate'] = v; q.append(queue(tm))
            a.plot(xs, q, color=col, lw=1.3); a.axhline(rs[0]['formula'], color=col, lw=0.8, ls=(0, (3, 2)), alpha=0.85)
            a.errorbar(x, [r['sim'] for r in rs], yerr=[r['ci95'] for r in rs], fmt='o', ms=3.8, mfc='white', mec=col, ecolor=col, mew=1.1, lw=0.8, capsize=1.5)
        a.grid(axis='y'); a.set_xlabel('offered load (msg/node/ms)'); a.set_title(f'({"a" if p_ == 0 else "b"}) one-to-one, {model} nodes', loc='left')
    axs[0, 0].set_ylabel('mean latency (ms)')
    axs[0, 0].legend(handles=[Line2D([], [], color=col, marker='o', mfc='white', ms=3.8, lw=1.3, label=f'$N$ = {12 << mm}') for mm, col in SZ], loc='upper left', frameon=False)
    axs[0, 1].legend(handles=[Line2D([], [], color=INK2, marker='o', mfc='white', ms=3.8, lw=0, label='simulated (10 seeds)'), Line2D([], [], color=INK2, lw=1.3, label='calculated, with waiting'),
                              Line2D([], [], color=INK2, lw=0.8, ls=(0, (3, 2)), label='calculated, no waiting')], loc='upper left', frameon=False, fontsize=6.8)
    # (c) one-to-all: calculated line, simulated means at three levels of timing variation
    ax = axs[1, 0]; NN = sorted({r['N'] for r in J}); calc = [1e3 * next(r for r in J if r['N'] == n)['o2a']['formula'] for n in NN]
    ax.plot(NN, calc, color=INK, lw=1.4, zorder=2)
    for a_, col, mk_, off in ((0.0, INK, 'o', 1.0), (0.10, BLUE, 's', 1.0), (0.20, ORANGE, '^', 1.0)):
        rs = [next(r for r in J if r['N'] == n and abs(r['jitter'] - a_) < 1e-9) for n in NN]
        ax.errorbar(NN, [1e3 * r['o2a']['mean'] for r in rs], yerr=[1e3 * r['o2a']['ci95'] for r in rs], fmt=mk_, ms=4.4 if a_ else 3.6, mfc='white' if a_ else INK, mec=col, ecolor=col, mew=1.2, lw=0.8, capsize=1.5, zorder=3)
    ax.set_xscale('log', base=2); ax.set_xticks(NN, [str(n) for n in NN]); ax.minorticks_off(); ax.set_xlim(80, 1850); ax.grid(axis='y')
    ax.set_xlabel('network size $N$'); ax.set_ylabel('completion time (ms)'); ax.set_title('(c) one-to-all broadcast', loc='left'); ax.set_ylim(1.6, 5.9)
    ax.legend(handles=[Line2D([], [], color=INK, lw=1.4, label='calculated'), Line2D([], [], color=INK, marker='o', ms=3.6, lw=0, label='simulated, no variation'),
                       Line2D([], [], color=BLUE, marker='s', mfc='white', ms=4.4, lw=0, label='simulated, ±10%'), Line2D([], [], color=ORANGE, marker='^', mfc='white', ms=4.4, lw=0, label='simulated, ±20%')],
              loc='lower right', frameon=False, fontsize=6.8)
    # (d) gap against the level of timing variation
    ax = axs[1, 1]; lv = sorted({r['jitter'] for r in J}); xp = [100 * a_ for a_ in lv]
    ax.fill_between(xp, 0, xp, color='#f1f0ec', zorder=0, lw=0); ax.plot(xp, xp, color=GREY, lw=0.9, ls=(0, (1, 1.5)), zorder=1)
    for key, col, mk_, lbl in (('a2a', ORANGE, '^', 'all-to-all'), ('o2a', BLUE, 's', 'one-to-all')):
        lo = [min(r[key]['gap_pct'] for r in J if abs(r['jitter'] - a_) < 1e-9) for a_ in lv]; hi = [max(r[key]['gap_pct'] for r in J if abs(r['jitter'] - a_) < 1e-9) for a_ in lv]
        ax.fill_between(xp, lo, hi, color=col, alpha=0.25, lw=0, zorder=2); ax.plot(xp, [(a_ + b_) / 2 for a_, b_ in zip(lo, hi)], color=col, marker=mk_, ms=4.4, mfc='white', mew=1.2, lw=1.5, zorder=3, label=lbl)
    ax.set_xticks(xp, [f'±{v:.0f}%' if v else '0' for v in xp]); ax.set_xlim(-0.8, 21); ax.set_ylim(-0.6, 21); ax.grid(axis='y'); ax.yaxis.set_major_formatter(lambda v, _: f'+{v:.0f}%' if v > 0 else '0')
    ax.set_xlabel('timing variation per transfer'); ax.set_ylabel('simulated above calculated'); ax.set_title('(d) broadcasts: gap', loc='left')
    ax.legend(handles=[Line2D([], [], color=GREY, lw=0.9, ls=(0, (1, 1.5)), label='upper bound'), Line2D([], [], color=ORANGE, marker='^', mfc='white', ms=4.4, lw=1.5, label='all-to-all'),
                       Line2D([], [], color=BLUE, marker='s', mfc='white', ms=4.4, lw=1.5, label='one-to-all')], loc='upper left', frameon=False, fontsize=6.8)
    fig.tight_layout(w_pad=1.0, h_pad=1.3); save(fig, 'fig_sim_vs_calc')
bad = {k: len(v) for k, v in ISSUES.items() if v}
print('layout issues:', bad if bad else 'none')
