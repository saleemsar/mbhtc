"""Figures for the generality and scaling section: distances up to 1.5 million nodes, the degree-distance landscape
near N = 1536 and the same-hardware comparison MB-HHC against HHC. Print width, automatic text-overlap check."""
import json, math, sys, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
import figcheck
W = 5.15
BLUE, ORANGE, PURPLE, AQUA, GREY, LGREY, INK, INK2 = '#2a78d6', '#eb6834', '#7a5fc9', '#1baf7a', '#8d8c88', '#c8c7c3', '#0b0b0b', '#52514e'
plt.rcParams.update({'font.size': 8.2, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'axes.titlesize': 8.4, 'axes.labelsize': 8, 'xtick.labelsize': 7.2, 'ytick.labelsize': 7.2,
                     'legend.fontsize': 7.1, 'axes.edgecolor': '#bdbcb8', 'axes.linewidth': .6, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK2, 'grid.color': '#ecebe7', 'grid.linewidth': .6})
ONLY = set(sys.argv[1:]); ISSUES = {}
def want(n): return not ONLY or n in ONLY
def save(fig, name):
    ISSUES[name] = figcheck.check(fig, name); fig.savefig(f'figures_v2/{name}.pdf', bbox_inches='tight'); fig.savefig(f'figures_v2/{name}.png', dpi=200, bbox_inches='tight'); plt.close(fig)
SC = json.load(open('data/scale.json'))
if want('res_distance'):
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.75))
    series = [('Hypercube', SC['hypercube'], GREY, 'P', 1.0, '-'), ('HHC', SC['hhc'], ORANGE, 's', 1.3, '-'), ('Crossed cube', SC['crossed'], PURPLE, 'D', 1.2, '-'),
              ('Random regular', SC['rrg'], INK2, None, 1.1, (0, (4, 2))), ('Moore bound', SC['moore'], LGREY, None, 1.4, (0, (1, 1.5))),
              ('MB-HHC', [dict(N=r['N'], D=r['D'], L=r['L']) for r in SC['mbhhc']], AQUA, 'o', 1.6, '-'), ('MBHTC', SC['mbhtc'], BLUE, 'o', 2.0, '-')]
    for ax, key, lab in ((axs[0], 'D', 'diameter $D$'), (axs[1], 'L', 'average distance $\\bar L$')):
        for name, rows, col, mk, lw, ls in series:
            rows = [r for r in rows if 90 <= r['N'] <= 2.2e6]
            ax.plot([r['N'] for r in rows], [r[key] for r in rows], color=col, lw=lw, ls=ls, marker=mk, ms=2.6 if mk else 0, mfc=col if name.startswith('MB') else 'white', mew=0.8,
                    zorder=4 if name.startswith('MB') else 2, label=name)
        ax.set_xscale('log'); ax.set_xticks([1e2, 1e3, 1e4, 1e5, 1e6]); ax.minorticks_off(); ax.grid(axis='y'); ax.set_xlabel('network size $N$'); ax.set_ylabel(lab)
        if key == 'D': ax.set_yticks([4, 8, 12, 16, 20])
    axs[0].set_title('(a) diameter', loc='left'); axs[1].set_title('(b) average distance', loc='left')
    for ax, key, fmt in ((axs[0], 'D', '{:.0f}'), (axs[1], 'L', '{:.1f}')):
        ax.set_xlim(60, 1.6e7)
        for name, rows, wt in (('HHC', SC['hhc'], 'normal'), ('MBHTC', SC['mbhtc'], 'bold')):
            r = max((q for q in rows if q['N'] <= 2.2e6), key=lambda q: q['N'])
            ax.text(r['N'] * 1.45, r[key], fmt.format(r[key]), ha='left', va='center', fontsize=7.6, color=INK, weight=wt)
    h, l = axs[1].get_legend_handles_labels(); o = [6, 5, 1, 2, 0, 3, 4]
    fig.legend([h[i] for i in o], [l[i] for i in o], loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.11), handlelength=2.0, columnspacing=1.0)
    fig.tight_layout(w_pad=1.2, rect=(0, 0.09, 1, 1)); save(fig, 'res_distance')
if want('res_landscape'):
    LS = json.load(open('data/landscape.json')); fig, ax = plt.subplots(figsize=(W, 2.9))
    mc = [r for r in LS['moore'] if 3 <= r['deg'] <= 95]
    ax.plot([r['deg'] for r in mc], [r['L'] for r in mc], color=LGREY, lw=1.6, ls=(0, (1, 1.5)), zorder=1)
    ax.fill_between([r['deg'] for r in mc], [r['L'] for r in mc], 0.8, color='#f3f2ef', zorder=0)
    ax.text(3.4, 1.35, 'not reachable by any network\n(Moore bound, $N=1536$)', fontsize=7, color=INK2, va='center')
    STY = {'MBHTC': (BLUE, 'o', 60), 'MB-HHC': (AQUA, 'o', 60), 'HHC': (ORANGE, 's', 34), 'Crossed cube': (PURPLE, 'D', 30), 'Random regular': (INK2, '*', 70)}
    OFF = {'MBHTC': (17, 6, 'left'), 'MB-HHC': (9, -4, 'left'), 'HHC': (8, -3, 'left'), 'Hyper-Petersen': (-9, 3, 'right'), 'Hypercube': (8, 9, 'left'), 'Crossed cube': (9, 1, 'left'),
           'Random regular': (-8, -11, 'right'), 'Dragonfly': (0, 10, 'center'), 'HyperX': (4, 11, 'left'), 'Slim Fly': (6, 11, 'left')}
    SHORT = {'Hyper-Petersen': 'H-Petersen', 'Hypercube': 'Hypercube, DQ'}
    for p in LS['points']:
        if p['name'] in ('Torus', 'Mesh'): continue
        if p['name'] == 'DQ': ax.scatter(p['deg'], p['L'], s=30, color=GREY, marker='v', zorder=3, edgecolor='white', lw=0.5); continue
        col, mk, sz = STY.get(p['name'], (GREY, '^' if p['kind'] == 'router' else 'v', 30))
        ax.scatter(p['deg'], p['L'], s=sz, color=col, marker=mk, zorder=3, edgecolor='white', lw=0.5)
        dx, dy, ha = OFF[p['name']]
        ax.annotate(f"{SHORT.get(p['name'], p['name'])} ($D$={p['D']})", (p['deg'], p['L']), xytext=(dx, dy), textcoords='offset points', ha=ha, va='center', fontsize=7.2,
                    color=col if p['name'] in ('MBHTC', 'MB-HHC') else INK, weight='bold' if p['name'] in ('MBHTC', 'MB-HHC') else 'normal')
    ax.set_xscale('log'); ax.set_xticks([4, 6, 8, 10, 15, 20, 30, 40]); ax.set_xticklabels(['4', '6', '8', '10', '15', '20', '30', '40']); ax.minorticks_off()
    ax.set_xlim(3, 95); ax.set_ylim(0.8, 6.2); ax.grid(axis='y'); ax.set_xlabel('degree (links per node, log scale): hardware cost →'); ax.set_ylabel('average distance (hops)')
    fig.tight_layout(); save(fig, 'res_landscape')
if want('res_samehw'):
    X = json.load(open('data/extra_sim.json')); fig, axs = plt.subplots(1, 2, figsize=(W, 2.2), sharey=True)
    cases = [(96, 'uniform'), (96, 'farthest'), (96, 'hotspot'), (384, 'uniform')]
    for ax, model in zip(axs, ('single-port', 'all-port')):
        for i, (size, pat) in enumerate(cases):
            r = [x for x in X if x['net'] == 'MB-HHC' and (x['size'], x['pattern'], x['model']) == (size, pat, model)][0]
            ax.barh(i - 0.19, r['ref_thr'], height=0.36, color=ORANGE, zorder=2); ax.barh(i + 0.19, r['thr'], height=0.36, color=AQUA, zorder=2)
            ax.text(r['thr'] * 1.02, i + 0.19, f"+{r['gain_pct']:.0f}%", va='center', fontsize=7.2, weight='bold', color=INK)
        ax.set_yticks(range(4), [f'{p}, {s}' for s, p in cases]); ax.set_ylim(3.6, -0.6); ax.grid(axis='x'); ax.set_xlim(0, 0.68 if model == 'single-port' else 6.6)
        ax.set_title(f'({"a" if model == "single-port" else "b"}) {model} nodes', loc='left'); ax.set_xlabel('saturation throughput (msg/node/ms)', fontsize=7.4)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=ORANGE, label='HHC'), Patch(color=AQUA, label='MB-HHC (same nodes and links)')], loc='lower center', ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.09))
    fig.tight_layout(w_pad=1.0, rect=(0, 0.07, 1, 1)); save(fig, 'res_samehw')
print('layout issues:', {k: len(v) for k, v in ISSUES.items() if v} or 'none')
