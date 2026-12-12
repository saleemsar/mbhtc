"""Result figures of the MBHTC paper: distances against N, communication latency ratios, saturation throughput,
latency against load."""
import json, math, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
BLUE, ORANGE, PURPLE, AQUA, GREY, LGREY, INK, INK2 = '#2a78d6', '#eb6834', '#7a5fc9', '#1baf7a', '#8d8c88', '#c8c7c3', '#0b0b0b', '#52514e'
plt.rcParams.update({'font.size': 8.2, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'axes.edgecolor': '#bdbcb8', 'axes.linewidth': .6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK2,
                     'grid.color': '#ecebe7', 'grid.linewidth': .6})
STY = {'MBHTC': (BLUE, 'o', 2.0), 'HHC': (ORANGE, 's', 1.3), 'Crossed cube': (PURPLE, 'D', 1.3), 'Hyper-Petersen': (GREY, '^', 1.0), 'DQ': (GREY, 'v', 1.0), 'Hypercube': (GREY, 'P', 1.0)}
def save(fig, n): fig.savefig(f'figures/{n}.pdf', bbox_inches='tight'); fig.savefig(f'figures/{n}.png', dpi=220, bbox_inches='tight'); plt.close(fig)
def endlabels(ax, items, x, gap):
    """place labels at the right end of the lines without overlaps"""
    items = sorted(items, key=lambda t: t[1]); ys = []
    for name, y, col in items:
        y2 = max(y, ys[-1] + gap) if ys else y; ys.append(y2)
        ax.text(x, y2, name, color=col, fontsize=7.2, va='center', weight='bold' if name == 'MBHTC' else 'normal')
# ---------------------------------------------------------------- distances
C = json.load(open('data/curves.json'))
fig, axs = plt.subplots(1, 2, figsize=(7.3, 2.8))
for ax, key, lab in ((axs[0], 'D', 'diameter D'), (axs[1], 'L', 'average distance $\\bar L$')):
    items = []
    for net in ('Hypercube', 'DQ', 'Hyper-Petersen', 'Crossed cube', 'HHC', 'MBHTC'):
        col, mk, lw = STY[net]; xs = [r['N'] for r in C[net]]; ys = [r[key] for r in C[net]]
        ax.plot(xs, ys, color=col, marker=mk, ms=4 if net != 'MBHTC' else 5, lw=lw, mfc='white' if net not in ('MBHTC',) else col, mew=1.1, zorder=3 if net == 'MBHTC' else 2)
        items.append((net, ys[-1], col if col != GREY else INK2))
    ax.set_xscale('log', base=2); ax.set_xticks([96, 192, 384, 768, 1536], ['96', '192', '384', '768', '1536']); ax.minorticks_off()
    ax.set_xlim(70, 2048 * 2.6); ax.grid(axis='y'); ax.set_xlabel('network size N (log scale)'); ax.set_ylabel(lab)
    endlabels(ax, items, 2048 * 1.12, 0.33 if key == 'D' else 0.17)
axs[0].set_title('(a) diameter', fontsize=8.2, loc='left'); axs[1].set_title('(b) average distance', fontsize=8.2, loc='left')
fig.tight_layout(w_pad=2); save(fig, 'res_distance')
# ---------------------------------------------------------------- communication ratios (competitor / MBHTC)
CM = json.load(open('data/comm.json')); Ns = sorted(int(n) for n in CM)
fig, axs = plt.subplots(1, 4, figsize=(7.3, 2.45), sharey=False)
panels = (('links', 'links'), ('o2o_lat', 'one-to-one latency\n(worst case)'), ('o2a_lat', 'one-to-all latency'), ('a2a_lat', 'all-to-all latency'))
for ax, (k, t) in zip(axs, panels):
    items = []
    for net in ('Hypercube', 'DQ', 'Hyper-Petersen', 'Crossed cube', 'HHC'):
        col, mk, lw = STY[net]; ys = [CM[str(n)][net][k] / CM[str(n)]['MBHTC'][k] for n in Ns]
        ax.plot(Ns, ys, color=col, marker=mk, ms=3.6, lw=lw, mfc='white', mew=1.0)
        items.append((net if k == 'a2a_lat' else '', ys[-1], col if col != GREY else INK2))
    ax.axhline(1, color=BLUE, lw=1.6, zorder=1)
    ax.set_xscale('log', base=2); ax.set_xticks([96, 384, 1536], ['96', '384', '1536']); ax.minorticks_off(); ax.grid(axis='y')
    ax.set_title(t, fontsize=7.8, loc='left'); ax.set_xlabel('N', fontsize=7.5)
axs[0].set_ylabel('competitor ÷ MBHTC\n(> 1: MBHTC lower)')
for net in ('HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube'):
    col, mk, lw = STY[net]; axs[0].plot([], [], color=col, marker=mk, ms=3.6, lw=lw, mfc='white', label=net)
axs[0].plot([], [], color=BLUE, lw=1.6, label='MBHTC = 1')
fig.legend(*axs[0].get_legend_handles_labels(), loc='lower center', ncol=6, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.07))
fig.tight_layout(w_pad=0.8, rect=(0, 0.06, 1, 1)); save(fig, 'res_comm_ratio')
# ---------------------------------------------------------------- saturation throughput relative to MBHTC
S = json.load(open('data/sim.json'))
CFG = [(96, 'uniform', 'single-port'), (96, 'farthest', 'single-port'), (96, 'hotspot', 'single-port'), (384, 'uniform', 'single-port'),
       (96, 'uniform', 'all-port'), (96, 'farthest', 'all-port'), (96, 'hotspot', 'all-port'), (384, 'uniform', 'all-port')]
NAMES = {(96, 'uniform'): 'uniform, N≈96', (96, 'farthest'): 'farthest, N≈96', (96, 'hotspot'): 'hotspot, N≈96', (384, 'uniform'): 'uniform, N≈384'}
fig, axs = plt.subplots(1, 2, figsize=(7.3, 3.1), sharey=True)
for ax, model in zip(axs, ('single-port', 'all-port')):
    cf = [c for c in CFG if c[2] == model]
    for yi, c in enumerate(cf):
        row = {s['net']: s for s in S if (s['size'], s['pattern'], s['model']) == c}; mb = row['MBHTC']['thr']
        for net, off in (('HHC', 0.0), ('Crossed cube', 0.0), ('Hyper-Petersen', 0.0), ('DQ', 0.0), ('Hypercube', 0.0)):
            col, mk, _ = STY[net]; v = row[net]['thr'] / mb
            ax.scatter(v, yi, marker=mk, s=34 if net in ('HHC', 'Crossed cube') else 26, facecolor=col if net in ('HHC', 'Crossed cube') else 'white', edgecolor=col, lw=1.1, zorder=3)
        lo = min(row[n]['thr'] / mb for n in ('HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube'))
        hi = max(row[n]['thr'] / mb for n in ('HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube'))
        ax.plot([lo, hi], [yi, yi], color='#e3e2de', lw=4, zorder=1, solid_capstyle='round')
        sp = ', '.join(f"{n[0]} {row[n]['thr']/mb:.2f}" for n in ('Torus', 'Mesh', 'Ring'))
        ax.text(1.33, yi - 0.28, 'T/M/R: ' + sp, fontsize=6.0, color=INK2, ha='right')
    ax.axvline(1, color=BLUE, lw=1.6, zorder=2); ax.text(1.005, len(cf) - 0.45, 'MBHTC = 1', color=BLUE, fontsize=7, weight='bold')
    ax.set_yticks(range(len(cf)), [NAMES[(c[0], c[1])] for c in cf]); ax.set_ylim(len(cf) - 0.4, -0.7)
    ax.set_xlim(0.55, 1.35); ax.grid(axis='x')
    ax.set_title(f'({"a" if model == "single-port" else "b"}) {model} nodes', fontsize=8.2, loc='left')
for net in ('HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube'):
    col, mk, _ = STY[net]; axs[1].scatter([], [], marker=mk, s=30, facecolor=col if net in ('HHC', 'Crossed cube') else 'white', edgecolor=col, lw=1.1, label=net)
fig.legend(*axs[1].get_legend_handles_labels(), loc='lower center', ncol=5, fontsize=7, frameon=False, bbox_to_anchor=(0.55, -0.04), handletextpad=0.2)
fig.supxlabel('saturation throughput of the competitor ÷ that of MBHTC  (< 1: MBHTC delivers more)', fontsize=7.8, color=INK2, y=0.07)
fig.tight_layout(rect=(0, 0.07, 1, 1)); save(fig, 'res_throughput')
# ---------------------------------------------------------------- latency against load, uniform, N≈96
fig, axs = plt.subplots(1, 2, figsize=(7.3, 2.8))
for ax, model in zip(axs, ('single-port', 'all-port')):
    row = {s['net']: s for s in S if (s['size'], s['pattern'], s['model']) == (96, 'uniform', model)}; items = []
    for net in ('Hypercube', 'DQ', 'Hyper-Petersen', 'Crossed cube', 'HHC', 'MBHTC'):
        col, mk, lw = STY[net]; pts = [p for p in row[net]['points'] if p[1] < 6.5]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=col, lw=lw, marker=mk, ms=3.2, mfc='white' if net != 'MBHTC' else col, mew=0.9, zorder=3 if net == 'MBHTC' else 2)
    for net in ('Torus',):
        pts = [p for p in row[net]['points'] if p[1] < 8]; ax.plot([p[0] for p in pts], [p[1] for p in pts], color=LGREY, lw=1, ls=(0, (2, 1.5)))
    ax.set_ylim(1.0, 6.0); ax.set_xlim(0, 0.62 if model == 'single-port' else 4.0); ax.grid(axis='y')
    ax.set_xlabel('offered load (messages per node per ms)'); ax.set_ylabel('mean latency (ms)')
    ax.set_title(f'({"a" if model == "single-port" else "b"}) uniform traffic, {model} nodes, N≈96', fontsize=8, loc='left')
for net in ('MBHTC', 'HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube'):
    col, mk, lw = STY[net]; axs[0].plot([], [], color=col, marker=mk, ms=3.5, lw=lw, mfc='white' if net != 'MBHTC' else col, label=net)
axs[0].plot([], [], color=LGREY, ls=(0, (2, 1.5)), label='Torus')
fig.legend(*axs[0].get_legend_handles_labels(), loc='lower center', ncol=7, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.08))
fig.tight_layout(rect=(0, 0.05, 1, 1)); save(fig, 'res_latency_load')
print('ok')
