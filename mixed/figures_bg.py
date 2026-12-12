"""Background figures (structures of the compared networks) and the results-at-a-glance chart, at print width,
with the automatic text-overlap check."""
import math, json, sys, itertools, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
from matplotlib.patches import Circle, FancyBboxPatch
import networkx as nx
import crossedcube as CQ, figcheck
W = 5.15
BLUE, ORANGE, PURPLE, AQUA, GREY, LGREY, INK, INK2, PALE = '#2a78d6', '#eb6834', '#7a5fc9', '#1baf7a', '#8d8c88', '#c8c7c3', '#0b0b0b', '#52514e', '#eef4fc'
plt.rcParams.update({'font.size': 8.5, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'axes.titlesize': 8.8, 'axes.labelsize': 8.3,
                     'xtick.labelsize': 7.8, 'ytick.labelsize': 7.8, 'legend.fontsize': 7.8, 'axes.edgecolor': '#bdbcb8', 'axes.linewidth': .6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK2})
ONLY = set(sys.argv[1:]); ISSUES = {}
def want(n): return not ONLY or n in ONLY
def save(fig, name):
    ISSUES[name] = figcheck.check(fig, name)
    fig.savefig(f'figures_v2/{name}.pdf', bbox_inches='tight'); fig.savefig(f'figures_v2/{name}.png', dpi=200, bbox_inches='tight'); plt.close(fig)
def clean(ax): ax.set_aspect('equal'); ax.axis('off')
def node(ax, p, txt, r=0.16, fc='white', fs=7.4, ec=INK2, tc=INK):
    ax.add_patch(Circle(p, r, fc=fc, ec=ec, lw=0.9, zorder=4)); ax.text(p[0], p[1], txt, ha='center', va='center', fontsize=fs, zorder=5, color=tc, family='DejaVu Sans Mono')
def edge(ax, a, b, col=INK2, lw=1.1, ls='-', z=1, rad=0.0):
    if rad:
        from matplotlib.patches import FancyArrowPatch
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-', connectionstyle=f'arc3,rad={rad}', color=col, lw=lw, ls=ls, zorder=z))
    else: ax.plot([a[0], b[0]], [a[1], b[1]], color=col, lw=lw, ls=ls, zorder=z, solid_capstyle='round')
# ---------------------------------------------------------------- hypercube and crossed cube
SQ = lambda c: ((c & 1) * 2.0 + (c >> 2 & 1) * 0.0, (c >> 1 & 1) * 2.0)
def q3pos(c):
    x, y = (c & 1), (c >> 1 & 1); inner = c >> 2 & 1
    return (0.62 + x * 0.96, 0.62 + y * 0.96) if inner else (x * 2.2, y * 2.2)
def q4pos(c): x, y = q3pos(c & 7); return (x + (c >> 3 & 1) * 2.9, y)
def lab(c, n): return ''.join(str(c >> (n - 1 - k) & 1) for k in range(n))      # written u_{n-1} ... u_0
if want('fig_bg_cubes'):
    fig = plt.figure(figsize=(W, 2.45))
    for rect, kind, ttl in (((0.0, 0.0, 0.46, 0.88), 'Q', '(a) hypercube $Q_3$'), ((0.53, 0.0, 0.46, 0.88), 'CQ', '(b) crossed cube $CQ_3$ (purple: crossed links)')):
        ax = fig.add_axes(rect); clean(ax); n = 3
        for u in range(8):
            for l in range(3):
                v = (u ^ (1 << l)) if kind == 'Q' else CQ.neighbour(u, l)
                if u < v:
                    crossed = kind == 'CQ' and v != u ^ (1 << l); edge(ax, q3pos(u), q3pos(v), col=PURPLE if crossed else INK2, lw=1.6 if crossed else 1.0, z=2 if crossed else 1)
        for u in range(8): node(ax, q3pos(u), lab(u, 3), r=0.26, fs=7.0)
        ax.set_title(ttl, loc='left', fontsize=8.2); ax.set_xlim(-0.35, 2.55); ax.set_ylim(-0.35, 2.55)
    save(fig, 'fig_bg_cubes')
if want('fig_bg_cells'):
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.1)); axs = [[axs[0], axs[1]], [axs[2], None]]
    # (a) hexa-cell of HHC, labels and layout of Mahafzah and Al-Zoubi: triangles 000,001,010 / 100,101,110
    ax = axs[0][0]; clean(ax)
    P = {'000': (0, 1.6), '001': (-0.95, 0.85), '010': (0.95, 0.85), '101': (-0.95, -0.35), '110': (0.95, -0.35), '100': (0, -1.1)}
    for a, b in (('000', '001'), ('000', '010'), ('001', '010'), ('100', '101'), ('100', '110'), ('101', '110'), ('001', '101'), ('010', '110')): edge(ax, P[a], P[b])
    edge(ax, P['000'], P['100'], rad=0.0, col=INK2)
    for k, p in P.items(): node(ax, p, k, r=0.27)
    ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.55, 2.05); ax.set_title('(a) hexa-cell (HHC)', loc='left', fontsize=8)
    # (b) diamond cell of DQ: Q3 without one node
    ax = axs[0][1]; clean(ax)
    for u in range(7):
        for l in range(3):
            v = u ^ (1 << l)
            if v < 7 and u < v: edge(ax, q3pos(u), q3pos(v))
    for u in range(7): node(ax, q3pos(u), lab(u, 3), r=0.27)
    ax.set_xlim(-0.45, 2.65); ax.set_ylim(-0.6, 2.75); ax.set_title('(b) diamond cell (DQ)', loc='left', fontsize=8)
    # (c) Petersen graph
    ax = axs[1][0]; clean(ax)
    out = [(1.25 * math.cos(math.pi / 2 + 2 * math.pi * k / 5), 1.25 * math.sin(math.pi / 2 + 2 * math.pi * k / 5)) for k in range(5)]
    inn = [(0.62 * math.cos(math.pi / 2 + 2 * math.pi * k / 5), 0.62 * math.sin(math.pi / 2 + 2 * math.pi * k / 5)) for k in range(5)]
    for k in range(5): edge(ax, out[k], out[(k + 1) % 5]); edge(ax, out[k], inn[k]); edge(ax, inn[k], inn[(k + 2) % 5])
    for k in range(5): node(ax, out[k], str(k), r=0.2); node(ax, inn[k], str(k + 5), r=0.2)
    ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.4, 1.65); ax.set_title('(c) Petersen graph', loc='left', fontsize=8)
    fig.tight_layout(w_pad=0.6); save(fig, 'fig_bg_cells')
# ---------------------------------------------------------------- HHC with four groups: parallel group links
if want('fig_bg_hhc'):
    P0 = {'000': (0, 0.95), '001': (-0.55, 0.5), '010': (0.55, 0.5), '101': (-0.55, -0.2), '110': (0.55, -0.2), '100': (0, -0.65)}
    E = (('000', '001'), ('000', '010'), ('001', '010'), ('100', '101'), ('100', '110'), ('101', '110'), ('001', '101'), ('010', '110'), ('000', '100'))
    def rot(a):
        c, s_ = math.cos(a), math.sin(a); return {k: (c * x - s_ * y, s_ * x + c * y) for k, (x, y) in P0.items()}
    def sep(a):
        R = rot(a); ys = sorted(y for _, y in R.values()); return min(b - a_ for a_, b in zip(ys, ys[1:]))
    ang = max(np.linspace(0, math.pi / 3, 600), key=sep); P = rot(ang)
    fig, ax = plt.subplots(figsize=(W, 2.0)); clean(ax)
    off = {0: np.array([0.0, 0.0]), 1: np.array([3.6, 0.0])}
    for k, q in P.items(): edge(ax, off[0] + np.array(q), off[1] + np.array(q), col=BLUE, lw=1.0, z=1)
    for g in (0, 1):
        for a, b in E: edge(ax, off[g] + np.array(P[a]), off[g] + np.array(P[b]), col=INK2, lw=1.0, z=2)
        for k, q in P.items(): node(ax, off[g] + np.array(q), k, r=0.17, fs=6.4)
        ax.text(off[g][0] + (-1.25 if g == 0 else 1.25), 0.15, f'group {g}', ha='center', va='center', fontsize=8, color=INK2, weight='bold')
    ax.set_xlim(-1.75, 5.35); ax.set_ylim(-0.95, 1.2)
    save(fig, 'fig_bg_hhc')
if False and want('res_glance'):   # superseded by figures_results3.py / figures_scale.py
    CM = json.load(open('data/comm.json')); C = json.load(open('data/curves.json')); S = json.load(open('data/sim.json'))
    N = '1536'
    def sav(net, k): return 100 * (CM[N][net][k] - CM[N]['MBHTC'][k]) / CM[N][net][k]
    def Lat(net, N_=1536):
        if net == 'Hypercube': n = math.log2(N_); return n / 2 * N_ / (N_ - 1)          # exact closed form at fractional n
        rows = C[net]
        for r in rows:
            if r['N'] == N_: return r['L']
        xs = [math.log2(r['N']) for r in rows]; x = math.log2(N_)
        for a, b, ra, rb in zip(xs, xs[1:], rows, rows[1:]):
            if a <= x <= b: return ra['L'] + (x - a) / (b - a) * (rb['L'] - ra['L'])
    def Lsav(net):
        mb = C['MBHTC'][-1]['L']; o = Lat(net); return 100 * (o - mb) / o
    def thr(net, model):
        r = {s['net']: s['thr'] for s in S if (s['size'], s['pattern'], s['model']) == (384, 'uniform', model)}; return 100 * (r['MBHTC'] / r[net] - 1)
    metrics = [('fewer links', lambda n: sav(n, 'links')), ('lower diameter-bound\none-to-one latency', lambda n: sav(n, 'o2o_lat')),
               ('lower average\ndistance', Lsav), ('more single-port\nthroughput (N≈384)', lambda n: thr(n, 'single-port')),
               ('more all-port\nthroughput (N≈384)', lambda n: thr(n, 'all-port'))]
    nets = [('HHC', ORANGE), ('Hypercube', GREY), ('Crossed cube', PURPLE)]
    fig, ax = plt.subplots(figsize=(W, 3.3)); h = 0.25
    for i, (mname, f) in enumerate(metrics):
        for j, (net, col) in enumerate(nets):
            v = f(net); y = i + (j - 1) * h
            ax.barh(y, v, height=h * 0.9, color=col, alpha=0.9 if net != 'Hypercube' else 0.75, zorder=2)
            ax.text(v + (1.2 if v >= 0 else -1.2), y, f'{v:+.0f}%', va='center', ha='left' if v >= 0 else 'right', fontsize=7.3, color=INK)
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    ax.set_yticks(range(len(metrics)), [m for m, _ in metrics]); ax.set_ylim(len(metrics) - 0.5, -0.55)
    ax.set_xlim(-22, 64); ax.grid(axis='x', color='#ecebe7'); ax.set_xlabel('advantage of MBHTC (%); negative: MBHTC behind')
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=col, label=f'against {net}') for net, col in nets], loc='lower right', frameon=False)
    ax.set_title('MBHTC at a glance, N = 1536 unless stated', loc='left')
    fig.tight_layout(); save(fig, 'res_glance')
print('layout issues:', {k: len(v) for k, v in ISSUES.items() if v} or 'none')
