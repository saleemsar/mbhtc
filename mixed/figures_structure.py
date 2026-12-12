"""Structure and communication figures for the mixed-basis hyper tetra-cell (m = 4, N = 192)."""
import math, itertools, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import net
from net import P, basis, kl, CO, cell_nbrs, route, cell_bcast, cell_a2a, M, G
BLUE, ORANGE, PURPLE, AQUA, GREY, LGREY, INK, INK2 = '#2a78d6', '#eb6834', '#7a5fc9', '#1baf7a', '#9a9996', '#d5d4d0', '#0b0b0b', '#52514e'
LT = [BLUE, ORANGE, PURPLE, AQUA]                      # link types {j}, {i,j}, {j,k}, all but j
LTN = [r'$\{j\}$', r'$\{i,j\}$', r'$\{j,k\}$', r'all but $j$']
plt.rcParams.update({'font.size': 8.5, 'font.family': 'DejaVu Sans'})
def save(fig, name):
    fig.savefig(f'figures/{name}.pdf', bbox_inches='tight'); fig.savefig(f'figures/{name}.png', dpi=200, bbox_inches='tight'); plt.close(fig)
def lab(x): return f'{x[0]}{x[1]}'
def gl(g): return ''.join(str(g >> c & 1) for c in range(4))         # bits b0 b1 b2 b3 (cluster order)
# ---- cell layout: cluster 3 in the centre, clusters 0,1,2 around (planar drawing of the truncated tetrahedron)
CEN = {3: (0, 0), 0: (0, 1.0), 1: (math.cos(math.radians(210)), math.sin(math.radians(210))), 2: (math.cos(math.radians(330)), math.sin(math.radians(330)))}
def _dir(i, j):
    """direction of node (i,j) from the centre of triangle i (planar drawing: outer triangles point one corner inward)"""
    ci = CEN[i]
    if i == 3:
        cj = CEN[j]; return math.atan2(cj[1], cj[0])
    inward = math.atan2(-ci[1], -ci[0])
    if j == 3: return inward
    a1, a2 = inward + 2 * math.pi / 3, inward - 2 * math.pi / 3
    cj = CEN[j]
    def gap(a): return math.hypot(ci[0] + math.cos(a) - cj[0], ci[1] + math.sin(a) - cj[1])
    return a1 if gap(a1) < gap(a2) else a2
def cpos(x, s=1.0, o=(0, 0), r=0.27):
    a = _dir(*x); ci = CEN[x[0]]
    return (o[0] + s * (ci[0] + r * math.cos(a)), o[1] + s * (ci[1] + r * math.sin(a)))
def draw_cell(ax, s=1.0, o=(0, 0), labels=True, node_r=0.075, lw=1.0, hl=None, ec=INK2, alpha=1.0, fs=7):
    for a in P:
        for b in cell_nbrs(a):
            if a < b:
                pa, pb = cpos(a, s, o), cpos(b, s, o); cross = b == (a[1], a[0])
                ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=GREY if cross else INK2, lw=lw, ls='--' if cross else '-', zorder=1, alpha=alpha)
    for x in P:
        p = cpos(x, s, o); fc = (hl or {}).get(x, 'white')
        ax.add_patch(plt.Circle(p, node_r * s, fc=fc, ec=ec, lw=0.8, zorder=3, alpha=alpha))
        if labels: ax.text(p[0], p[1], lab(x), ha='center', va='center', fontsize=fs, zorder=4, color=INK if fc == 'white' else 'white')
def clean(ax): ax.set_aspect('equal'); ax.axis('off')
# =============== Fig 1: cell and wiring rule
fig = plt.figure(figsize=(7.2, 3.3)); ax = fig.add_axes([0.0, 0.02, 0.42, 0.92]); clean(ax)
draw_cell(ax, s=1.0, node_r=0.095, fs=7)
for c, (x0, y0) in CEN.items():
    off = (0.5, 0.2) if c == 0 else (-0.25, -0.5) if c == 1 else (0.25, -0.5) if c == 2 else (0.0, -0.03)
    ax.text(x0 + off[0], y0 + off[1], f'triangle {c}', ha='center', va='center', fontsize=6.8 if c == 3 else 7.5, color=INK2, style='italic')
ax.plot([], [], color=INK2, lw=1, label='triangle link'); ax.plot([], [], color=GREY, lw=1, ls='--', label='cross link $(i,j)$–$(j,i)$')
ax.legend(loc='lower center', bbox_to_anchor=(0.5, -0.1), fontsize=7, frameon=False, ncol=2)
ax.set_title('(a) cell: truncated tetrahedron, node $(i,j)$', fontsize=8.5, loc='left')
ax2 = fig.add_axes([0.47, 0.02, 0.52, 0.92]); ax2.axis('off'); ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
ax2.set_title('(b) group links: node $(i,j)$ of group $g$ joins $(g\\oplus s,\\,(i,j))$', fontsize=8.5, loc='left')
cols = [0.0, 0.19, 0.39, 0.59, 0.79]; y = 0.91
ax2.text(cols[0], y, 'node', fontsize=7.5, weight='bold', color=INK2)
for k in range(4): ax2.text(cols[k + 1], y, LTN[k], fontsize=7.5, weight='bold', color=LT[k])
for r, x in enumerate(sorted(P)):
    yy = 0.84 - r * 0.068; ax2.text(cols[0], yy, f'({x[0]},{x[1]})', fontsize=7.5, color=INK)
    for k, b in enumerate(basis(*x)):
        ax2.text(cols[k + 1], yy, '{' + ','.join(str(c) for c in range(4) if b >> c & 1) + '}', fontsize=7.5, color=LT[k], family='DejaVu Sans Mono')
ax2.text(0.0, -0.04, 'Bit $c$ of the 4-bit group label belongs to triangle $c$; $s$ is the set of bits flipped.\n$k,l$: the other two triangles, ordered so that $(i,j,k,l)$ is an even permutation.', fontsize=7, color=INK2, va='top')
save(fig, 'fig_cell_rule')
# =============== Fig 2: the shape around one group: standard wiring vs mixed bases
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.9))
for p_, mixed in enumerate((False, True)):
    ax = axs[p_]; clean(ax); draw_cell(ax, s=0.62, labels=False, node_r=0.07)
    targets = {}
    for x in P:
        for k, b in enumerate(basis(*x) if mixed else [1, 2, 4, 8]):
            targets.setdefault(b, []).append((x, k))
    order = sorted(targets, key=lambda b: (bin(b).count('1'), b)); n = len(order)
    for t, b in enumerate(order):
        ang = math.pi / 2 - 2 * math.pi * t / n; o = (2.05 * math.cos(ang), 2.05 * math.sin(ang))
        draw_cell(ax, s=0.20, o=o, labels=False, node_r=0.13, lw=0.5, alpha=0.9)
        ax.text(o[0] * 1.24, o[1] * 1.24, gl(b), ha='center', va='center', fontsize=6.3, family='DejaVu Sans Mono', color=INK)
        for x, k in targets[b]:
            pa, pb = cpos(x, 0.62), cpos(x, 0.20, o)
            ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=LT[k] if mixed else BLUE, lw=0.7 if mixed else 0.45, alpha=0.75, zorder=0)
    ax.set_xlim(-2.8, 2.8); ax.set_ylim(-2.8, 2.8)
    tl = '(a) standard wiring (as in HHC):\n48 group links reach 4 groups, 12 parallel links each' if not mixed else \
         f'(b) mixed bases (this paper):\n48 group links reach {n} of the 15 other groups'
    ax.set_title(tl, fontsize=8.2, loc='left')
for k in range(4): axs[1].plot([], [], color=LT[k], lw=1.5, label='flip ' + LTN[k])
axs[1].legend(loc='lower center', bbox_to_anchor=(0.5, -0.12), ncol=4, fontsize=6.8, frameon=False, handlelength=1.2, columnspacing=0.8)
save(fig, 'fig_shape')
# =============== Fig 3: the same 16 groups seen by different cell nodes
GRAY = [0, 1, 3, 2]
def gpos(g): return (GRAY.index(g & 3) * 1.0, -GRAY.index(g >> 2) * 1.0)
def draw_groups(ax, edges, hl=None, numbers=None, fs=6.0):
    for (a, b, col, w) in edges:
        pa, pb = gpos(a), gpos(b); dist = math.hypot(pa[0] - pb[0], pa[1] - pb[1])
        rad = 0.0 if dist < 1.01 else 0.25
        ax.add_patch(FancyArrowPatch(pa, pb, arrowstyle='-', connectionstyle=f'arc3,rad={rad}', color=col, lw=w, alpha=0.85, zorder=1))
    for g in range(16):
        p = gpos(g); fc = (hl or {}).get(g, 'white')
        ax.add_patch(FancyBboxPatch((p[0] - 0.36, p[1] - 0.14), 0.72, 0.28, boxstyle='round,pad=0.01,rounding_size=0.08', fc=fc, ec=INK2, lw=0.6, zorder=3))
        ax.text(p[0], p[1], gl(g), ha='center', va='center', fontsize=fs, family='DejaVu Sans Mono', zorder=4, color='white' if fc not in ('white',) and fc != '#eef4fc' else INK)
    ax.set_xlim(-0.5, 3.5); ax.set_ylim(-3.6, 0.35); clean(ax)
fig, axs = plt.subplots(1, 4, figsize=(7.4, 2.5))
views = [(None, '(a) standard wiring:\nevery node sees $Q_4$'), ((0, 1), '(b) node (0,1)'), ((1, 0), '(c) node (1,0)'), ((3, 2), '(d) node (3,2)')]
for ax, (x, t) in zip(axs, views):
    B = [1, 2, 4, 8] if x is None else basis(*x); edges = []
    for g in range(16):
        for k, b in enumerate(B):
            if g < g ^ b: edges.append((g, g ^ b, GREY if x is None else LT[k], 0.8))
    draw_groups(ax, edges, fs=4.9); ax.set_title(t, fontsize=8, loc='left')
for k in range(4): axs[3].plot([], [], color=LT[k], lw=1.5, label=LTN[k])
fig.legend(*axs[3].get_legend_handles_labels(), loc='lower center', ncol=4, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.02))
save(fig, 'fig_views')
# =============== Fig 4: routing example (a farthest pair)
src = (0, (0, 1))
def std_dist(t_): return min(len(net.cellpath((0, 1), x)) - 1 + bin(t_[0]).count('1') + len(net.cellpath(x, t_[1])) - 1 for x in P)
far = max((t_ for t_ in net.NODES if t_ != src), key=lambda t_: (std_dist(t_), std_dist(t_) - net.d0[(0, 1)][t_], len({x for _, x in route(src, t_)})))
path = route(src, far)
std_d = None
fig, ax = plt.subplots(figsize=(7.4, 1.6)); ax.axis('off'); n = len(path)
for k, (g, x) in enumerate(path):
    xx = k * 1.6; ax.add_patch(FancyBboxPatch((xx - 0.5, -0.25), 1.0, 0.5, boxstyle='round,pad=0.02,rounding_size=0.1', fc='#eef4fc' if k in (0, n - 1) else 'white', ec=INK2, lw=0.7))
    ax.text(xx, 0.07, gl(g), ha='center', fontsize=7.3, family='DejaVu Sans Mono'); ax.text(xx, -0.14, f'({x[0]},{x[1]})', ha='center', fontsize=7.3, color=INK2)
    if k:
        (g0, x0) = path[k - 1]; col = INK2; txt = 'cell'
        if g0 != g:
            b = g0 ^ g; kk = basis(*x).index(b); col = LT[kk]; txt = 'flip ' + LTN[kk]
        ax.annotate('', xy=(xx - 0.52, 0), xytext=(xx - 1.6 + 0.52, 0), arrowprops=dict(arrowstyle='->', color=col, lw=1.4))
        ax.text(xx - 0.8, 0.09, txt, ha='center', fontsize=5.8, color=col)
ax.set_xlim(-0.6, (n - 1) * 1.6 + 0.6); ax.set_ylim(-0.45, 0.45)
ax.set_title(f'Shortest path for a pair at maximum distance under the standard wiring: {n-1} hops instead of {std_dist(far)}', fontsize=8, loc='left')
save(fig, 'fig_route')
# =============== Fig 5: one-to-all broadcasting
xs = (0, 1); B = basis(*xs)
fig = plt.figure(figsize=(7.4, 3.0)); ax = fig.add_axes([0.0, 0.0, 0.5, 0.9])
edges = []; have = {0}; step_of = {0: 0}
for t, b in enumerate(B):
    for g in sorted(have):
        edges.append((g, g ^ b, LT[t], 1.6)); step_of[g ^ b] = t + 1
    have |= {g ^ b for g in have}
draw_groups(ax, edges, hl={0: BLUE}, fs=6.0)
for g, s_ in step_of.items():
    if s_: p = gpos(g); ax.text(p[0] + 0.3, p[1] + 0.13, str(s_), fontsize=6.5, color=INK, weight='bold', zorder=5)
ax.set_title('(a) steps 1–4: source (0000,(0,1)) informs node (0,1) of every\ngroup along its own basis (binomial tree; step = number)', fontsize=7.8, loc='left')
ax2 = fig.add_axes([0.53, 0.0, 0.47, 0.9]); clean(ax2); sched = cell_bcast(xs)
draw_cell(ax2, node_r=0.12, fs=7, hl={xs: BLUE})
for t, st in enumerate(sched):
    for a, b in st:
        pa, pb = cpos(a), cpos(b)
        ax2.add_patch(FancyArrowPatch(pa, pb, arrowstyle='-|>', mutation_scale=9, color=[BLUE, ORANGE, PURPLE, AQUA][t], lw=1.8, shrinkA=8, shrinkB=8, zorder=2))
        mx, my = (pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2; ax2.text(mx, my, str(5 + t), fontsize=7, weight='bold', color=INK, ha='center', va='center',
                                                               bbox=dict(boxstyle='circle,pad=0.12', fc='white', ec='none'), zorder=5)
ax2.set_title('(b) steps 5–8: inside every group in parallel,\n(0,1) informs the other 11 nodes (1, 2, 3, 5 new nodes)', fontsize=7.8, loc='left')
save(fig, 'fig_o2a')
# =============== Fig 6: all-to-all broadcasting
seq, per = cell_a2a(5)
fig = plt.figure(figsize=(7.4, 3.5)); ax = fig.add_axes([0.0, 0.0, 0.36, 0.84])
edges = [(g, g ^ b, LT[t], 1.2) for t, b in enumerate(B) for g in range(16) if g < g ^ b]
draw_groups(ax, edges, fs=5.6)
ax.set_title('(a) steps 1–4: every column exchanges\nalong its own basis (shown: column (0,1));\nknown messages 1→2→4→8→16', fontsize=7.6, loc='left')
for t in range(4): ax.plot([], [], color=LT[t], lw=1.5, label=f'step {t+1}')
ax.legend(loc='lower center', bbox_to_anchor=(0.5, -0.13), ncol=4, fontsize=6.5, frameon=False, handlelength=1.0, columnspacing=0.6)
for t, (m_, d_) in enumerate(zip(seq, per)):
    a_ = fig.add_axes([0.37 + (t % 3) * 0.21, 0.47 - (t // 3) * 0.5, 0.2, 0.36]); clean(a_)
    draw_cell(a_, labels=False, node_r=0.1, lw=0.6)
    for a, b in m_:
        pa, pb = cpos(a), cpos(b); a_.plot([pa[0], pb[0]], [pa[1], pb[1]], color=BLUE, lw=2.6, zorder=2)
    a_.set_title(f'step {5+t}: exchange,\nlargest message {d_}×16', fontsize=7, loc='left')
ax3 = fig.add_axes([0.79, 0.0, 0.2, 0.4]); ax3.axis('off')
ax3.text(0, 0.9, f'(b) steps 5–9: the cell\nexchanges blocks of 16\nalong 5 perfect matchings\n(4 steps are impossible).\nTotal: 9 steps', fontsize=7.2, va='top', color=INK2)
save(fig, 'fig_a2a')
print('figures written; route', [ (gl(g),x) for g,x in path])
