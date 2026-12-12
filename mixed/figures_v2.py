"""All figures of the MBHTC paper drawn at the printed width of the Springer page (372 pt = 5.15 in), with
8-9 pt text, zoom insets ("focus lens") where results crowd, a 3D view of the structure, and an automatic check
that no text crosses a line, a marker, an arrow or another text."""
import math, json, sys, itertools, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Circle
from mpl_toolkits.axes_grid1.inset_locator import mark_inset
from collections import deque
import mbhtc as MB, properties as PR, figcheck
from mbhtc import P, IX, CELL, BAR
W = 5.15
BLUE, ORANGE, PURPLE, AQUA, GREY, LGREY, INK, INK2, PALE = '#2a78d6', '#eb6834', '#7a5fc9', '#1baf7a', '#8d8c88', '#c8c7c3', '#0b0b0b', '#52514e', '#eef4fc'
LT = [BLUE, ORANGE, PURPLE, AQUA]; LTN = ['all but $k$', 'all but $l$', '$\\{j,k\\}$', '$\\{i,l\\}$']
plt.rcParams.update({'font.size': 8.5, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'axes.titlesize': 8.6, 'axes.labelsize': 8.3,
                     'xtick.labelsize': 7.6, 'ytick.labelsize': 7.6, 'legend.fontsize': 7.6, 'axes.edgecolor': '#bdbcb8', 'axes.linewidth': .6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK2,
                     'grid.color': '#ecebe7', 'grid.linewidth': .6})
ONLY = set(sys.argv[1:]); ISSUES = {}
def save(fig, name):
    ISSUES[name] = figcheck.check(fig, name)
    fig.savefig(f'figures_v2/{name}.pdf', bbox_inches='tight'); fig.savefig(f'figures_v2/{name}.png', dpi=200, bbox_inches='tight'); plt.close(fig)
def want(n): return not ONLY or n in ONLY
def clean(ax): ax.set_aspect('equal'); ax.axis('off')
m = 4; E = MB.load()[m]; B = MB.bases(m, E['C'], E['parts']); G = 1 << m
def bset(b): return '{' + ','.join(str(c) for c in range(4) if b >> c & 1) + '}'
def gl(g, k=4): return ''.join(str(g >> c & 1) for c in range(k))
def lab(x): return f'{P[x][0]}{P[x][1]}'
# ------------------------------------------------------------------ planar cell
CEN = {3: (0.0, 0.0), 0: (0.0, 1.0), 1: (math.cos(math.radians(210)), math.sin(math.radians(210))), 2: (math.cos(math.radians(330)), math.sin(math.radians(330)))}
def _dir(i, j):
    ci = CEN[i]
    if i == 3: return math.atan2(CEN[j][1], CEN[j][0])
    inward = math.atan2(-ci[1], -ci[0])
    if j == 3: return inward
    a1, a2 = inward + 2 * math.pi / 3, inward - 2 * math.pi / 3; cj = CEN[j]
    gap = lambda a: math.hypot(ci[0] + math.cos(a) - cj[0], ci[1] + math.sin(a) - cj[1])
    return a1 if gap(a1) < gap(a2) else a2
def cpos(x, s=1.0, o=(0, 0), r=0.3):
    i, j = P[x]; a = _dir(i, j); ci = CEN[i]
    return (o[0] + s * (ci[0] + r * math.cos(a)), o[1] + s * (ci[1] + r * math.sin(a)))
def draw_cell(ax, s=1.0, o=(0, 0), labels=True, nr=0.11, lw=1.0, fill=None, fs=7.4, alpha=1.0):
    for a in range(12):
        for b in CELL[a]:
            if a < b:
                pa, pb = cpos(a, s, o), cpos(b, s, o); cross = b == BAR[a]
                ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=GREY if cross else INK2, lw=lw, ls=(0, (3, 2)) if cross else '-', zorder=1, alpha=alpha, solid_capstyle='round')
    for x in range(12):
        p = cpos(x, s, o); fc = (fill or {}).get(x, 'white')
        ax.add_patch(Circle(p, nr * s, fc=fc, ec=INK2, lw=0.8, zorder=3, alpha=alpha))
        if labels: ax.text(p[0], p[1], lab(x), ha='center', va='center', fontsize=fs, zorder=4, color='white' if fc not in ('white', PALE) else INK)
TRI_LAB = {0: (0.0, 1.47), 1: (-1.32, -0.98), 2: (1.32, -0.98), 3: (0.0, -0.36)}
# ================================================================== Fig: the cell, large (the wiring rule is a LaTeX table)
if want('fig_cell'):
    fig, ax = plt.subplots(figsize=(W, 2.5)); clean(ax); draw_cell(ax, nr=0.12, fs=7.4)
    for c, (x0, y0) in TRI_LAB.items(): ax.text(x0, y0, f'triangle {c}', ha='center', va='center', fontsize=7.2, color=INK2, style='italic')
    ax.set_xlim(-1.75, 1.75); ax.set_ylim(-1.15, 1.6)
    ax.plot([], [], color=INK2, lw=1, label='triangle link'); ax.plot([], [], color=GREY, lw=1, ls=(0, (3, 2)), label='pair link $(i,j)$–$(j,i)$')
    ax.legend(loc='center left', bbox_to_anchor=(0.86, 0.5), ncol=1, frameon=False, handlelength=1.8, fontsize=7.4)
    save(fig, 'fig_cell')
# ================================================================== Fig: where the group links go (dot matrix)
if want('fig_shape'):
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.9), sharey=True)
    cols = sorted(range(1, 16), key=lambda g: (bin(g).count('1'), [g >> c & 1 for c in range(4)][::-1])); rows = sorted(range(12), key=lambda x: P[x])
    for p_, mixed in enumerate((False, True)):
        ax = axs[p_]; used = set()
        for r, x in enumerate(rows):
            for k_, b in enumerate(B[x] if mixed else [1, 2, 4, 8]):
                c = cols.index(b); used.add(b); ax.scatter(c, r, s=20, color=LT[k_] if mixed else GREY, zorder=3, edgecolor='white', lw=0.6)
        for c in range(15): ax.axvline(c, color='#f0efec', lw=0.8, zorder=0)
        for r in range(12): ax.axhline(r, color='#f0efec', lw=0.8, zorder=0)
        ax.set_yticks(range(12)); ax.set_yticklabels([f'({P[x][0]},{P[x][1]})' for x in rows], fontsize=6.8)
        ax.set_xticks(range(15)); ax.set_xticklabels([gl(g) for g in cols], rotation=90, fontsize=6.0, family='DejaVu Sans Mono')
        ax.set_xlim(-0.7, 14.7); ax.set_ylim(11.7, -0.7)
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.tick_params(length=0)
        ax.set_title(('(a) standard links' if not mixed else '(b) MBHTC') + f': {len(used)} groups', loc='left', fontsize=8)
        ax.set_xlabel('neighbouring group', fontsize=7.4)
    axs[0].set_ylabel('node of group 0000', fontsize=7.4)
    for k_, h in enumerate(LTN): axs[1].scatter([], [], color=LT[k_], s=40, label=h)
    fig.legend(*axs[1].get_legend_handles_labels(), loc='lower center', bbox_to_anchor=(0.5, -0.06), ncol=4, frameon=False, handletextpad=0.2, columnspacing=1.2, fontsize=7.2)
    fig.tight_layout(w_pad=0.8, rect=(0, 0.06, 1, 1)); save(fig, 'fig_shape')
# ================================================================== Fig: cubes in basis coordinates
def q4pos(c):
    sq = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}
    x, y = sq[c & 3]; inner = c >> 2 & 1; s = 0.42 if inner else 1.0; off = 0.29 if inner else 0.0
    return (off + s * x + (c >> 3 & 1) * 1.6, off + s * y)
def coord_labels(vecs):
    out = []
    for c in range(16):
        g = 0
        for k_ in range(4):
            if c >> k_ & 1: g ^= vecs[k_]
        out.append(gl(g))
    return out
def draw_q4(ax, labels, ecol, fs=7.0, lw=1.2, hl=None):
    for c in range(16):
        for k_ in range(4):
            d = c ^ (1 << k_)
            if c < d:
                pa, pb = q4pos(c), q4pos(d); ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=ecol[k_], lw=lw, zorder=1, solid_capstyle='round')
    for c in range(16):
        p = q4pos(c); fc = (hl or {}).get(c, 'white')
        ax.add_patch(FancyBboxPatch((p[0] - 0.16, p[1] - 0.07), 0.32, 0.14, boxstyle='round,pad=0.0,rounding_size=0.04', fc=fc, ec=INK2, lw=0.6, zorder=3))
        ax.text(p[0], p[1], labels[c], ha='center', va='center', fontsize=fs, family='DejaVu Sans Mono', zorder=4, color='white' if fc == BLUE else INK)
    ax.set_xlim(-0.25, 2.85); ax.set_ylim(-0.15, 1.15); clean(ax)
if want('fig_views'):
    fig, axs = plt.subplots(2, 1, figsize=(W, 3.4))
    views = [([1, 2, 4, 8], '(a) standard group links, used by all 12 nodes', [GREY] * 4), (B[IX[(0, 1)]], '(b) MBHTC, pair $\\{(0,1),(1,0)\\}$', LT)]
    for ax, (vecs, t, col) in zip(axs, views):
        draw_q4(ax, coord_labels(vecs), col, hl={0: BLUE}, fs=6.4); ax.set_title(t, loc='left', fontsize=8)
    for k_, h in enumerate(LTN): axs[1].plot([], [], color=LT[k_], lw=1.8, label=h)
    axs[1].legend(loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=4, frameon=False, handlelength=1.4, fontsize=7.2)
    fig.tight_layout(h_pad=0.6); save(fig, 'fig_views')
# ================================================================== Fig: routing example
if want('fig_route'):
    def bfs(src, bases):
        n = 12; N = n << m; par = [-1] * N; d = [-1] * N; d[src] = 0; q = deque([src])
        while q:
            u = q.popleft(); g, i = divmod(u, n)
            for v in [g * n + j for j in CELL[i]] + [(g ^ b) * n + BAR[i] for b in bases[i]]:
                if d[v] < 0: d[v] = d[u] + 1; par[v] = u; q.append(v)
        return d, par
    src = IX[(0, 1)]; dist, par = bfs(src, B); SD, _ = bfs(src, [[1, 2, 4, 8]] * 12)
    t = max(range(12 << m), key=lambda v: (SD[v] - dist[v], SD[v], -v)); path = [t]
    while path[-1] != src: path.append(par[path[-1]])
    path = path[::-1]
    fig, ax = plt.subplots(figsize=(W, 1.5)); ax.axis('off'); n_ = len(path); sp = 1.75
    for k_, v in enumerate(path):
        g, x = divmod(v, 12); xx = k_ * sp
        ax.add_patch(FancyBboxPatch((xx - 0.5, -0.32), 1.0, 0.64, boxstyle='round,pad=0.02,rounding_size=0.12', fc=PALE if k_ in (0, n_ - 1) else 'white', ec=INK2, lw=0.7))
        ax.text(xx, 0.1, gl(g), ha='center', va='center', fontsize=8.2, family='DejaVu Sans Mono'); ax.text(xx, -0.15, f'({P[x][0]},{P[x][1]})', ha='center', va='center', fontsize=7.8, color=INK2)
        if k_:
            g0, x0 = divmod(path[k_ - 1], 12); col, txt = INK2, 'cell\nlink'
            if g0 != g: kk = B[x0].index(g0 ^ g); col = LT[kk]; txt = 'flip\n' + bset(g0 ^ g)
            ax.annotate('', xy=(xx - 0.54, -0.05), xytext=(xx - sp + 0.54, -0.05), arrowprops=dict(arrowstyle='-|>', color=col, lw=1.5, mutation_scale=9))
            ax.text(xx - sp / 2, 0.24, txt, ha='center', va='center', fontsize=6.9, color=col, linespacing=1.0)
    ax.set_xlim(-0.6, (n_ - 1) * sp + 0.6); ax.set_ylim(-0.42, 0.5)
    ax.set_title(f'A shortest path of {n_-1} hops in MBHTC(4); with standard group links the same\npair is {SD[t]} hops apart (box: group label and cell node)', loc='left')
    save(fig, 'fig_route')
# ================================================================== Fig: one-to-all
PR.CELL_O2A, PR.CELL_A2A, PER = PR.cell_schedules()
if want('fig_o2a'):
    src = IX[(0, 1)]; inf = {(0, src): 0}; parent = {}
    for st, b in enumerate(B[src]):
        for (g, x), s0 in list(inf.items()): new = (g ^ b, BAR[x]); inf[new] = st + 1; parent[new] = ((g, x), st)
    children = {}
    for c, (p_, st) in parent.items(): children.setdefault(p_, []).append((st, c))
    ypos = {}; cnt = [0]
    def place(v):
        ch = sorted(children.get(v, []))
        if not ch: ypos[v] = cnt[0]; cnt[0] += 1; return
        for st, c in ch: place(c)
        ypos[v] = min(ypos[c] for _, c in ch)
    place((0, src))
    fig = plt.figure(figsize=(W, 2.9)); ax = fig.add_axes([0.0, 0.0, 0.56, 0.86]); ax.axis('off')
    X = lambda v: inf[v] * 1.22
    for c, (p_, st) in parent.items():
        x0, y0, x1, y1 = X(p_), -ypos[p_], X(c), -ypos[c]
        ax.plot([x0 + 0.42, x0 + 0.62, x0 + 0.62, x1 - 0.42], [y0, y0, y1, y1], color=LT[st], lw=1.6, solid_joinstyle='round', zorder=1)
    for v in inf:
        g, x = v; xx, yy = X(v), -ypos[v]
        ax.add_patch(FancyBboxPatch((xx - 0.42, yy - 0.36), 0.84, 0.72, boxstyle='round,pad=0.0,rounding_size=0.15', fc=BLUE if v == (0, src) else 'white', ec=INK2, lw=0.6, zorder=3))
        ax.text(xx, yy, f'{gl(g)}·{lab(x)}', ha='center', va='center', fontsize=5.9, family='DejaVu Sans Mono', color='white' if v == (0, src) else INK, zorder=4)
    for s_ in range(5): ax.text(s_ * 1.25, 1.0, 'source' if s_ == 0 else f'step {s_}', ha='center', va='center', fontsize=7.0, color=INK2 if s_ == 0 else LT[s_ - 1], weight='bold')
    ax.set_xlim(-0.5, 5.5); ax.set_ylim(-cnt[0] + 0.4, 1.5)
    
    ax.set_title('(a) steps 1–4 (box: group · node)', loc='left', fontsize=8)
    ax2 = fig.add_axes([0.55, 0.14, 0.45, 0.72]); clean(ax2)
    sched = PR.cell_o2a_from(src); draw_cell(ax2, fill={src: BLUE}, nr=0.1, fs=5.6)
    for t_, st in enumerate(sched):
        for a, b in st:
            pa, pb = cpos(a), cpos(b)
            ax2.add_patch(FancyArrowPatch(pa, pb, arrowstyle='-|>', mutation_scale=8, color=LT[t_], lw=1.6, shrinkA=6, shrinkB=6, zorder=2))
    ax2.set_xlim(-1.75, 1.75); ax2.set_ylim(-1.15, 1.45)
    for t_ in range(4): ax2.plot([], [], color=LT[t_], lw=2, label=f'step {5 + t_}: {len(sched[t_])} new')
    ax2.legend(loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=2, frameon=False, handlelength=1.2, fontsize=6.6, columnspacing=0.6)
    ax2.set_title('(b) steps 5–8', loc='left', fontsize=8)
    
    save(fig, 'fig_o2a')
# ================================================================== Fig: all-to-all
if want('fig_a2a_cell') or want('fig_a2a_group'):
    fig = plt.figure(figsize=(W, 1.45))
    for t_, (mt, d_) in enumerate(zip(PR.CELL_A2A, PER)):
        a_ = fig.add_axes([0.0 + t_ * 0.2, 0.0, 0.19, 0.78]); clean(a_)
        draw_cell(a_, labels=False, nr=0.11, lw=0.7)
        for a, b in mt:
            pa, pb = cpos(a), cpos(b); a_.plot([pa[0], pb[0]], [pa[1], pb[1]], color=BLUE, lw=3.0, zorder=2, solid_capstyle='round')
        a_.set_xlim(-1.5, 1.5); a_.set_ylim(-1.0, 1.4)
        a_.set_title(f'step {t_+1} (max {d_})', fontsize=7.2, loc='center')
    save(fig, 'fig_a2a_cell')
    fig = plt.figure(figsize=(W, 2.3)); axq = fig.add_axes([0.0, 0.2, 1.0, 0.8]); vecs = B[IX[(0, 1)]]
    draw_q4(axq, coord_labels(vecs), LT, fs=6.4)
    for k_ in range(4): axq.plot([], [], color=LT[k_], lw=2.2, label=f'step {6+k_}: flip {bset(vecs[k_])}, messages {12*2**k_}→{24*2**k_}')
    axq.legend(loc='upper center', bbox_to_anchor=(0.5, 0.04), ncol=2, frameon=False, handlelength=1.4, columnspacing=1.2, fontsize=7.2)
    save(fig, 'fig_a2a_group')
# ================================================================== Fig: 3D view (own painter's-algorithm projection)
def proj(pts, az, el):
    a, e = math.radians(az), math.radians(el)
    Rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, math.cos(e), -math.sin(e)], [0, math.sin(e), math.cos(e)]])
    q = (Rx @ Rz @ np.asarray(pts, float).T).T
    return q[:, [0, 2]], q[:, 1]          # screen (x, z-up), depth (y: larger = farther)
if want('fig_3d'):
    V = {0: np.array([1, 1, 1.]), 1: np.array([1, -1, -1.]), 2: np.array([-1, 1, -1.]), 3: np.array([-1, -1, 1.])}
    def p3(x): i, j = P[x]; return (2 * V[i] + V[j]) / 3
    TC = {0: '#cfe1f7', 1: '#fbd9c9', 2: '#e2daf4', 3: '#d1efe2'}
    fig = plt.figure(figsize=(W, 2.3))
    # (b), (c) MBHTC(3): 8 groups at the corners of a cube
    m3 = 3; e3 = MB.load()[m3]; B3 = MB.bases(m3, e3['C'], e3['parts']); x0 = IX[(0, 1)]
    for p_, (vecs, ttl) in enumerate((([1, 2, 4], '(a) standard group links'), (B3[x0], '(b) MBHTC(3)'))):
        a3 = fig.add_axes([0.0 + p_ * 0.5, 0.0, 0.5, 0.86]); clean(a3); az, el = -32, 18
        corner = lambda g: 4.0 * np.array([g & 1, g >> 1 & 1, g >> 2 & 1], float)
        gl3 = {}
        for g in range(8):
            o = corner(g); P3 = np.array([o + 0.55 * p3(x) for x in range(12)]); gl3[g] = P3
        allp = np.vstack(list(gl3.values())); cen2, _ = proj([[2, 2, 2]], az, el)
        # cube frame
        items = []
        for g in range(8):
            s2, d2 = proj(gl3[g], az, el); items.append((float(np.mean(d2)), g, s2))
        cols3 = [BLUE, ORANGE, PURPLE]; segs = []
        for k_, b in enumerate(vecs):
            for g in range(8):
                h = g ^ b
                if g < h:
                    s2, _ = proj([gl3[g][x0], gl3[h][BAR[x0]]], az, el); a3.plot(s2[:, 0], s2[:, 1], color=cols3[k_], lw=1.6, zorder=4); segs.append(s2)
        glyph_boxes = []
        for dep_, g, s2 in sorted(items, reverse=True):
            for i in range(4):
                tri = [IX[(i, j)] for j in range(4) if j != i]; a3.fill(s2[tri, 0], s2[tri, 1], color=TC[i], ec=GREY, lw=0.4, zorder=2)
            for x in range(12):
                if P[x][0] < P[x][1]: a3.plot(s2[[x, BAR[x]], 0], s2[[x, BAR[x]], 1], color=LGREY, lw=0.5, zorder=2)
            a3.scatter(s2[[x0, BAR[x0]], 0], s2[[x0, BAR[x0]], 1], s=14, color=INK, zorder=5)
            glyph_boxes.append((s2[:, 0].min(), s2[:, 1].min(), s2[:, 0].max(), s2[:, 1].max()))
        placed = []
        def hits(c, w=0.62, h=0.34):
            bx = (c[0] - w, c[1] - h, c[0] + w, c[1] + h); n_ = 0
            for s2 in segs:
                for tt in np.linspace(0, 1, 40):
                    q = s2[0] + tt * (s2[1] - s2[0])
                    if bx[0] < q[0] < bx[2] and bx[1] < q[1] < bx[3]: n_ += 1; break
            for gb in glyph_boxes + placed:
                if bx[0] < gb[2] and gb[0] < bx[2] and bx[1] < gb[3] and gb[1] < bx[3]: n_ += 1
            return n_, bx
        for dep_, g, s2 in sorted(items, reverse=True):
            c2 = s2.mean(axis=0); best = None
            for r_ in (1.25, 1.55, 1.9):
                for k in range(16):
                    a_ = 2 * math.pi * k / 16; c = c2 + r_ * np.array([math.cos(a_), math.sin(a_)]); n_, bx = hits(c)
                    if best is None or (n_, r_) < (best[0], best[1]): best = (n_, r_, c, bx)
            placed.append(best[3])
            a3.text(*best[2], gl(g, 3), ha='center', va='center', fontsize=6.8, family='DejaVu Sans Mono', color=INK, zorder=7)
        a3.set_xlim(allp.min() - 2.5, allp.max() + 1); a3.autoscale_view()
        a3.set_title(ttl, loc='left', fontsize=8.2)
        a3.relim(); a3.autoscale()
        lo, hi = a3.get_xlim(); a3.set_xlim(lo - 0.6, hi + 0.6); lo, hi = a3.get_ylim(); a3.set_ylim(lo - 0.6, hi + 0.6)
    save(fig, 'fig_3d')
# ================================================================== results
STY = {'MBHTC': (BLUE, 'o', 2.0), 'HHC': (ORANGE, 's', 1.3), 'Crossed cube': (PURPLE, 'D', 1.3), 'Hyper-Petersen': (GREY, '^', 1.0), 'DQ': (GREY, 'v', 1.0), 'Hypercube': (GREY, 'P', 1.0)}
NETS = ('Hypercube', 'DQ', 'Hyper-Petersen', 'Crossed cube', 'HHC', 'MBHTC')
def endlabels(ax, items, x, gap):
    items = sorted(items, key=lambda t: t[1]); ys = []
    for name, y, col in items:
        y2 = max(y, ys[-1] + gap) if ys else y; ys.append(y2)
        ax.text(x, y2, name, color=col, fontsize=7.6, va='center', weight='bold' if name == 'MBHTC' else 'normal')
def mk(ax, net, xs, ys, **kw):
    col, m_, lw = STY[net]; ax.plot(xs, ys, color=col, marker=m_, ms=4.5 if net == 'MBHTC' else 4, lw=lw, mfc=col if net == 'MBHTC' else 'white', mew=1.1, zorder=3 if net == 'MBHTC' else 2, **kw)
def lens(ax, rect, xlim, ylim, loc_xy=None, logx=False, logy=False):
    """focus lens: zoomed inset of the region (xlim, ylim), drawn at rect (axes fraction) with connectors"""
    ins = ax.inset_axes(rect); ins.set_xlim(*xlim); ins.set_ylim(*ylim)
    if logx: ins.set_xscale('log', base=2)
    if logy: ins.set_yscale('log')
    for sp in ins.spines.values(): sp.set_visible(True); sp.set_color('#9a9996'); sp.set_linewidth(0.8)
    ins.tick_params(labelsize=6.6); ins.grid(True)
    ax.indicate_inset_zoom(ins, edgecolor='#9a9996', alpha=0.9)
    return ins
C = json.load(open('data/curves.json'))
if False and want('res_distance'):   # superseded by figures_results3.py / figures_scale.py
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.45))
    for ax, key, lab_ in ((axs[0], 'D', 'diameter $D$'), (axs[1], 'L', 'average distance $\\bar L$')):
        for net in NETS:
            xs = [r['N'] for r in C[net]]; ys = [r[key] for r in C[net]]; mk(ax, net, xs, ys)
        ax.set_xscale('log', base=2); ax.set_xticks([96, 192, 384, 768, 1536], ['96', '192', '384', '768', '1536']); ax.minorticks_off()
        ax.grid(axis='y'); ax.set_ylabel(lab_, fontsize=7.8); ax.set_xlabel('network size $N$', fontsize=7.8); ax.tick_params(labelsize=7)
    axs[0].set_title('(a) diameter', loc='left', fontsize=8.2); axs[1].set_title('(b) average distance', loc='left', fontsize=8.2)
    for net in NETS[::-1]: mk(axs[1], net, [], [], label=net)
    fig.legend(*axs[1].get_legend_handles_labels(), loc='lower center', ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.07), fontsize=6.9, handlelength=1.6, columnspacing=0.8)
    fig.tight_layout(w_pad=1.2, rect=(0, 0.07, 1, 1)); save(fig, 'res_distance')
CM = json.load(open('data/comm.json')); Ns = sorted(int(n) for n in CM)
if False and want('res_comm_ratio'):   # superseded by figures_results3.py / figures_scale.py
    fig, axs = plt.subplots(2, 2, figsize=(W, 3.7)); axs = axs.ravel()
    panels = (('links', '(a) links'), ('o2o_lat', '(b) one-to-one latency, worst case'), ('o2a_lat', '(c) one-to-all latency'), ('a2a_lat', '(d) all-to-all latency'))
    for ax, (k, t) in zip(axs, panels):
        for net in ('Hypercube', 'DQ', 'Hyper-Petersen', 'Crossed cube', 'HHC'):
            col, m_, lw = STY[net]; ys = [CM[str(n)][net][k] / CM[str(n)]['MBHTC'][k] for n in Ns]
            ax.plot(Ns, ys, color=col, marker=m_, ms=4, lw=lw, mfc='white', mew=1.0)
        ax.axhline(1, color=BLUE, lw=1.8, zorder=1)
        ax.set_xscale('log', base=2); ax.set_xticks([96, 192, 384, 768, 1536], ['96', '192', '384', '768', '1536']); ax.minorticks_off(); ax.grid(axis='y')
        ax.set_title(t, loc='left', fontsize=8.2); ax.tick_params(axis='x', labelsize=6.8)
    for ax in axs[2:]: ax.set_xlabel('network size $N$')
    for ax in axs[::2]: ax.set_ylabel('competitor ÷ MBHTC')
    for net in ('HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube'):
        col, m_, lw = STY[net]; axs[0].plot([], [], color=col, marker=m_, ms=4, lw=lw, mfc='white', label=net)
    axs[0].plot([], [], color=BLUE, lw=1.8, label='MBHTC = 1 (above 1: MBHTC lower)')
    fig.legend(*axs[0].get_legend_handles_labels(), loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.07))
    fig.tight_layout(h_pad=1.3, w_pad=1.0, rect=(0, 0.06, 1, 1)); save(fig, 'res_comm_ratio')
S = json.load(open('data/sim.json'))
CFG = {'single-port': [(96, 'uniform'), (96, 'farthest'), (96, 'hotspot'), (384, 'uniform')], 'all-port': [(96, 'uniform'), (96, 'farthest'), (96, 'hotspot'), (384, 'uniform')]}
if False and want('res_throughput'):   # superseded by figures_results3.py / figures_scale.py
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.5), sharey=True)
    for ax, model in zip(axs, ('single-port', 'all-port')):
        cf = CFG[model]
        for yi, (size, pat) in enumerate(cf):
            row = {s['net']: s for s in S if (s['size'], s['pattern'], s['model']) == (size, pat, model)}; mb = row['MBHTC']['thr']
            vals = [row[n]['thr'] / mb for n in ('HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube')]
            ax.plot([min(vals), max(vals)], [yi, yi], color='#e6e5e1', lw=4, zorder=1, solid_capstyle='round')
            for net in ('HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube'):
                col, m_, _ = STY[net]; full = net in ('HHC', 'Crossed cube')
                ax.scatter(row[net]['thr'] / mb, yi, marker=m_, s=30 if full else 24, facecolor=col if full else 'white', edgecolor=col, lw=1.1, zorder=3)
        ax.axvline(1, color=BLUE, lw=1.6, zorder=2)
        ax.set_yticks(range(4), [f'{p}, {s}' for s, p in cf], fontsize=7); ax.set_ylim(3.5, -0.6); ax.grid(axis='x'); ax.set_xlim(0.55, 1.22); ax.tick_params(axis='x', labelsize=7)
        ax.set_title(f'({"a" if model == "single-port" else "b"}) {model} nodes', loc='left', fontsize=8.2)
        ax.set_xlabel('competitor ÷ MBHTC', fontsize=7.6)
    for net in ('HHC', 'Crossed cube', 'Hyper-Petersen', 'DQ', 'Hypercube'):
        col, m_, _ = STY[net]; full = net in ('HHC', 'Crossed cube'); axs[1].scatter([], [], marker=m_, s=28, facecolor=col if full else 'white', edgecolor=col, lw=1.1, label=net)
    fig.legend(*axs[1].get_legend_handles_labels(), loc='lower center', ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.07), handletextpad=0.2, fontsize=7, columnspacing=0.9)
    fig.tight_layout(w_pad=1.0, rect=(0, 0.07, 1, 1)); save(fig, 'res_throughput')
if False and want('res_latency_load'):   # superseded by figures_results3.py / figures_scale.py
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.7))
    for ax, model, xmax in ((axs[0], 'single-port', 0.45), (axs[1], 'all-port', 3.9)):
        row = {s['net']: s for s in S if (s['size'], s['pattern'], s['model']) == (96, 'uniform', model)}
        for net in NETS:
            pts = [p for p in row[net]['points'] if p[1] < 6.5]; mk(ax, net, [p[0] for p in pts], [p[1] for p in pts])
        ax.set_ylim(1.0, 6.0); ax.set_xlim(0, xmax); ax.grid(axis='y'); ax.tick_params(labelsize=7)
        ax.set_title(f'({"a" if model == "single-port" else "b"}) {model} nodes', loc='left', fontsize=8.2)
        ax.set_xlabel('offered load (msg/node/ms)', fontsize=7.6)
        lim = (0.0, 0.16, 1.15, 1.75) if model == 'single-port' else (0.0, 1.2, 1.15, 1.75)
        ins = lens(ax, [0.08, 0.5, 0.5, 0.46], lim[:2], lim[2:]); ins.tick_params(labelsize=5.8)
        for net in NETS:
            pts = [p for p in row[net]['points'] if p[0] <= lim[1] * 1.05]; mk(ins, net, [p[0] for p in pts], [p[1] for p in pts])
    axs[0].set_ylabel('mean latency (ms)', fontsize=7.8)
    for net in NETS[::-1]: mk(axs[1], net, [], [], label=net)
    fig.legend(*axs[1].get_legend_handles_labels(), loc='lower center', ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.07), fontsize=6.9, handlelength=1.6, columnspacing=0.8)
    fig.tight_layout(w_pad=1.0, rect=(0, 0.07, 1, 1)); save(fig, 'res_latency_load')
if False and want('fig_sim_vs_calc'):   # superseded by figures_results3.py / figures_scale.py
    O = json.load(open('o2o_check.json')); BAS = MB.load(); HOP, TS = 401e-6, 55e-6
    def queue(r):
        L = BAS[r['m']]['L']; lam = r['rate'] * 1e3; deg = r['m'] + 3
        rho = lam * L * HOP * (1 if r['model'] == 'single-port' else 1 / deg); Wt = (2 if r['model'] == 'single-port' else 1) * rho * HOP / (2 * (1 - rho))
        return 1e3 * (TS + L * (HOP + Wt))
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.6))
    for p_, (a, model) in enumerate(zip(axs, ('single-port', 'all-port'))):
        for mm, col in ((3, BLUE), (4, ORANGE), (5, PURPLE)):
            rs = sorted([r for r in O if r['m'] == mm and r['model'] == model], key=lambda r: r['rate'])
            x = [r['rate'] for r in rs]; xs = np.linspace(min(x), max(x), 60); tm = dict(rs[0]); q = []
            for v in xs: tm['rate'] = v; q.append(queue(tm))
            a.plot(xs, q, color=col, lw=1.2); a.axhline(rs[0]['formula'], color=col, lw=0.8, ls=(0, (3, 2)), alpha=0.85)
            a.errorbar(x, [r['sim'] for r in rs], yerr=[r['ci95'] for r in rs], fmt='o', ms=3.6, mfc='white', mec=col, ecolor=col, mew=1.1, lw=0.8, capsize=1.5, label=f'N = {12 << mm}')
        a.grid(axis='y'); a.tick_params(labelsize=7); a.set_xlabel('offered load (msg/node/ms)', fontsize=7.6)
        a.set_title(f'({"a" if p_ == 0 else "b"}) {model} nodes', loc='left', fontsize=8.2)
    axs[0].set_ylabel('one-to-one latency (ms)', fontsize=7.8)
    axs[0].legend(loc='upper left', frameon=False, fontsize=7)
    fig.tight_layout(w_pad=1.0); save(fig, 'fig_sim_vs_calc')
bad = {k: len(v) for k, v in ISSUES.items() if v}
print('layout issues:', bad if bad else 'none')
