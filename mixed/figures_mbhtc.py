"""Structure and communication figures of MBHTC(4) (N = 192): planar cell, wiring rule, the shape around one group,
cubes in basis coordinates, a routing example, one-to-all as a tree, all-to-all."""
import math, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Circle
from collections import deque
import mbhtc as MB
from mbhtc import P, IX, CELL, BAR, cell_nbrs, H_OF
import properties as PR
BLUE, ORANGE, PURPLE, AQUA, GREY, LGREY, INK, INK2, PALE = '#2a78d6', '#eb6834', '#7a5fc9', '#1baf7a', '#9a9996', '#d5d4d0', '#0b0b0b', '#52514e', '#eef4fc'
LT = [BLUE, ORANGE, PURPLE, AQUA]
plt.rcParams.update({'font.size': 8.5, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})
m = 4; E = MB.load()[m]; B = MB.bases(m, E['C'], E['parts']); G = 1 << m
def bset(b): return '{' + ','.join(str(c) for c in range(4) if b >> c & 1) + '}'
def gl(g): return ''.join(str(g >> c & 1) for c in range(4))
def lab(x): return f'{P[x][0]}{P[x][1]}'
def save(fig, name):
    fig.savefig(f'figures/{name}.pdf', bbox_inches='tight'); fig.savefig(f'figures/{name}.png', dpi=220, bbox_inches='tight'); plt.close(fig)
def clean(ax): ax.set_aspect('equal'); ax.axis('off')
# ---------- planar cell layout
CEN = {3: (0.0, 0.0), 0: (0.0, 1.0), 1: (math.cos(math.radians(210)), math.sin(math.radians(210))), 2: (math.cos(math.radians(330)), math.sin(math.radians(330)))}
def _dir(i, j):
    ci = CEN[i]
    if i == 3: return math.atan2(CEN[j][1], CEN[j][0])
    inward = math.atan2(-ci[1], -ci[0])
    if j == 3: return inward
    a1, a2 = inward + 2 * math.pi / 3, inward - 2 * math.pi / 3; cj = CEN[j]
    gap = lambda a: math.hypot(ci[0] + math.cos(a) - cj[0], ci[1] + math.sin(a) - cj[1])
    return a1 if gap(a1) < gap(a2) else a2
def cpos(x, s=1.0, o=(0, 0), r=0.27):
    i, j = P[x]; a = _dir(i, j); ci = CEN[i]
    return (o[0] + s * (ci[0] + r * math.cos(a)), o[1] + s * (ci[1] + r * math.sin(a)))
def draw_cell(ax, s=1.0, o=(0, 0), labels=True, nr=0.095, lw=1.0, fill=None, fs=7, alpha=1.0, ec=INK2):
    for a in range(12):
        for b in CELL[a]:
            if a < b:
                pa, pb = cpos(a, s, o), cpos(b, s, o); cross = b == BAR[a]
                ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=GREY if cross else INK2, lw=lw, ls=(0, (3, 2)) if cross else '-', zorder=1, alpha=alpha, solid_capstyle='round')
    for x in range(12):
        p = cpos(x, s, o); fc = (fill or {}).get(x, 'white')
        ax.add_patch(Circle(p, nr * s, fc=fc, ec=ec, lw=0.8, zorder=3, alpha=alpha))
        if labels: ax.text(p[0], p[1], lab(x), ha='center', va='center', fontsize=fs, zorder=4, color='white' if fc not in ('white', PALE) else INK)
# =========================================================== Fig: cell and wiring rule
fig = plt.figure(figsize=(7.3, 3.2)); ax = fig.add_axes([0.0, 0.03, 0.43, 0.9]); clean(ax)
draw_cell(ax, nr=0.1, fs=7)
for c, (x0, y0) in CEN.items():
    off = (0.52, 0.18) if c == 0 else (-0.2, -0.47) if c == 1 else (0.2, -0.47) if c == 2 else (0.0, 0.035)
    ax.text(x0 + off[0], y0 + off[1], f'triangle {c}', ha='center', va='center', fontsize=5.6 if c == 3 else 7.2, color=INK2, style='italic')
ax.plot([], [], color=INK2, lw=1, label='triangle link'); ax.plot([], [], color=GREY, lw=1, ls=(0, (3, 2)), label='pair link $(i,j)$–$(j,i)$')
ax.legend(loc='lower center', bbox_to_anchor=(0.5, -0.12), fontsize=7, frameon=False, ncol=2, handlelength=1.8)
ax.set_title('(a) cell: truncated tetrahedron, node $(i,j)$', fontsize=8.3, loc='left')
ax2 = fig.add_axes([0.47, 0.03, 0.53, 0.9]); ax2.axis('off'); ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
ax2.set_title('(b) group links of the pair $\\{(i,j),(j,i)\\}$', fontsize=8.3, loc='left')
hdr = ['pair', 'all but $k$', 'all but $l$', '$\\{j,k\\}$', '$\\{i,l\\}$']; xs = [0.0, 0.25, 0.44, 0.63, 0.80]
for k_, h in enumerate(hdr): ax2.text(xs[k_], 0.9, h, fontsize=7.6, weight='bold', color=INK2 if k_ == 0 else LT[k_ - 1])
pairs = [x for x in range(12) if P[x][0] < P[x][1]]
for r, x in enumerate(pairs):
    y = 0.8 - r * 0.105; i, j = P[x]
    ax2.add_patch(FancyBboxPatch((-0.01, y - 0.03), 1.0, 0.08, boxstyle='round,pad=0.0,rounding_size=0.02', fc='#f6f6f4' if r % 2 == 0 else 'white', ec='none'))
    ax2.text(xs[0], y, f'({i},{j}), ({j},{i})', fontsize=7.5, color=INK)
    for k_, b in enumerate(B[x]): ax2.text(xs[k_ + 1], y, bset(b), fontsize=7.6, color=LT[k_], family='DejaVu Sans Mono')
ax2.text(0.0, 0.08, 'Bit $c$ of the 4-bit group label belongs to triangle $c$. Node $(g,(i,j))$ is joined to\n'
         '$(g\\oplus s,(j,i))$ for each set $s$ of bits shown; $k,l$ are the other two triangles,\nordered so that $(i,j,k,l)$ is an even permutation. Both nodes of a pair share the sets.', fontsize=6.9, color=INK2, va='top')
save(fig, 'fig_cell_rule')
# =========================================================== Fig: where the group links of one group go (dot matrix, no crossings)
fig, axs = plt.subplots(1, 2, figsize=(7.3, 3.0), sharey=True)
cols = sorted(range(1, 16), key=lambda g: (bin(g).count('1'), [g >> c & 1 for c in range(4)][::-1]))
rows = sorted(range(12), key=lambda x: P[x])
for p_, mixed in enumerate((False, True)):
    ax = axs[p_]; used = set()
    for r, x in enumerate(rows):
        for k_, b in enumerate(B[x] if mixed else [1, 2, 4, 8]):
            c = cols.index(b); used.add(b)
            ax.scatter(c, r, s=46, color=LT[k_] if mixed else GREY, zorder=3, edgecolor='white', lw=0.6)
    for c in range(15):
        ax.axvline(c, color='#f0efec', lw=0.8, zorder=0)
    for r in range(12): ax.axhline(r, color='#f0efec', lw=0.8, zorder=0)
    ax.set_xticks(range(15)); ax.set_xticklabels([gl(g) for g in cols], rotation=90, fontsize=6.2, family='DejaVu Sans Mono')
    ax.set_yticks(range(12)); ax.set_yticklabels([f'({P[x][0]},{P[x][1]})' for x in rows], fontsize=6.8)
    ax.set_xlim(-0.7, 14.7); ax.set_ylim(11.6, -0.6)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.tick_params(length=0)
    ax.set_title(('(a) standard group links' if not mixed else '(b) MBHTC') + f': {len(used)} groups reached', fontsize=8.3, loc='left')
    ax.set_xlabel('neighbouring group $g \\oplus s$ of group 0000', fontsize=7.4, color=INK2)
axs[0].set_ylabel('node of group 0000', fontsize=7.4, color=INK2)
for k_, h in enumerate(['all but $k$', 'all but $l$', '$\\{j,k\\}$', '$\\{i,l\\}$']): axs[1].scatter([], [], color=LT[k_], s=40, label=h)
axs[1].legend(loc='upper center', bbox_to_anchor=(0.5, -0.33), ncol=4, fontsize=6.9, frameon=False, handletextpad=0.2, columnspacing=1.0)
fig.tight_layout(w_pad=1.5); save(fig, 'fig_shape')
# =========================================================== Fig: every column pair sees a 4-cube in its own basis
def q4pos(c):
    """tesseract drawing: two cubes side by side; bits 0,1,2 inside a cube (square in square), bit 3 = which cube"""
    sq = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}
    x, y = sq[c & 3]; inner = c >> 2 & 1; s = 0.42 if inner else 1.0; off = 0.29 if inner else 0.0
    px, py = off + s * x, off + s * y
    return (px + (c >> 3 & 1) * 1.55, py)
def draw_q4(ax, vecs, labels, ecol, fs=5.4, hl=None, step_lbl=None):
    for c in range(16):
        for k_ in range(4):
            d = c ^ (1 << k_)
            if c < d:
                pa, pb = q4pos(c), q4pos(d)
                ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=ecol[k_], lw=1.0, zorder=1, solid_capstyle='round', alpha=0.95)
    for c in range(16):
        p = q4pos(c); fc = (hl or {}).get(c, 'white')
        ax.add_patch(FancyBboxPatch((p[0] - 0.15, p[1] - 0.065), 0.30, 0.13, boxstyle='round,pad=0.0,rounding_size=0.04', fc=fc, ec=INK2, lw=0.55, zorder=3))
        ax.text(p[0], p[1], labels[c], ha='center', va='center', fontsize=fs, family='DejaVu Sans Mono', zorder=4, color='white' if fc == BLUE else INK)
    ax.set_xlim(-0.2, 2.75); ax.set_ylim(-0.2, 1.2); clean(ax)
def coord_labels(vecs):
    out = []
    for c in range(16):
        g = 0
        for k_ in range(4):
            if c >> k_ & 1: g ^= vecs[k_]
        out.append(gl(g))
    return out
fig, axs = plt.subplots(1, 3, figsize=(7.3, 1.75))
views = [([1, 2, 4, 8], '(a) standard group links (all 12 nodes)', [GREY] * 4),
         (B[IX[(0, 1)]], '(b) pair $\\{(0,1),(1,0)\\}$', LT), (B[IX[(2, 3)]], '(c) pair $\\{(2,3),(3,2)\\}$', LT)]
for ax, (vecs, t, col) in zip(axs, views):
    draw_q4(ax, vecs, coord_labels(vecs), col, fs=4.3); ax.set_title(t, fontsize=7.6, loc='left')
for k_, h in enumerate(['all but $k$', 'all but $l$', '$\\{j,k\\}$', '$\\{i,l\\}$']): axs[2].plot([], [], color=LT[k_], lw=1.6, label=h)
fig.legend(*axs[2].get_legend_handles_labels(), loc='lower center', bbox_to_anchor=(0.5, -0.1), ncol=4, fontsize=6.8, frameon=False, handlelength=1.3, columnspacing=0.8)
fig.tight_layout(w_pad=0.6); save(fig, 'fig_views')
# =========================================================== Fig: routing example
W = PR.weights(m, B)
def bfs_parent(src):
    n = 12; N = n << m; par = [-1] * N; dist = [-1] * N; dist[src] = 0; q = deque([src])
    while q:
        u = q.popleft(); g, i = divmod(u, n)
        nb = [g * n + j for j in CELL[i]] + [(g ^ b) * n + BAR[i] for b in B[i]]
        for v in nb:
            if dist[v] < 0: dist[v] = dist[u] + 1; par[v] = u; q.append(v)
    return dist, par
src = IX[(0, 1)]; dist, par = bfs_parent(src)
def std_dist(t):
    # standard (crossed) group links: XHTC-style distance computed by BFS on the standard-basis network
    return SD[t]
Bs = [[1, 2, 4, 8]] * 12
def bfs_std():
    n = 12; N = n << m; d = [-1] * N; d[src] = 0; q = deque([src])
    while q:
        u = q.popleft(); g, i = divmod(u, n)
        for v in [g * n + j for j in CELL[i]] + [(g ^ b) * n + BAR[i] for b in Bs[i]]:
            if d[v] < 0: d[v] = d[u] + 1; q.append(v)
    return d
SD = bfs_std()
t = max(range(12 << m), key=lambda v: (SD[v] - dist[v], SD[v], -v))
path = [t]
while path[-1] != src: path.append(par[path[-1]])
path = path[::-1]
fig, ax = plt.subplots(figsize=(7.3, 1.45)); ax.axis('off'); n_ = len(path); sp = 1.7
for k_, v in enumerate(path):
    g, x = divmod(v, 12); xx = k_ * sp
    ax.add_patch(FancyBboxPatch((xx - 0.5, -0.27), 1.0, 0.54, boxstyle='round,pad=0.02,rounding_size=0.12', fc=PALE if k_ in (0, n_ - 1) else 'white', ec=INK2, lw=0.7))
    ax.text(xx, 0.08, gl(g), ha='center', fontsize=7.6, family='DejaVu Sans Mono'); ax.text(xx, -0.15, f'({P[x][0]},{P[x][1]})', ha='center', fontsize=7.4, color=INK2)
    if k_:
        g0, x0 = divmod(path[k_ - 1], 12); col, txt = INK2, 'cell link'
        if g0 != g:
            kk = B[x0].index(g0 ^ g); col = LT[kk]; txt = 'flip ' + bset(g0 ^ g)
        ax.annotate('', xy=(xx - 0.52, 0), xytext=(xx - sp + 0.52, 0), arrowprops=dict(arrowstyle='-|>', color=col, lw=1.5, mutation_scale=9))
        ax.text(xx - sp / 2, 0.11, txt, ha='center', fontsize=6.4, color=col)
ax.set_xlim(-0.6, (n_ - 1) * sp + 0.6); ax.set_ylim(-0.42, 0.42)
ax.set_title(f'A shortest path of {n_-1} hops; with standard group links the same pair is {SD[t]} hops apart', fontsize=8, loc='left')
save(fig, 'fig_route')
# =========================================================== Fig: one-to-all as a tree + cell phase
PR.CELL_O2A, PR.CELL_A2A, per = PR.cell_schedules()
inf = {(0, src): 0}; parent = {}
for st, b in enumerate(B[src]):
    for (g, x), s0 in list(inf.items()):
        if True: new = (g ^ b, BAR[x]); inf[new] = st + 1; parent[new] = ((g, x), st)
children = {}
for c, (p_, st) in parent.items(): children.setdefault(p_, []).append((st, c))
ypos = {}; cnt = [0]
def place(v):
    ch = sorted(children.get(v, []))
    if not ch: ypos[v] = cnt[0]; cnt[0] += 1; return
    for st, c in ch: place(c)
    ypos[v] = min(ypos[c] for _, c in ch)
place((0, src))
fig = plt.figure(figsize=(7.3, 4.0)); ax = fig.add_axes([0.0, 0.0, 0.52, 0.9]); ax.axis('off')
X = lambda v: inf[v] * 1.05
for c, (p_, st) in parent.items():
    x0, y0, x1, y1 = X(p_), -ypos[p_], X(c), -ypos[c]
    ax.plot([x0 + 0.36, x0 + 0.5, x0 + 0.5, x1 - 0.36], [y0, y0, y1, y1], color=LT[st], lw=1.5, solid_joinstyle='round', zorder=1)
for v in inf:
    g, x = v; xx, yy = X(v), -ypos[v]
    ax.add_patch(FancyBboxPatch((xx - 0.36, yy - 0.36), 0.72, 0.72, boxstyle='round,pad=0.0,rounding_size=0.15', fc=BLUE if v == (0, src) else 'white', ec=INK2, lw=0.6, zorder=3))
    ax.text(xx, yy, f'{gl(g)}·{lab(x)}', ha='center', va='center', fontsize=6.0, family='DejaVu Sans Mono', color='white' if v == (0, src) else INK, zorder=4)
for s_ in range(5): ax.text(s_ * 1.05, 0.85, 'source' if s_ == 0 else f'step {s_}', ha='center', fontsize=7, color=INK2 if s_ == 0 else LT[s_ - 1], weight='bold')
ax.set_xlim(-0.45, 4.65); ax.set_ylim(-15.6, 1.4)
ax.set_title('(a) steps 1–4: a binomial tree over the group links of\nthe source pair reaches one node in each of the 16 groups\n(label: group · node)', fontsize=7.9, loc='left')
ax2 = fig.add_axes([0.55, 0.06, 0.45, 0.8]); clean(ax2)
sched = PR.cell_o2a_from(src); draw_cell(ax2, nr=0.11, fs=7, fill={src: BLUE})
for t_, st in enumerate(sched):
    for a, b in st:
        pa, pb = cpos(a), cpos(b)
        ax2.add_patch(FancyArrowPatch(pa, pb, arrowstyle='-|>', mutation_scale=9, color=LT[t_], lw=2.0, shrinkA=7.5, shrinkB=7.5, zorder=2))
        ax2.text((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2, str(5 + t_), fontsize=6.8, weight='bold', ha='center', va='center', color=INK,
                 bbox=dict(boxstyle='circle,pad=0.12', fc='white', ec=LT[t_], lw=0.6), zorder=5)
counts = [len(st) for st in sched]
ax2.set_title(f'(b) steps 5–8, in every group at once: the informed node\nreaches the other 11 ({", ".join(map(str, counts))} new nodes per step)', fontsize=7.9, loc='left')
save(fig, 'fig_o2a')
# =========================================================== Fig: all-to-all
fig = plt.figure(figsize=(7.3, 3.6))
for t_, (mt, d_) in enumerate(zip(PR.CELL_A2A, per)):
    a_ = fig.add_axes([0.005 + t_ * 0.198, 0.5, 0.19, 0.36]); clean(a_)
    draw_cell(a_, labels=False, nr=0.1, lw=0.6)
    for a, b in mt:
        pa, pb = cpos(a), cpos(b); a_.plot([pa[0], pb[0]], [pa[1], pb[1]], color=BLUE, lw=2.6, zorder=2, solid_capstyle='round')
    a_.set_title(f'step {t_+1}\nlargest message: {d_}', fontsize=7.2, loc='center')
fig.text(0.01, 0.95, '(a) steps 1–5, in every group at once: exchanges along five perfect matchings of the cell; then every node holds its group\'s 12 messages',
         fontsize=7.9)
axq = fig.add_axes([0.06, 0.0, 0.6, 0.42]); vecs = B[src]
order = vecs
draw_q4(axq, vecs, coord_labels(vecs), [LT[k_] for k_ in range(4)], fs=5.2)
fig.text(0.01, 0.44, '(b) steps 6–9: each column pair exchanges along its basis, one basis vector per step (shown: pair $\\{(0,1),(1,0)\\}$)', fontsize=7.9)
axl = fig.add_axes([0.68, 0.02, 0.32, 0.38]); axl.axis('off')
for k_ in range(4):
    axl.plot([0, 0.12], [0.86 - k_ * 0.16] * 2, color=LT[k_], lw=2); axl.text(0.16, 0.86 - k_ * 0.16, f'step {6+k_}: flip {bset(vecs[k_])}, messages {12 * 2**k_}→{24 * 2**k_}', va='center', fontsize=7)
axl.text(0, 0.08, f'Total: 9 steps; every node receives\n{sum(per)} + 180 = 193 messages = N + 1', fontsize=7.2, color=INK2)
axl.set_xlim(0, 1); axl.set_ylim(0, 1)
save(fig, 'fig_a2a')
print('ok', [ (gl(divmod(v,12)[0]), lab(divmod(v,12)[1])) for v in path], 'per', per)
