"""Simulated against calculated communication times of MBHTC.
(a) collectives executed message by message vs closed forms (N = 96..1536);
(b) one-to-one mean latency vs offered load: simulation (10 seeds, 95% CI), zero-load formula, M/D/1 extension."""
import json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
BLUE, ORANGE, PURPLE, AQUA, GREY, INK, INK2 = '#2a78d6', '#eb6834', '#7a5fc9', '#1baf7a', '#9a9996', '#0b0b0b', '#52514e'
plt.rcParams.update({'font.size': 8.3, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'axes.edgecolor': '#bdbcb8', 'axes.linewidth': .6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK2})
HOP, TS = 401e-6, 55e-6
C = json.load(open('collectives_mbhtc.json'))['rows']; O = json.load(open('o2o_check.json'))
BAS = {int(k): v for k, v in json.load(open('bases_paired.json')).items()}
def queue(r):
    L = BAS[r['m']]['L']; lam = r['rate'] * 1e3; deg = r['m'] + 3
    rho = lam * L * HOP * (1 if r['model'] == 'single-port' else 1 / deg); W = (2 if r['model'] == 'single-port' else 1) * rho * HOP / (2 * (1 - rho))
    return 1e3 * (TS + L * (HOP + W))
fig = plt.figure(figsize=(7.3, 4.9))
# ---- (a) collectives: one panel, three operations, simulated markers on formula lines (log y)
ax = fig.add_axes([0.07, 0.6, 0.38, 0.33])
N = [r['N'] for r in C]
for key, an, col, lbl in (('o2a', 'o2a_an', BLUE, 'one-to-all'), ('a2a_fast', 'a2a_fast_an', ORANGE, 'all-to-all, fewest steps'), ('a2a_lean', 'a2a_lean_an', PURPLE, 'all-to-all, least data')):
    ax.plot(N, [1e3 * r[an] for r in C], color=col, lw=1.2, zorder=1)
    ax.scatter(N, [1e3 * r[key] for r in C], s=26, facecolor='white', edgecolor=col, lw=1.3, zorder=3, label=lbl)
ax.set_xscale('log', base=2); ax.set_yscale('log'); ax.set_xticks(N, [str(n) for n in N]); ax.minorticks_off()
ax.set_xlabel('network size N'); ax.set_ylabel('completion time (ms)')
ax.legend(fontsize=6.8, frameon=False, loc='upper left', handletextpad=0.3)
ax.set_title('(a) collectives: simulated (circles) on formulas (lines)', fontsize=8, loc='left')
ax2 = fig.add_axes([0.53, 0.6, 0.47, 0.33]); ax2.axis('off')
rows = [['N', 'one-to-one\n(low load)', 'one-to-all', 'all-to-all\n(fewest steps)', 'all-to-all\n(least data)']]
low = {r['N']: r for r in O if r['model'] == 'single-port' and r['rate'] == 0.01}
for r in C:
    gap = lambda a, b: f"{100 * abs(r[a] - r[b]) / r[b]:.0e}%" if abs(r[a] - r[b]) > 1e-15 else '0%'
    rows.append([str(r['N']), f"{low[r['N']]['sim']:.3f} / {low[r['N']]['formula']:.3f}", f"{1e3*r['o2a']:.3f} / {1e3*r['o2a_an']:.3f}", f"{1e3*r['a2a_fast']:.2f} / {1e3*r['a2a_fast_an']:.2f}", f"{1e3*r['a2a_lean']:.2f} / {1e3*r['a2a_lean_an']:.2f}"])
tb = ax2.table(cellText=rows[1:], colLabels=rows[0], loc='center', cellLoc='center', colWidths=[0.1, 0.22, 0.22, 0.24, 0.24])
tb.auto_set_font_size(False); tb.set_fontsize(6.6); tb.scale(1, 1.25)
for (i, j), c in tb.get_celld().items():
    c.set_edgecolor('#e3e2de'); c.set_linewidth(0.5)
    if i == 0: c.set_text_props(weight='bold', color=INK2); c.set_height(c.get_height() * 1.6)
ax2.set_title('simulated / calculated (ms), single-port; one-to-one: mean of 10 seeds', fontsize=7.4, loc='left')
# ---- (b) one-to-one under load
for p_, model in enumerate(('single-port', 'all-port')):
    a = fig.add_axes([0.07 + p_ * 0.49, 0.08, 0.41, 0.38])
    for m, col in ((3, BLUE), (4, ORANGE), (5, PURPLE)):
        rs = sorted([r for r in O if r['m'] == m and r['model'] == model], key=lambda r: r['rate'])
        if not rs: continue
        x = [r['rate'] for r in rs]; xs = np.linspace(min(x), max(x), 60)
        tmpl = dict(rs[0]); q = []
        for v in xs: tmpl['rate'] = v; q.append(queue(tmpl))
        a.plot(xs, q, color=col, lw=1.2)
        a.axhline(rs[0]['formula'], color=col, lw=0.8, ls=(0, (3, 2)), alpha=0.8)
        a.errorbar(x, [r['sim'] for r in rs], yerr=[r['ci95'] for r in rs], fmt='o', ms=4, mfc='white', mec=col, ecolor=col, mew=1.2, lw=0.9, capsize=2, label=f'N = {12 << m}')
    a.set_xlabel('offered load (messages per node per ms)'); a.set_ylabel('mean one-to-one latency (ms)')
    a.set_title(f'({"b" if p_ == 0 else "c"}) one-to-one, {model} nodes', fontsize=8, loc='left')
    if p_ == 0: a.legend(fontsize=6.8, frameon=False, loc='upper left')
    else:
        a.text(0.03, 0.96, 'circles: simulation (95% CI, 10 seeds)\nsolid: formula with M/D/1 waiting\ndashed: zero-load formula', transform=a.transAxes, ha='left', va='top', fontsize=6.6, color=INK2)
fig.savefig('figures/fig_sim_vs_calc.pdf', bbox_inches='tight'); fig.savefig('figures/fig_sim_vs_calc.png', dpi=220, bbox_inches='tight')
print('max collective gap', max(abs(r[a] - r[b]) / r[b] for r in C for a, b in (('o2a', 'o2a_an'), ('a2a_fast', 'a2a_fast_an'), ('a2a_lean', 'a2a_lean_an'))))
