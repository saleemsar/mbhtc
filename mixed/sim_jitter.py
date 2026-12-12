"""Stochastic execution of the MBHTC broadcasting schedules.
Every transfer lasts its nominal time (ts + th + messages * M * tw) multiplied by (1 + e), e uniform in [-a, a] and
independent per transfer (timing variation of real nodes and links, zero mean so that the closed forms use the means).
A transfer starts when both of its nodes are free (asynchronous single-port). a = 0 reproduces the closed forms."""
import json, sys, os, random, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.join(HERE, '..', 'simulation'))
import mbhtc as MB, properties as PR, net as NT
import netsim as S
import collectives as CO
TS, TH, TWM = S.TS, S.TH, S.M / S.BW
LEVELS = (0.0, 0.05, 0.10, 0.20); RUNS = 200
def nominal(steps, holders):
    """list of (a, b, duration) with integer node ids, durations from the message counts of the schedule"""
    idx = {v: i for i, v in enumerate(holders)}; know = {v: set(m) for v, m in holders.items()}; out = []
    for stp in steps:
        for a, b, kind in stp:
            if kind == 'send': k = len(know[a] - know[b]); know[b] |= know[a]
            else:
                k = max(len(know[a] - know[b]), len(know[b] - know[a])); u = know[a] | know[b]; know[a] = u; know[b] = set(u)
            out.append((idx[a], idx[b], TS + TH + k * TWM))
    return out, len(idx)
def replay(tr, n, a, rng):
    free = [0.0] * n; u = rng.uniform
    for x, y, d in tr:
        s = free[x] if free[x] > free[y] else free[y]; e = s + d * (1.0 + u(-a, a)); free[x] = e; free[y] = e
    return max(free)
def summary(v, formula):
    mean = st.fmean(v); ci = 1.96 * st.pstdev(v) / len(v) ** 0.5 if len(v) > 1 else 0.0
    return dict(mean=mean, ci95=ci, p95=sorted(v)[int(0.95 * (len(v) - 1))], formula=formula, gap_pct=100 * (mean - formula) / formula)
rows = []
for m, e in sorted(MB.load().items()):
    B = MB.bases(m, e['C'], e['parts']); N = 12 << m; nodes = [(g, x) for g in range(1 << m) for x in range(12)]
    o2a = [nominal([[(a, b, 'send') for a, b in s_] for s_ in CO.o2a_steps(m, B, src)], {v: ({'m'} if v == (0, src) else set()) for v in nodes})[0] for src in range(12)]
    a2a, n = nominal([[(a, b, 'xchg') for a, b in s_] for s_ in CO.a2a_steps(m, B, CO.LEAN)], {v: {v} for v in nodes})
    f1 = (m + 4) * (TS + TH + TWM); f2 = (m + 6) * (TS + TH) + (N - 1) * TWM
    for a in LEVELS:
        rng = random.Random(1000 * m + int(1000 * a))
        v1 = [replay(o2a[r % 12], N, a, rng) for r in range(RUNS)]; v2 = [replay(a2a, n, a, rng) for r in range(RUNS)]
        r = dict(m=m, N=N, jitter=a, runs=RUNS, o2a=summary(v1, f1), a2a=summary(v2, f2)); rows.append(r)
        print(f"N={N} a={a:.2f}: o2a {1e3*r['o2a']['mean']:.3f}+-{1e3*r['o2a']['ci95']:.3f} ({1e3*f1:.3f}) {r['o2a']['gap_pct']:+.2f}%   a2a {1e3*r['a2a']['mean']:.2f}+-{1e3*r['a2a']['ci95']:.2f} ({1e3*f2:.2f}) {r['a2a']['gap_pct']:+.2f}%", flush=True)
json.dump(rows, open(os.path.join(HERE, 'data', 'jitter.json'), 'w'), indent=1)
