"""Message-level (asynchronous single-port) execution of the MBHTC collectives with simulation/netsim.run_schedule,
compared with the closed forms. one-to-all: m+4 steps; all-to-all fast: m+5 steps, N+1 messages received;
all-to-all lean: m+6 steps, N-1 messages received."""
import json, sys, os, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.join(HERE, '..', 'simulation'))
import mbhtc as MB, properties as PR, net as NT
import netsim as S
from mbhtc import P, IX, BAR
TS, TH, TWM = S.TS, S.TH, S.M / S.BW
PR.CELL_O2A, PR.CELL_A2A, PER = PR.cell_schedules()
def lean_cell():
    best = None
    for seq in itertools.product(NT.MATCH, repeat=6):
        ok, per = NT.gossip(seq)
        if ok and (best is None or sum(per) < sum(best[1])): best = (seq, per)
        if best and sum(best[1]) == 11: break
    return [[(IX[a], IX[b]) for a, b in st] for st in best[0]], best[1]
LEAN, LEAN_PER = lean_cell()
def o2a_steps(m, B, src):
    steps = []; inf = {(0, src)}
    for b in B[src]:
        st = [((g, x), (g ^ b, BAR[x])) for g, x in sorted(inf)]; steps.append(st); inf |= {w for _, w in st}
    start = {g: x for g, x in inf}; sch = {x: PR.cell_o2a_from(x) for x in set(start.values())}
    for t in range(4):
        st = []
        for g, x0 in start.items():
            for a, b in sch[x0][t]: st.append(((g, a), (g, b)))
        steps.append(st)
    return steps
def a2a_steps(m, B, cell):
    order = {x: (B[x] if P[x][0] < P[x][1] else B[BAR[x]]) for x in range(12)}
    steps = [[((g, a), (g, b)) for g in range(1 << m) for a, b in st] for st in cell]
    for t in range(m):
        st = []; seen = set()
        for g in range(1 << m):
            for x in range(12):
                if (g, x) in seen: continue
                h = (g ^ order[x][t], BAR[x]); st.append(((g, x), h)); seen |= {(g, x), h}
        steps.append(st)
    return steps
if __name__ == '__main__':
    out = []
    for m, e in sorted(MB.load().items()):
        B = MB.bases(m, e['C'], e['parts']); N = 12 << m; nodes = [(g, x) for g in range(1 << m) for x in range(12)]
        o2a = max(S.run_schedule([[(a, b, 'send') for a, b in st] for st in o2a_steps(m, B, src)], {v: ({'m'} if v == (0, src) else set()) for v in nodes}, None)[0] for src in range(12))
        tf, kf = S.run_schedule([[(a, b, 'xchg') for a, b in st] for st in a2a_steps(m, B, PR.CELL_A2A)], {v: {v} for v in nodes}, None)
        tl, kl = S.run_schedule([[(a, b, 'xchg') for a, b in st] for st in a2a_steps(m, B, LEAN)], {v: {v} for v in nodes}, None)
        assert all(len(k) == N for k in kf.values()) and all(len(k) == N for k in kl.values())
        o2a_an = (m + 4) * (TS + TH + TWM); fast_an = (m + 5) * (TS + TH) + (N + 1) * TWM; lean_an = (m + 6) * (TS + TH) + (N - 1) * TWM
        r = dict(m=m, N=N, o2a=o2a, o2a_an=o2a_an, a2a_fast=tf, a2a_fast_an=fast_an, a2a_lean=tl, a2a_lean_an=lean_an)
        out.append(r); print(f"m={m} N={N}: o2a {o2a*1e3:.4f} ({o2a_an*1e3:.4f}) fast {tf*1e3:.3f} ({fast_an*1e3:.3f}) lean {tl*1e3:.3f} ({lean_an*1e3:.3f})", flush=True)
    json.dump(dict(rows=out, cell_fast_per=PER, cell_lean_per=LEAN_PER), open(os.path.join(HERE, 'collectives_mbhtc.json'), 'w'), indent=1)
