import json, math
import mbhtc as MB, properties as PR
from mbhtc import P, IX, CELL, BAR
PR.CELL_O2A, PR.CELL_A2A, PER = PR.cell_schedules()
CEN = {3: (0.0, 0.0), 0: (0.0, 1.0), 1: (math.cos(math.radians(210)), math.sin(math.radians(210))), 2: (math.cos(math.radians(330)), math.sin(math.radians(330)))}
def _dir(i, j):
    ci = CEN[i]
    if i == 3: return math.atan2(CEN[j][1], CEN[j][0])
    inward = math.atan2(-ci[1], -ci[0])
    if j == 3: return inward
    a1, a2 = inward + 2 * math.pi / 3, inward - 2 * math.pi / 3; cj = CEN[j]
    g = lambda a: math.hypot(ci[0] + math.cos(a) - cj[0], ci[1] + math.sin(a) - cj[1]); return a1 if g(a1) < g(a2) else a2
pos = []
for (i, j) in P:
    a = _dir(i, j); pos.append([round(CEN[i][0] + 0.3 * math.cos(a), 4), round(-(CEN[i][1] + 0.3 * math.sin(a)), 4)])
B = {m: MB.bases(m, e['C'], e['parts']) for m, e in MB.load().items() if m in (3, 4)}
S = json.load(open('data/sim.json'))
paper = {}
for s in S:
    if s['size'] == 96 and s['pattern'] == 'uniform' and s['net'] in ('MBHTC', 'HHC', 'Crossed cube', 'Hypercube', 'Hyper-Petersen', 'DQ', 'Torus'):
        paper.setdefault(s['model'], {})[s['net']] = dict(N=s['N'], pts=[[round(p[0], 4), round(p[1], 4), round(p[2], 4)] for p in s['points']])
thr = {}
for s in S:
    thr.setdefault(f"{s['model']}|{s['pattern']}|{s['size']}", {})[s['net']] = round(s['thr'], 4)
col = json.load(open('collectives_mbhtc.json'))['rows']
out = dict(labels=[f'{i}{j}' for i, j in P], pos=pos, cell=[CELL[x] for x in range(12)], bar=BAR, bases={str(m): B[m] for m in B},
           o2a=[PR.cell_o2a_from(x) for x in range(12)], a2a=PR.CELL_A2A, a2aPer=PER, paper=paper, thr=thr,
           coll=[dict(N=r['N'], o2a=r['o2a'] * 1e3, a2a=r['a2a_fast'] * 1e3) for r in col],
           props={m: dict(D=e['D'], L=round(e['L'], 4)) for m, e in MB.load().items()})
s = json.dumps(out, separators=(',', ':')); open('web_data.json', 'w').write(s); print(len(s), 'bytes')
print(out['o2a'][1][:2], B[4][1])
