import json, numpy as np
import mbhtc as MB, properties as PR
from mbhtc import BAR
out = {}
for m, e in sorted(MB.load().items()):
    B = MB.bases(m, e['C'], e['parts']); W = PR.weights(m, B); G = 1 << m; INF = 10 ** 6
    one = np.full((12, G, 12), INF)
    for x in range(12):
        for par in (0, 1):
            Wp = np.where(W[x] % 2 == par, W[x], INF); end = BAR[x] if par else x
            one = np.minimum(one, PR.CELLD[:, x][:, None, None] + Wp[None, :, None] + PR.CELLD[end, :][None, None, :])
    mask = np.ones_like(one, bool)
    for x in range(12): mask[x, 0, x] = False
    out[m] = dict(one_pair_L=float(one[mask].mean()), one_pair_D=int(one[mask].max()), L=e['L'], D=e['D'])
    print(m, out[m], 'overhead %.1f%%' % (100 * (out[m]['one_pair_L'] / e['L'] - 1)))
C = json.load(open('data/curves.json'))
for k, v in C.items():
    s = (v[-1]['L'] - v[0]['L']) / np.log2(v[-1]['N'] / v[0]['N']); print(k, 'L growth per doubling %.3f' % s, 'D', v[0]['D'], v[-1]['D'])
json.dump(out, open('data/one_pair.json', 'w'), indent=1)
