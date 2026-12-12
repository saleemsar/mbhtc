import json, time, numpy as np
from scipy.sparse import csr_matrix
import scale_compare as SC, mbhtc as MB, mbhhc
out = json.load(open('data/scale.json')); rng = np.random.default_rng(777)
best = {}
for l in open('scale_results.jsonl'):
    r = json.loads(l); best[r['m']] = r
done = {r['N'] for r in out['rrg']}
def rrg_fast(N, d):
    u = []; v = []
    for r in range(d):
        p = rng.permutation(N); u.append(p[0::2]); v.append(p[1::2])
    u = np.concatenate(u); v = np.concatenate(v); A = csr_matrix((np.ones(2 * len(u), np.int8), (np.r_[u, v], np.r_[v, u])), shape=(N, N)); A.sum_duplicates(); A.data[:] = 1
    return A, 1 - A.nnz / (d * N)
for m in (16, 17):
    N = 12 << m; d = m + 3; b = best[m]
    if N in done: continue
    out['mbhtc'].append(dict(m=m, N=N, deg=d, D=b['D'], L=b['L'], randD=[x[0] for x in b['random_start']], randL=float(np.mean([x[1] for x in b['random_start']]))))
    h = mbhhc.hhc(m + 1); out['hhc'].append(dict(N=N, deg=m + 4, D=h[0], L=h[1])); Dm, Lm = SC.moore(d, N); out['moore'].append(dict(N=N, deg=d, D=Dm, L=Lm))
    t = time.time(); A, dup = rrg_fast(N, d); Dr, Lr, ns = SC.graph_stats(A, 6)
    out['rrg'].append(dict(N=N, deg=d, D=Dr, L=float(Lr), sources=ns, merged_parallel=dup)); print('rrg', N, d, Dr, round(float(Lr), 4), 'dup', dup, round(time.time() - t, 1), flush=True)
    json.dump(out, open('data/scale.json', 'w'), indent=1)
out['hypercube'] = []; out['crossed'] = []
for n in range(7, 22):
    N = 1 << n; out['hypercube'].append(dict(N=N, deg=n, D=n, L=n / 2 * N / (N - 1)))
    if n <= 20:
        Dc, Lc, ns = SC.cq_stats(n, N if n <= 11 else 12); out['crossed'].append(dict(N=N, deg=n, D=-(-(n + 1) // 2), Dsampled=Dc, L=float(Lc), sources=ns)); print('cq', n, Dc, round(float(Lc), 4), flush=True)
    json.dump(out, open('data/scale.json', 'w'), indent=1)
bh = {}
for l in open('mbhhc_results.jsonl'):
    r = json.loads(l); bh[r['m']] = r
out['mbhhc'] = [bh[m] for m in sorted(bh)]
json.dump(out, open('data/scale.json', 'w'), indent=1); print('done')
