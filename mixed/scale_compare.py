"""Large-scale comparison (N = 96 .. 1.5 million): MBHTC, MB-HHC, HHC, hypercube, crossed cube, random regular graphs of
the same size and degree as MBHTC, and the Moore bound. Writes data/scale.json."""
import json, math, os, sys, time
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
import mbhtc as MB, mbhhc
rng = np.random.default_rng(12345)
def moore(d, N):
    tot = 1; layer = 1; D = 0; S = 0
    while tot < N:
        layer = d if D == 0 else layer * (d - 1); D += 1; take = min(layer, N - tot); S += take * D; tot += take
    return D, S / (N - 1)
def rrg(N, d):
    """random d-regular simple graph: union of d random perfect matchings, colliding pairs re-matched"""
    edges = set(); deg_ok = True
    for r in range(d):
        for attempt in range(200):
            p = rng.permutation(N); a, b = p[0::2], p[1::2]; lo, hi = np.minimum(a, b), np.maximum(a, b); key = lo.astype(np.int64) * N + hi
            if r == 0: K = key; break
            if not np.isin(key, K).any(): K = np.concatenate([K, key]); break
            # keep the non-colliding pairs, re-match the rest a few times
            bad = np.isin(key, K); good = key[~bad]; rest = np.concatenate([a[bad], b[bad]])
            ok = False
            for _ in range(200):
                q = rng.permutation(rest); a2, b2 = q[0::2], q[1::2]; k2 = np.minimum(a2, b2).astype(np.int64) * N + np.maximum(a2, b2)
                if not np.isin(k2, K).any() and not np.isin(k2, good).any(): ok = True; break
            if ok: K = np.concatenate([K, good, k2]); break
        else: raise RuntimeError('matching failed')
    u, v = K // N, K % N; A = csr_matrix((np.ones(2 * len(K), np.int8), (np.concatenate([u, v]), np.concatenate([v, u]))), shape=(N, N))
    assert len(np.unique(K)) == d * N // 2 and (np.diff(A.indptr) == d).all()
    return A
def graph_stats(A, nsrc):
    N = A.shape[0]; src = np.arange(N) if nsrc >= N else rng.choice(N, nsrc, replace=False)
    D = 0; S = 0.0
    for chunk in np.array_split(src, max(1, len(src) // 64)):
        d = shortest_path(A, method='D', unweighted=True, indices=chunk); D = max(D, int(d.max())); S += d.sum()
    return D, S / (len(src) * (N - 1)), len(src)
def cq_stats(n, nsrc):
    N = 1 << n; ar = np.arange(N, dtype=np.int64); PAIR = np.array([0, 3, 2, 1]); nb = []
    for l in range(n):
        v = ar ^ (1 << l)
        for i in range(l // 2): pr = (ar >> (2 * i)) & 3; v = (v & ~(3 << (2 * i))) | (PAIR[pr] << (2 * i))
        nb.append(v)
    src = np.arange(N) if nsrc >= N else rng.choice(N, nsrc, replace=False); D = 0; S = 0
    for s in src:
        V = np.zeros(N, bool); V[s] = True; F = np.array([s]); t = 0
        while len(F):
            t += 1; Nw = np.zeros(N, bool)
            for l in range(n): Nw[nb[l][F]] = True
            Nw &= ~V; F = np.flatnonzero(Nw); V |= Nw; S += t * len(F)
            if len(F): D = max(D, t)
    return D, S / (len(src) * (N - 1)), len(src)
if __name__ == '__main__':
    out = dict(mbhtc=[], hhc=[], hypercube=[], crossed=[], rrg=[], moore=[], mbhhc=[])
    best = {m: dict(D=e['D'], L=e['L']) for m, e in MB.load().items()}
    for l in open('scale_results.jsonl'):
        r = json.loads(l)
        if r['m'] not in best or (r['D'], r['L']) < (best[r['m']]['D'], best[r['m']]['L']): best[r['m']] = dict(D=r['D'], L=r['L'], C=r['C'], parts=r['parts'], rand=r['random_start'])
    for m in sorted(best):
        N = 12 << m; d = m + 3; b = best[m]
        row = dict(m=m, N=N, deg=d, D=b['D'], L=b['L'])
        if 'rand' in b: row['randD'] = [x[0] for x in b['rand']]; row['randL'] = float(np.mean([x[1] for x in b['rand']]))
        out['mbhtc'].append(row)
        h = mbhhc.hhc(m + 1); out['hhc'].append(dict(N=N, deg=m + 4, D=h[0], L=h[1]))
        Dm, Lm = moore(d, N); out['moore'].append(dict(N=N, deg=d, D=Dm, L=Lm))
        t = time.time(); A = rrg(N, d); Dr, Lr, ns = graph_stats(A, N if N <= 12288 else 24)
        out['rrg'].append(dict(N=N, deg=d, D=Dr, L=Lr, sources=ns)); print('rrg', N, d, Dr, round(Lr, 4), ns, round(time.time() - t, 1), 's', flush=True)
        json.dump(out, open('data/scale.json', 'w'), indent=1)
    for n in range(7, 22):
        N = 1 << n; out['hypercube'].append(dict(N=N, deg=n, D=n, L=n / 2 * N / (N - 1)))
        if n <= 20:
            Dc, Lc, ns = cq_stats(n, N if n <= 12 else 24); assert Dc <= -(-(n + 1) // 2); out['crossed'].append(dict(N=N, deg=n, D=-(-(n + 1) // 2), L=Lc, sources=ns)); print('cq', n, Dc, round(Lc, 4), flush=True)
    if os.path.exists('mbhhc_results.jsonl'):
        bh = {}
        for l in open('mbhhc_results.jsonl'):
            r = json.loads(l)
            if r['m'] not in bh or (r['D'], r['L']) < (bh[r['m']]['D'], bh[r['m']]['L']): bh[r['m']] = r
        out['mbhhc'] = [bh[m] for m in sorted(bh)]
    json.dump(out, open('data/scale.json', 'w'), indent=1)
