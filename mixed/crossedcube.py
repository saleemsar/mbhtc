"""Crossed cube CQ_n (Efe 1991/1992). u ~ v iff there is l with u_{n-1..l+1}=v_{n-1..l+1}, u_l != v_l,
u_{l-1}=v_{l-1} when l is odd, and the pairs (u_{2i+1}u_{2i}) ~ (v_{2i+1}v_{2i}) for 2i+1 < l, where the
pair relation is {00~00, 10~10, 01~11, 11~01}."""
from collections import deque
PAIR = {0b00: 0b00, 0b10: 0b10, 0b01: 0b11, 0b11: 0b01}
def neighbour(u, l):
    v = u ^ (1 << l)                       # bit l flipped, bits above l kept, bit l-1 kept when l is odd
    for i in range(l // 2):                # every complete pair below l follows the pair relation
        pr = (u >> (2 * i)) & 3; v = (v & ~(3 << (2 * i))) | (PAIR[pr] << (2 * i))
    return v
def adj(n):
    A = [[] for _ in range(1 << n)]
    for u in range(1 << n):
        for l in range(n):
            v = neighbour(u, l); A[u].append(v)
    return A
def stats(n):
    A = adj(n); N = 1 << n
    assert all(u in A[v] for u in range(N) for v in A[u]), 'not symmetric'
    D = 0; tot = 0
    for s in range(N):
        d = [-1] * N; d[s] = 0; q = deque([s])
        while q:
            u = q.popleft()
            for v in A[u]:
                if d[v] < 0: d[v] = d[u] + 1; q.append(v)
        D = max(D, max(d)); tot += sum(d)
    return D, tot / (N * (N - 1))
if __name__ == '__main__':
    for n in range(2, 12):
        D, L = stats(n); print(n, 1 << n, 'D', D, 'expected', -(-(n + 1) // 2), 'L', round(L, 3), flush=True)
