# Mixed-basis hybrid networks (exploration for a second paper)

Idea: in HHC-type networks every cell node joins the neighbouring groups along the same hypercube basis, so two
neighbouring groups are joined by n parallel links. Here each cell node x uses its own basis B_x of Z_2^m for its
group links, (g,x)-(g xor b, x) for b in B_x. Node count, degree, link count and cell are unchanged; when every B_x
is a basis, one-to-all and all-to-all broadcasting keep the schedule of the original network (column doubling
along B_x, then the cell phase).

Vertex-transitive construction (truncated tetrahedron cell): cell node (i,j) <-> h in A4 with h(0)=i, h(1)=j;
B_h = R(h) C for a GF(2) representation R of A4 (direct sum of permutation modules) and one basis C.

| script | result |
|---|---|
| `explore.py` | prism (HHC) cell, random bases: diameter 10 -> 5 and average distance -29.6% at N=1536, same links |
| `explore2.py` | truncated-tetrahedron cell, random bases: -26.9% at N=1536 |
| `struct6.py` | prism cell, Z6-symmetric one-matrix bases (vertex-transitive): -29.1% at N=1536 |
| `rotated.py`, `star.py` | simple closed-form rules: weaker (12-21%) |
| `a4.py` -> `a4_best.json` | truncated-tetrahedron cell, A4-symmetric (vertex-transitive): D=6, -27.2% at N=1536 |
| `routing_gap.py` | two-column routing is a shortest path for 100% of pairs, N<=1536 |
