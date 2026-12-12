# MBHTC validation

**122 of 122 checks passed.**

| id | check | result | value |
|---|---|---|---|
| S1.3 | MBHTC(3): N=96, (m+3)-regular, 6(m+3)2^m links | PASS | 288 |
| S2.3 | diameter and average distance of Table 3 recomputed | PASS | (4, 2.9053) |
| S3.3 | pair condition B_xbar = B_x and R(tau)C = C | PASS |  |
| S4.3 | Lemma 1: each matched pair induces Q_{m+1} | PASS |  |
| S1.4 | MBHTC(4): N=192, (m+3)-regular, 6(m+3)2^m links | PASS | 672 |
| S2.4 | diameter and average distance of Table 3 recomputed | PASS | (5, 3.2251) |
| S3.4 | pair condition B_xbar = B_x and R(tau)C = C | PASS |  |
| S4.4 | Lemma 1: each matched pair induces Q_{m+1} | PASS |  |
| S1.5 | MBHTC(5): N=384, (m+3)-regular, 6(m+3)2^m links | PASS | 1536 |
| S2.5 | diameter and average distance of Table 3 recomputed | PASS | (5, 3.5248) |
| S3.5 | pair condition B_xbar = B_x and R(tau)C = C | PASS |  |
| S4.5 | Lemma 1: each matched pair induces Q_{m+1} | PASS |  |
| S1.6 | MBHTC(6): N=768, (m+3)-regular, 6(m+3)2^m links | PASS | 3456 |
| S2.6 | diameter and average distance of Table 3 recomputed | PASS | (5, 3.7106) |
| S3.6 | pair condition B_xbar = B_x and R(tau)C = C | PASS |  |
| S1.7 | MBHTC(7): N=1536, (m+3)-regular, 6(m+3)2^m links | PASS | 7680 |
| S2.7 | diameter and average distance of Table 3 recomputed | PASS | (6, 3.9661) |
| S3.7 | pair condition B_xbar = B_x and R(tau)C = C | PASS |  |
| P1.3 | Theorem 2: explicit automorphisms map links to links (vertex-transitive) | PASS |  |
| P2.3 | Proposition 4: two-pair routing equals BFS distance for every pair | PASS | 0 |
| P3.3 | Theorem 4: one-to-all in m+4 = ceil(log2 N) steps | PASS |  |
| P4.3 | Theorem 5: all-to-all in m+5 steps, N+1 messages received | PASS |  |
| P5.3 | Theorem 3: pair-preserving cut = N/2 | PASS | 48 |
| P6.3 | Moore bound: diameter within two hops of D_min | PASS | (4, 3) |
| P7.3 | exact bisection width = N/2 | PASS | [48, 'Optimal'] |
| P8.3 | kappa = lambda = m+3 (maximally connected) | PASS | (6, 6) |
| P1.4 | Theorem 2: explicit automorphisms map links to links (vertex-transitive) | PASS |  |
| P2.4 | Proposition 4: two-pair routing equals BFS distance for every pair | PASS | 0 |
| P3.4 | Theorem 4: one-to-all in m+4 = ceil(log2 N) steps | PASS |  |
| P4.4 | Theorem 5: all-to-all in m+5 steps, N+1 messages received | PASS |  |
| P5.4 | Theorem 3: pair-preserving cut = N/2 | PASS | 96 |
| P6.4 | Moore bound: diameter within two hops of D_min | PASS | (5, 3) |
| P7.4 | exact bisection width = N/2 | PASS | [96, 'Optimal'] |
| P8.4 | kappa = lambda = m+3 (maximally connected) | PASS | (7, 7) |
| P1.5 | Theorem 2: explicit automorphisms map links to links (vertex-transitive) | PASS |  |
| P2.5 | Proposition 4: two-pair routing equals BFS distance for every pair | PASS | 0 |
| P3.5 | Theorem 4: one-to-all in m+4 = ceil(log2 N) steps | PASS |  |
| P4.5 | Theorem 5: all-to-all in m+5 steps, N+1 messages received | PASS |  |
| P5.5 | Theorem 3: pair-preserving cut = N/2 | PASS | 192 |
| P6.5 | Moore bound: diameter within two hops of D_min | PASS | (5, 3) |
| P1.6 | Theorem 2: explicit automorphisms map links to links (vertex-transitive) | PASS |  |
| P2.6 | Proposition 4: two-pair routing equals BFS distance for every pair | PASS | 0 |
| P3.6 | Theorem 4: one-to-all in m+4 = ceil(log2 N) steps | PASS |  |
| P4.6 | Theorem 5: all-to-all in m+5 steps, N+1 messages received | PASS |  |
| P5.6 | Theorem 3: pair-preserving cut = N/2 | PASS | 384 |
| P6.6 | Moore bound: diameter within two hops of D_min | PASS | (5, 4) |
| P1.7 | Theorem 2: explicit automorphisms map links to links (vertex-transitive) | PASS |  |
| P2.7 | Proposition 4: two-pair routing equals BFS distance for every pair | PASS | 0 |
| P3.7 | Theorem 4: one-to-all in m+4 = ceil(log2 N) steps | PASS |  |
| P4.7 | Theorem 5: all-to-all in m+5 steps, N+1 messages received | PASS |  |
| P5.7 | Theorem 3: pair-preserving cut = N/2 | PASS | 768 |
| P6.7 | Moore bound: diameter within two hops of D_min | PASS | (6, 4) |
| W1 | m=4 closed-form wiring rule equals the bases of Table 2 | PASS |  |
| W2 | Fig. 7: group links of group 0000 reach 10 groups (standard basis: 4) | PASS |  |
| C1 | cell has 8 perfect matchings | PASS |  |
| C2 | no 4-step cell all-to-all (all 8^4 perfect-matching sequences fail) | PASS |  |
| C3 | fastest cell all-to-all: 5 steps, per-step 1,2,4,4,2 (13 messages) | PASS | [1, 2, 4, 4, 2] |
| C4 | leanest cell all-to-all: 6 steps, 11 messages | PASS | [1, 2, 2, 2, 2, 2] |
| C5 | cell one-to-all in 4 steps from (0,1), new nodes 1,2,3,5 | PASS |  |
| C6 | b(T)=4 (unpaired bound N/3) and pair-preserving b_M(T)=6 | PASS |  |
| Q1 | without timing variation every broadcast completed at its calculated time (largest relative gap < 1e-12), N=96..1536 | PASS |  |
| Q2 | one-to-one low load: within 1.32% (single-port) and 0.30% (all-port) at every size | PASS |  |
| Q3 | M/D/1 extension within 4.4% at every load for N<=384, rho up to 0.58 | PASS | 4.39 |
| Q4 | confidence intervals at low load within +-0.4% | PASS |  |
| Q5 | stochastic broadcasts, 200 runs, zero variation reproduces the closed forms (relative gap < 1e-12) | PASS |  |
| Q6 | timing variation +-10%: one-to-all 3.6-4.5% and all-to-all 7.8-8.8% above calculated | PASS | ((3.6, 4.5), (7.8, 8.8)) |
| Q7 | timing variation +-5%: 1.9-2.2% and 3.9-4.4%; +-20%: 7.9-8.8% and 15.7-17.6% | PASS |  |
| Q8 | simulated broadcast times lie between the closed form and (1+a) times it; confidence intervals at +-10% within 0.2% | PASS |  |
| Q9 | one-to-one low load, single-port: simulated 0.7-1.3% above the formula at every size | PASS |  |
| T1 | average distance 9.2-23.3% below HHC | PASS | [9.2, 12.5, 15.6, 20.6, 23.3] |
| T2 | growth per doubling: 0.27 MBHTC, 0.49 products, 0.37 crossed cube | PASS |  |
| T3.HHC.links | links saving against HHC: 9.1-14.3% | PASS | (9.1, 14.3) |
| T3.Hypercube.links | links saving against Hypercube: 5.5-8.9% | PASS | (5.5, 8.9) |
| T3.DQ.links | links saving against DQ: 3.4-5.5% | PASS | (3.4, 5.5) |
| T3.Hyper-Petersen.links | links saving against Hyper-Petersen: 2.6-4.2% | PASS | (2.6, 4.2) |
| T3.HHC.o2o_lat | o2o_lat saving against HHC: 28.0-43.8% | PASS | (28.0, 43.8) |
| T3.Hypercube.o2o_lat | o2o_lat saving against Hypercube: 33.5-47.2% | PASS | (33.5, 47.2) |
| T3.DQ.o2o_lat | o2o_lat saving against DQ: 35.1-48.2% | PASS | (35.1, 48.2) |
| T3.Hyper-Petersen.o2o_lat | o2o_lat saving against Hyper-Petersen: 19.7-38.8% | PASS | (19.7, 38.8) |
| T3.Crossed cube.o2o_lat | o2o_lat saving against Crossed cube: 0.0-16.3% | PASS | (0.0, 16.3) |
| T4 | one-to-all equal to HHC; all-to-all within 0.4% of HHC, hypercube and crossed cube | PASS |  |
| T5.7 | crossed cube CQ_7 diameter ceil((n+1)/2) | PASS |  |
| T5.9 | crossed cube CQ_9 diameter ceil((n+1)/2) | PASS |  |
| T5.11 | crossed cube CQ_11 diameter ceil((n+1)/2) | PASS |  |
| M1.96.uniform.sin.HHC | simulation: MBHTC vs HHC (96, 'uniform', 'single-port') = +11% | PASS | 11 |
| M1.96.farthest.sin.HHC | simulation: MBHTC vs HHC (96, 'farthest', 'single-port') = +38% | PASS | 38 |
| M1.96.hotspot.sin.HHC | simulation: MBHTC vs HHC (96, 'hotspot', 'single-port') = +10% | PASS | 10 |
| M1.384.uniform.sin.HHC | simulation: MBHTC vs HHC (384, 'uniform', 'single-port') = +13% | PASS | 13 |
| M1.96.uniform.all.HHC | simulation: MBHTC vs HHC (96, 'uniform', 'all-port') = -3% | PASS | -3 |
| M1.384.uniform.all.HHC | simulation: MBHTC vs HHC (384, 'uniform', 'all-port') = -7% | PASS | -7 |
| M1.96.farthest.all.HHC | simulation: MBHTC vs HHC (96, 'farthest', 'all-port') = +7% | PASS | 7 |
| M1.96.farthest.all.Cro | simulation: MBHTC vs Crossed cube (96, 'farthest', 'all-port') = +21% | PASS | 21 |
| M2 | MBHTC has the highest single-port throughput of the nine networks in all four cases | PASS |  |
| R1 | single-pair rule 2.2-11.3% longer on average | PASS |  |
| K2 | DQ all-to-all volume N+3 and hyper-Petersen N+2 with one-to-all in ceil(log2 N) steps | PASS |  |
| K3 | MBHTC meets the eight conditions of Table 1: degree < log2 N, D <= 7 at N=1536, growth <= 0.3, b = N/2 bound, VT, optimal broadcasts, exact routing | PASS |  |
| G1.8 | MBHTC(8), N=3072: stored diameter and average distance recomputed | PASS | (6, 4.2156) |
| G1.12 | MBHTC(12), N=49152: stored diameter and average distance recomputed | PASS | (7, 5.1133) |
| G1.17 | MBHTC(17), N=1572864: stored diameter and average distance recomputed | PASS | (8, 6.2046) |
| G2 | at 1.5 million nodes: MBHTC D=8, L=6.20; HHC D=20, L=10.17; saving 39.0% | PASS |  |
| G3 | growth per doubling 1536 -> 1.5M: MBHTC 0.224, HHC 0.500, crossed cube 0.379 | PASS |  |
| G4 | crossed cube 2^20: D=11, L=7.83 | PASS |  |
| G5 | random tau-invariant bases 1.2-3.4% above the optimised ones (m = 8..17) | PASS | [2.8, 3.4, 2.5, 2.8, 2.2, 2.0, 1.5, 1.4, 1.2, 1.2] |
| G6 | MBHTC above random regular graph: 7.0% (96), 13.9% (1536), 22.1% (1.5M); range 7-22% | PASS |  |
| G7 | MBHTC 14-27% above the Moore bound; random regular graph D=6, L=5.08 at 1.5M | PASS | (13.6, 26.9) |
| G8 | constants c_2=0.220, c_3=0.184, c_6=0.148; ratios 6.8 and 3.4 | PASS | {2: 0.2201, 3: 0.1845, 6: 0.1477} |
| G9 | Theorem 6(i): sphere bound <= measured diameter for every size (MBHTC and MB-HHC) | PASS |  |
| H1 | hexa-cell: 4 perfect matchings, 3-step broadcast from every node, 3-step exchange with 5 messages | PASS |  |
| H2.4 | MB-HHC(4): vertex-transitive, two-pair routing exact, one-to-all and all-to-all in m+3 steps with N-1 messages | PASS |  |
| H2.5 | MB-HHC(5): vertex-transitive, two-pair routing exact, one-to-all and all-to-all in m+3 steps with N-1 messages | PASS |  |
| H2.6 | MB-HHC(6): vertex-transitive, two-pair routing exact, one-to-all and all-to-all in m+3 steps with N-1 messages | PASS |  |
| H2.7 | MB-HHC(7): vertex-transitive, two-pair routing exact, one-to-all and all-to-all in m+3 steps with N-1 messages | PASS |  |
| H2.8 | MB-HHC(8): vertex-transitive, two-pair routing exact, one-to-all and all-to-all in m+3 steps with N-1 messages | PASS |  |
| H3 | MB-HHC: degree and links of HHC, connectivity m+3 at 96 and 192 nodes, exact bisection 80 at 96 nodes | PASS | [80, 'Optimal'] |
| H4 | MB-HHC against HHC: D 4/6, 5/10, 8/20; average distance 16.4, 26.9, 38.1% lower | PASS | {96: 16.4, 1536: 26.9, 1572864: 38.1} |
| H5.4 | MB-HHC(4): stored distances recomputed from all six cell nodes | PASS | (4, 2.6737) |
| H5.8 | MB-HHC(8): stored distances recomputed from all six cell nodes | PASS | (5, 3.7811) |
| H5.13 | MB-HHC(13): stored distances recomputed from all six cell nodes | PASS | (7, 5.0897) |
| H6 | simulation: MB-HHC above HHC in all 8 cases; 14-45% single-port, 16-45% all-port; low-load latency 1.153 vs 1.357 ms | PASS | ([45, 14, 20, 21], [45, 18, 17, 16]) |
| H7 | simulation: random regular graph vs MBHTC: +4..10% single-port and 0..27% all-port (uniform, hotspot); -4..-8% farthest | PASS | ([0, 4, 1, 4, 27, 10], [-8, -4]) |
| L1 | landscape: dragonfly 1386 routers, degree 20, D=3; HyperX 1728, 33, 3; Slim Fly 1458, 41, 2 | PASS |  |
| L2 | random regular graph within 4.5% of the Moore bound at N=1536; mixed bases close about two thirds of the HHC-Moore gap | PASS | 0.66 |
