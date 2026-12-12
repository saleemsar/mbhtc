# MBHTC: code and data for the Mixed-Basis Hyper Tetra-Cell

Code, data and validation suite for the paper

> S. Alsaraireh, J. Al-Saraireh, A. Alhawari, M. Altarawni, M. Al-Fayoumi. *The Mixed-Basis Hyper Tetra-Cell: giving each cell node its own
> hypercube basis shortens a hybrid interconnection network.* Submitted to The Journal of Supercomputing (2026).

Hybrid hypercube networks such as the hyper hexa-cell (HHC) place a small cell at every node of a hypercube, and every
cell node reaches the neighbouring groups along the same hypercube basis. In a *mixed-basis* network every pair of cell
nodes has its own basis. The Mixed-Basis Hyper Tetra-Cell (MBHTC) takes the truncated tetrahedron as cell and its
bases from a representation of the tetrahedral group A4. This repository builds the networks, checks their
properties, runs the routing and broadcasting algorithms, simulates them, and recomputes every number in the paper.

## Requirements

Python 3.10 or newer.

```bash
pip install -r requirements.txt
```

`pulp` (with the HiGHS solver) is only needed for the exact bisection widths in `properties.py` and `mbhhc_props.py`.

## Quick check

```bash
cd mixed
python validate_mbhtc.py
```

This recomputes or checks every theorem, table and quoted value (122 checks; four more checks on the manuscript text
run only when the paper sources are present). The results are written to `mixed/validation_mbhtc.md`.

## Contents

| Path | What it does |
|---|---|
| `mixed/mbhtc.py` | MBHTC(m), N = 12·2^m nodes: construction from the bases, distances |
| `mixed/net.py` | MBHTC for m = 4 (N = 192): explicit wiring rule, routing and broadcasting |
| `mixed/properties.py` | degree, distances, vertex-transitivity, connectivity, bisection |
| `mixed/a4.py`, `mixed/optimise_paired.py`, `mixed/scale_search.py` | search for the bases (N = 96 to 1.5 million) |
| `mixed/bases_paired.json`, `mixed/bases.json` | the bases used in the paper |
| `mixed/collectives.py`, `mixed/check_o2o.py` | message-level runs of the collectives and one-to-one traffic against the formulas |
| `mixed/sim_traffic.py`, `mixed/sim_extra.py`, `mixed/sim_jitter.py` | traffic simulation, MB-HHC and random regular graphs, timing variation |
| `mixed/fast.py`, `mixed/scale_compare.py` | large-scale distance comparison up to 1.5 million nodes |
| `mixed/mbhhc.py`, `mixed/mbhhc_props.py` | the same idea applied to the HHC cell (MB-HHC) |
| `mixed/crossedcube.py`, `mixed/landscape.py` | crossed cube; degree-distance landscape |
| `mixed/tables.py`, `mixed/figures_*.py` | the tables and figures of the paper, from the data files |
| `mixed/data/`, `mixed/*.json`, `mixed/*.jsonl` | stored results used by the tables, figures and validation |
| `simulation/netsim.py` | discrete-event simulator (single-port and all-port store-and-forward) |

`mixed/NOTES.md` holds the working notes of the exploration.

## Reproducing

From the `mixed` folder:

```bash
python tables.py
python figures_v2.py
python figures_bg.py
python figures_scale.py
python figures_results3.py
```

Tables are written to `../mbhtc-paper/`, figures to `figures_v2/`. The simulations (`sim_*.py`, `collectives.py`,
`check_o2o.py`) and the basis searches use fixed seeds and reproduce the stored results; some run for hours.

`compare.py` regenerates `data/topo.json`, `data/comm.json` and `data/sim.json` from the results of an earlier study
that are not part of this repository; its outputs are included.

## License

MIT, see `LICENSE`. If you use this code, please cite the paper (see `CITATION.cff`).
