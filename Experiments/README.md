# Experiments

## datasets/

Graphs in the format of the assignment (first line `n`, then one edge `u v` per line).

| File | n | Used for |
|---|---|---|
| `fig1a_star3.txt` | 4 | Figure 1 (a), k = 1; also multiple solutions with k = 2 |
| `fig1b_path3_isolated.txt` | 4 | Figure 1 (b), k = 2 |
| `fig1c_two_stars_joined.txt` | 8 | Figure 1 (c), k = 2; no solution with k = 1 |
| `fig1d_two_stars_isolated.txt` | 8 | Figure 1 (d), k = 3; no solution with k = 2 |
| `path4.txt` | 4 | path 0-1-2-3: k = 2 (M = 4), k = 3 (M = 4), k = 1 (no solution) |
| `cycle4.txt` | 4 | cycle of length 4, k = 2 (M = 6) |
| `complete4.txt` | 4 | complete graph K4, k = 1 (M = N = 4) |
| `star7.txt` | 8 | star with 7 leaves, k = 2 (M = 7) |
| `two_stars_extra_edges.txt` | 8 | graph (c) plus edges 5-6 and 5-7, k = 2 (M = 2) |
| `two_complete4.txt` | 8 | two disjoint K4, k = 2 (M = 16) |
| `edge2.txt` | 2 | single edge (1-bit registers), correctness tests |
| `random16.txt` | 16 | 16 vertices (4-bit registers), correctness tests |

## scripts/

| Script | What it does | Output (in `results/`) |
|---|---|---|
| `run_unique.py` | Grover with a unique solution on the graphs of Figure 1 (Section 1.7) | `unique/*.json` |
| `run_iteration_sweep.py` | success probability vs. number of iterations, graphs (a)-(c) | `sweep/*.json` |
| `budget_analysis.py` | choice of the budget of the BBHT algorithm | `budget/` |
| `run_multiple.py` | simplified BBHT algorithm, multiple and no solutions (Section 1.9) | `multiple/` |
| `draw_circuits.py` | example circuit diagrams | `plots/circuit_*.png` |
| `make_figures_and_tables.py` | all plots and tables of the report | `plots/`, `tables/` |
| `common.py` | paths and list of instances | |

The correctness tests are in `Implementation/tests/test_circuits.py`; their results are in
`results/correctness/` (`summary.csv`, every single test case in `aer_test_cases.csv`) and the
console log in `results/correctness_test_log.txt`.

Run the scripts from this folder (`cd Experiments/scripts`).
