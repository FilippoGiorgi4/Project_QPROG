"""Success probability as a function of the number of Grover iterations j.

For the graphs (a), (b), (c) of Figure 1, the Grover circuit is simulated once
with j_max iterations (beyond the optimal number), storing the exact output
distribution after every iteration. The probability of measuring the unique
solution is compared with sin^2((2j+1) theta). For graph (d) the same data
(j = 0..17) is produced by run_unique.py.

Usage:  python run_iteration_sweep.py
Output: Experiments/results/sweep/<label>.json
"""

import time

import numpy as np

from common import UNIQUE_INSTANCES, load, results_dir, save_json
from classical import dominating_sets_of_size
from grover import (default_simulator, grover_circuit, iterations_unique, search_space_size,
                    success_probability, transpile_for)

J_MAX = {"a": 4, "b": 9, "c": 14}


def main():
    sim = default_simulator(2026)
    for label, name, k in UNIQUE_INSTANCES:
        if label not in J_MAX:
            continue
        G = load(name)
        N = search_space_size(G.n, k)
        solutions = dominating_sets_of_size(G, k)
        qc, layout = grover_circuit(G, k, J_MAX[label], measure=False, save_probabilities=True)
        t0 = time.perf_counter()
        data = sim.run(transpile_for(qc, sim)).result().data(0)
        seconds = time.perf_counter() - t0
        L = layout["L"]
        marked = [sum(v << (i * L) for i, v in enumerate(s)) for s in solutions]
        simulated = [float(np.asarray(data[f"p_{j}"])[marked].sum()) for j in range(J_MAX[label] + 1)]
        theory = [success_probability(N, len(solutions), j) for j in range(J_MAX[label] + 1)]
        save_json({"label": label, "dataset": name, "k": k, "N": N, "M": len(solutions),
                   "optimal_iterations": iterations_unique(G.n, k), "j": list(range(J_MAX[label] + 1)),
                   "success_simulated": simulated, "success_theory": theory,
                   "max_abs_difference": max(abs(a - b) for a, b in zip(simulated, theory)),
                   "simulation_seconds": seconds},
                  f"{results_dir('sweep')}/{label}.json")
        print(label, "max |sim - theory| =", max(abs(a - b) for a, b in zip(simulated, theory)),
              f"({seconds:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
