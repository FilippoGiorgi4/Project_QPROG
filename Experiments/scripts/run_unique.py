"""Experiment of Section 1.7: Grover with a unique solution on the graphs of Figure 1.

For every instance the Grover circuit with floor(pi/4 sqrt(n^k)) iterations is
simulated once with Qiskit Aer (statevector). The run stores the exact
probabilities of the input register after every iteration j (so the success
probability can be compared with sin^2((2j+1) theta) for all j), and the
final state is measured with --shots shots.

Usage:  python run_unique.py [a b c d] [--shots 4096]
Output: Experiments/results/unique/<label>.json
"""

import argparse
import math
import time

import numpy as np

from common import UNIQUE_INSTANCES, environment, load, results_dir, save_json
from classical import dominating_sets_of_size, domination_number
from dominating_set_circuits import build_verifier_circuit
from grover import (default_simulator, grover_circuit, iterations_unique, search_space_size,
                    success_probability, transpile_for)


def list_index(lst, L):
    """Index of a list [A_1..A_k] in the probability vector of the input register."""
    return sum(v << (i * L) for i, v in enumerate(lst))


def run_instance(label, name, k, shots, seed):
    G = load(name)
    n = G.n
    N = search_space_size(n, k)
    solutions = dominating_sets_of_size(G, k)
    M = len(solutions)
    iterations = iterations_unique(n, k)
    sim = default_simulator(seed)

    t0 = time.perf_counter()
    qc, layout = grover_circuit(G, k, iterations, save_probabilities=True)
    tqc = transpile_for(qc, sim)
    t1 = time.perf_counter()
    result = sim.run(tqc, shots=shots).result()
    t2 = time.perf_counter()

    L = layout["L"]
    marked = [list_index(s, L) for s in solutions]
    data = result.data(0)
    measured_success_per_j = []
    for j in range(iterations + 1):
        probs = np.asarray(data[f"p_{j}"])
        measured_success_per_j.append(float(probs[marked].sum()))
    counts = result.get_counts()
    from classical import decode_bitstring, is_valid_list
    decoded = {}
    for bitstring, c in counts.items():
        key = tuple(decode_bitstring(bitstring, k, L))
        decoded[key] = decoded.get(key, 0) + c
    valid_shots = sum(c for lst, c in decoded.items() if is_valid_list(G, list(lst)))
    top = sorted(decoded.items(), key=lambda kv: -kv[1])[:10]

    verifier_qc, _ = build_verifier_circuit(G, k)
    out = {
        "label": label, "dataset": name, "n": n, "k": k, "edges": G.edges(),
        "N": N, "M": M, "solutions": solutions, "domination_number": domination_number(G),
        "num_qubits": layout["num_qubits"], "iterations": iterations,
        "verifier_gate_counts": dict(verifier_qc.count_ops()),
        "transpiled_gate_counts": dict(tqc.count_ops()),
        "shots": shots, "valid_shots": valid_shots, "measured_success_rate": valid_shots / shots,
        "theoretical_success": success_probability(N, M, iterations),
        "success_per_iteration_simulated": measured_success_per_j,
        "success_per_iteration_theory": [success_probability(N, M, j) for j in range(iterations + 1)],
        "top_outcomes": [{"list": list(lst), "count": c, "valid": is_valid_list(G, list(lst))} for lst, c in top],
        "build_transpile_seconds": t1 - t0, "simulation_seconds": t2 - t1,
        "seed": seed, "environment": environment(),
    }
    save_json(out, f"{results_dir('unique')}/{label}.json")
    print(f"({label}) n={n} k={k} qubits={layout['num_qubits']} iterations={iterations} "
          f"success={valid_shots}/{shots} theory={out['theoretical_success']:.4f} "
          f"time={t2 - t1:.1f}s", flush=True)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("labels", nargs="*", default=[lab for lab, _, _ in UNIQUE_INSTANCES])
    parser.add_argument("--shots", type=int, default=4096)
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    for label, name, k in UNIQUE_INSTANCES:
        if label in args.labels:
            run_instance(label, name, k, args.shots, args.seed)


if __name__ == "__main__":
    main()
