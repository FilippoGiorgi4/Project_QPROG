"""Command-line entry point.

Examples
--------
Search for a dominating set of size k with Grover's algorithm, assuming a
unique solution (Section 1.6):

    python main.py ../Experiments/datasets/fig1c_two_stars_joined.txt 2 --mode unique

Search with the simplified BBHT algorithm when the number of solutions is
unknown (Section 1.8):

    python main.py ../Experiments/datasets/path4.txt 2 --mode multiple

Print the graph, the qubit count of the verifier and the brute-force answer:

    python main.py ../Experiments/datasets/fig1d_two_stars_isolated.txt 3 --mode info
"""

import argparse
import sys

import numpy as np

from classical import dominating_sets_of_size, is_valid_list
from dominating_set_circuits import build_verifier_circuit, verifier_qubit_count
from graph import Graph
from grover import (DEFAULT_BUDGET_FACTOR, GroverSampler, bbht_search, grover_unique,
                    iterations_unique, search_space_size)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Dominating Set with Grover's algorithm")
    parser.add_argument("graph", help="graph file (first line n, then one edge 'u v' per line)")
    parser.add_argument("k", type=int, help="size of the dominating set")
    parser.add_argument("--mode", choices=["unique", "multiple", "info"], default="unique")
    parser.add_argument("--shots", type=int, default=1024)
    parser.add_argument("--budget-factor", type=float, default=DEFAULT_BUDGET_FACTOR)
    parser.add_argument("--seed", type=int, default=None)
    args = parser.parse_args(argv)

    G = Graph.from_file(args.graph)
    k = args.k
    G.print()
    N = search_space_size(G.n, k)
    print(f"k = {k}, search space N = n^k = {N}, "
          f"qubits = {verifier_qubit_count(G.n, k)} (Hint 3 variant: "
          f"{verifier_qubit_count(G.n, k, 'hint')})")

    if args.mode == "info":
        qc, _ = build_verifier_circuit(G, k)
        print("verifier gates:", dict(qc.count_ops()))
        sols = dominating_sets_of_size(G, k)
        print(f"brute force: {len(sols)} dominating set(s) of size {k}: {sols}")
        return 0

    if args.mode == "unique":
        print(f"Grover with {iterations_unique(G.n, k)} iterations ...")
        r = grover_unique(G, k, shots=args.shots, seed=args.seed)
        print(f"most frequent outcome: {r['most_frequent']} "
              f"({r['most_frequent_count']}/{r['shots']} shots), "
              f"valid: {is_valid_list(G, r['most_frequent'])}")
        print(f"fraction of shots that are dominating sets: {r['success_rate']:.4f}")
        print(f"simulation time: {r['simulation_seconds']:.1f} s")
        return 0

    rng = np.random.default_rng(args.seed)
    sampler = GroverSampler(G, k, mode="fresh", seed=args.seed)
    r = bbht_search(G, k, sampler=sampler, rng=rng, budget_factor=args.budget_factor)
    for i, (j, measured, ok) in enumerate(r["history"], start=1):
        print(f"round {i}: j = {j} iterations, measured {measured}, valid: {ok}")
    if r["found"]:
        print(f"found dominating set {r['solution']} after {r['total_iterations']} Grover iterations")
    else:
        print(f"budget of {r['budget']:.1f} iterations exceeded: no dominating set of size {k}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
