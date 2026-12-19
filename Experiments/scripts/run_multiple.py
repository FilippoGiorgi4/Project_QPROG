"""Experiment of Section 1.9: Grover with multiple (or no) solutions, using the
simplified BBHT algorithm with budget 4 sqrt(N) (see budget_analysis.py).

For every instance:
  * M (number of accepted lists) is computed classically by brute force;
  * the Grover circuit is simulated ONCE with j_max = ceil(sqrt(N)) - 1
    iterations, storing the exact output distribution after every iteration
    j = 0..j_max (GroverSampler, mode "distribution"); every measurement made
    by the BBHT algorithm with j iterations is drawn from the distribution
    for j, which is statistically the same as running the circuit with j
    iterations and one shot;
  * the BBHT algorithm is run --trials times and we report the average total
    number of Grover iterations, compared with pi/4 sqrt(N/M).
A smaller validation runs BBHT with fresh Aer executions (one circuit run with
shots=1 for every measurement) on two small instances.

Usage:  python run_multiple.py [--trials 2000] [--fresh-trials 500] [--fresh-only]
Output: Experiments/results/multiple/
"""

import argparse
import csv
import json
import math
import time

import numpy as np

from common import MULTIPLE_INSTANCES, environment, load, results_dir, save_json
from classical import dominating_sets_of_size, domination_number
from dominating_set_circuits import verifier_qubit_count
from grover import (DEFAULT_BUDGET_FACTOR, GroverSampler, bbht_search, search_space_size,
                    success_probability)


def summarize(runs, N, M):
    totals = np.array([r["total_iterations"] for r in runs], dtype=float)
    rounds = np.array([r["rounds"] for r in runs], dtype=float)
    found = np.array([r["found"] for r in runs])
    correct = found if M > 0 else ~found
    return {
        "trials": len(runs),
        "correct_answer_rate": float(correct.mean()),
        "found_rate": float(found.mean()),
        "mean_iterations": float(totals.mean()),
        "std_iterations": float(totals.std(ddof=1)) if len(runs) > 1 else 0.0,
        "median_iterations": float(np.median(totals)),
        "p90_iterations": float(np.percentile(totals, 90)),
        "max_iterations": float(totals.max()),
        "mean_rounds": float(rounds.mean()),
        "pi4_sqrt_N_over_M": math.pi / 4 * math.sqrt(N / M) if M > 0 else None,
    }


FRESH_INSTANCES = ("P4, k=2", "Star3, k=2", "P4, k=1")


def run_fresh(G, k, N, M, trials, seed):
    """BBHT where every measurement is a new Aer execution with one shot."""
    fresh = GroverSampler(G, k, mode="fresh", seed=seed + 1)
    rng = np.random.default_rng(seed + 1)
    t0 = time.perf_counter()
    runs = [bbht_search(G, k, sampler=fresh, rng=rng) for _ in range(trials)]
    summary = summarize(runs, N, M)
    summary["seconds"] = time.perf_counter() - t0
    return summary


def run_instance(label, name, k, trials, seed, fresh_trials=0):
    G = load(name)
    n = G.n
    N = search_space_size(n, k)
    solutions = dominating_sets_of_size(G, k)
    M = len(solutions)
    sampler = GroverSampler(G, k, mode="distribution", seed=seed)
    t0 = time.perf_counter()
    dists = sampler.distributions()
    sim_seconds = time.perf_counter() - t0
    L = sampler.L
    marked = [sum(v << (i * L) for i, v in enumerate(s)) for s in solutions]
    success_sim = [float(d[marked].sum()) if M else 0.0 for d in dists]
    success_th = [success_probability(N, M, j) for j in range(len(dists))]

    rng = np.random.default_rng(seed)
    runs = []
    for _ in range(trials):
        r = bbht_search(G, k, sampler=sampler, rng=rng, budget_factor=DEFAULT_BUDGET_FACTOR)
        runs.append({"found": r["found"], "total_iterations": r["total_iterations"],
                     "rounds": r["rounds"], "solution": r["solution"]})
    summary = summarize(runs, N, M)

    out = {"label": label, "dataset": name, "n": n, "k": k, "N": N, "M": M,
           "solutions": solutions, "domination_number": domination_number(G),
           "num_qubits": verifier_qubit_count(n, k),
           "budget": DEFAULT_BUDGET_FACTOR * math.sqrt(N), "budget_factor": DEFAULT_BUDGET_FACTOR,
           "j_max": sampler.j_max, "distribution_simulation_seconds": sim_seconds,
           "success_per_j_simulated": success_sim, "success_per_j_theory": success_th,
           "summary_distribution_mode": summary,
           "iterations_histogram": np.bincount([r["total_iterations"] for r in runs]).tolist(),
           "seed": seed}

    if fresh_trials:
        out["summary_fresh_mode"] = run_fresh(G, k, N, M, fresh_trials, seed)
    print(f"{label:18s} N={N:4d} M={M:2d} qubits={out['num_qubits']} "
          f"mean iters={summary['mean_iterations']:.2f} "
          f"pi/4 sqrt(N/M)={summary['pi4_sqrt_N_over_M'] or float('nan'):.2f} "
          f"correct={summary['correct_answer_rate']:.4f} ({sim_seconds:.1f}s)", flush=True)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=2000)
    parser.add_argument("--fresh-trials", type=int, default=500)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--fresh-only", action="store_true",
                        help="only redo the validation with fresh Aer executions, keep the rest")
    args = parser.parse_args()
    folder = results_dir("multiple")
    if args.fresh_only:
        with open(f"{folder}/multiple_solutions.json", encoding="utf-8") as f:
            results = json.load(f)["instances"]
        for idx, r in enumerate(results):
            if r["label"] in FRESH_INSTANCES:
                r["summary_fresh_mode"] = run_fresh(load(r["dataset"]), r["k"], r["N"], r["M"],
                                                    args.fresh_trials, args.seed + idx)
                print(r["label"], "fresh:", r["summary_fresh_mode"], flush=True)
    else:
        results = []
        for idx, (label, name, k) in enumerate(MULTIPLE_INSTANCES):
            fresh = args.fresh_trials if label in FRESH_INSTANCES else 0
            results.append(run_instance(label, name, k, args.trials, args.seed + idx, fresh))
    save_json({"instances": results, "environment": environment()}, f"{folder}/multiple_solutions.json")

    rows = []
    for r in results:
        s = r["summary_distribution_mode"]
        rows.append({
            "instance": r["label"], "n": r["n"], "k": r["k"], "N": r["N"], "M": r["M"],
            "qubits": r["num_qubits"], "budget": round(r["budget"], 1),
            "pi/4 sqrt(N/M)": round(s["pi4_sqrt_N_over_M"], 2) if s["pi4_sqrt_N_over_M"] else "-",
            "mean iterations": round(s["mean_iterations"], 2),
            "std": round(s["std_iterations"], 2), "median": s["median_iterations"],
            "p90": s["p90_iterations"], "mean rounds": round(s["mean_rounds"], 2),
            "correct answer": f"{s['correct_answer_rate']:.4f}",
            "fresh-mode mean iterations": round(r["summary_fresh_mode"]["mean_iterations"], 2)
            if "summary_fresh_mode" in r else "-",
        })
    with open(f"{folder}/multiple_solutions_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
