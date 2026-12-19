"""Choice of the iteration budget for the simplified BBHT algorithm (Section 1.8).

The simplified BBHT algorithm stops and answers "no solution" when the total
number of Grover iterations exceeds  c * sqrt(N). A larger c makes a wrong
"no solution" answer less likely when solutions exist, but costs more
iterations when there is no solution (then the whole budget is always used).

To choose c we simulate the *classical model* of the algorithm: a round with
j Grover iterations succeeds with probability sin^2((2j+1) theta),
sin(theta) = sqrt(M/N) (the measured probabilities of our circuits agree with
this formula, see the unique-solution experiment). For every N and M we
estimate by Monte Carlo
  * the probability that the budget is exhausted before a solution is found
    (false "no solution" answer), as a function of c,
  * the expected total number of iterations when there is no budget.
The worst case is M = 1.

Usage:  python budget_analysis.py
Output: Experiments/results/budget/budget_analysis.json and .csv
"""

import csv
import math

import numpy as np

from common import results_dir, save_json

LAMBDA = 6 / 5


def bbht_iterations_until_success(N, M, rng, runs, max_rounds=10000):
    """Total Grover iterations used by the simplified BBHT algorithm until the
    first success, for `runs` independent runs (no budget)."""
    th = math.asin(math.sqrt(M / N))
    totals = np.zeros(runs)
    before = np.zeros(runs)
    for r in range(runs):
        m, total = 1.0, 0
        for _ in range(max_rounds):
            j = int(rng.integers(0, math.ceil(m)))
            previous = total
            total += j
            if rng.random() < math.sin((2 * j + 1) * th) ** 2:
                break
            m = min(LAMBDA * m, math.sqrt(N))
        totals[r] = total
        before[r] = previous
    return totals, before


def false_negative_probability(before, N, c):
    # The algorithm stops (answering "no solution") after an unsuccessful
    # round in which the total exceeds the budget. Totals only grow, so a run
    # fails iff the total *before its successful round* exceeds c*sqrt(N).
    return float(np.mean(before > c * math.sqrt(N)))


def main():
    rng = np.random.default_rng(2026)
    runs = 20000
    cases = [(4, 1), (8, 1), (16, 1), (64, 1), (512, 1), (4096, 1), (16, 3), (64, 7), (64, 16)]
    factors = [1, 2, 3, 4, 5, 6, 8]
    rows, out = [], []
    for N, M in cases:
        totals, before = bbht_iterations_until_success(N, M, rng, runs)
        entry = {"N": N, "M": M, "runs": runs,
                 "mean_iterations": float(totals.mean()),
                 "p95_iterations": float(np.percentile(totals, 95)),
                 "pi4_sqrt_N_over_M": math.pi / 4 * math.sqrt(N / M),
                 "false_negative": {str(c): false_negative_probability(before, N, c) for c in factors}}
        out.append(entry)
        row = {"N": N, "M": M, "mean iterations": round(entry["mean_iterations"], 2),
               "mean / sqrt(N/M)": round(entry["mean_iterations"] / math.sqrt(N / M), 2)}
        for c in factors:
            row[f"P(fail) c={c}"] = round(entry["false_negative"][str(c)], 4)
        rows.append(row)
        print(row, flush=True)
    folder = results_dir("budget")
    save_json(out, f"{folder}/budget_analysis.json")
    with open(f"{folder}/budget_analysis.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
