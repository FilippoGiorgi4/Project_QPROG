"""Produce the plots (PNG) and tables (CSV, Markdown, LaTeX) used in the report
from the JSON/CSV results of the other scripts.

Usage:  python make_figures_and_tables.py
Output: Experiments/results/plots/*.png and Experiments/results/tables/*
"""

import csv
import json
import math
import os
from collections import OrderedDict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from common import RESULTS, UNIQUE_INSTANCES, load, results_dir  # noqa: E402
from dominating_set_circuits import build_verifier_circuit, verifier_qubit_count  # noqa: E402
from grover import success_probability  # noqa: E402

PLOTS = results_dir("plots")
TABLES = results_dir("tables")
BLUE, ORANGE, GREY = "#1f5aa6", "#d9822b", "#8a8a8a"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150, "savefig.bbox": "tight"})


def read_json(*parts):
    with open(os.path.join(RESULTS, *parts), encoding="utf-8") as f:
        return json.load(f)


def latex_escape(x):
    return (str(x).replace("_", "\\_").replace("%", "\\%").replace("{", "\\{")
            .replace("}", "\\}"))


def write_table(name, header, rows, latex_header=None, align=None):
    """Write the same table as CSV, Markdown and a LaTeX tabular body."""
    with open(os.path.join(TABLES, name + ".csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    with open(os.path.join(TABLES, name + ".md"), "w", encoding="utf-8") as f:
        f.write("| " + " | ".join(header) + " |\n|" + "---|" * len(header) + "\n")
        for r in rows:
            f.write("| " + " | ".join(str(x) for x in r) + " |\n")
    latex_header = latex_header or header
    align = align or "l" + "r" * (len(header) - 1)
    with open(os.path.join(TABLES, name + ".tex"), "w", encoding="utf-8") as f:
        f.write("\\begin{tabular}{" + align + "}\n\\toprule\n")
        f.write(" & ".join(latex_header) + " \\\\\n\\midrule\n")
        for r in rows:
            f.write(" & ".join(latex_escape(x) for x in r) + " \\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")


# ----------------------------------------------------------------------
# Unique solution
# ----------------------------------------------------------------------
def unique_results():
    rows, curves = [], OrderedDict()
    for label, name, k in UNIQUE_INSTANCES:
        path = os.path.join(RESULTS, "unique", f"{label}.json")
        if not os.path.exists(path):
            continue
        r = read_json("unique", f"{label}.json")
        best = r["top_outcomes"][0]
        rows.append([f"({label})", r["n"], k, r["N"], r["num_qubits"],
                     verifier_qubit_count(r["n"], k, "hint"), r["iterations"],
                     f"{r['theoretical_success']:.4f}",
                     f"{r['valid_shots']}/{r['shots']} = {r['measured_success_rate']:.4f}",
                     "{" + ", ".join(map(str, best["list"])) + "}",
                     f"{r['simulation_seconds']:.1f}"])
        sweep_path = os.path.join(RESULTS, "sweep", f"{label}.json")
        if os.path.exists(sweep_path):
            s = read_json("sweep", f"{label}.json")
            curves[label] = (s["j"], s["success_simulated"], r["N"], r["M"], r["iterations"])
        else:
            js = list(range(len(r["success_per_iteration_simulated"])))
            curves[label] = (js, r["success_per_iteration_simulated"], r["N"], r["M"], r["iterations"])
    write_table("unique_solution", ["graph", "n", "k", "N", "qubits", "qubits (Hint 3)", "iterations",
                                    "theory", "measured success", "most frequent", "sim. time [s]"],
                rows,
                ["Graph", "$n$", "$k$", "$N=n^k$", "Qubits", "Qubits (H3)", "Iter.",
                 "$\\sin^2((2j{+}1)\\theta)$", "Valid shots", "Most frequent", "Time [s]"],
                "lrrrrrrrrcr")

    if curves:
        fig, axes = plt.subplots(1, len(curves), figsize=(3.2 * len(curves), 2.9), sharey=True)
        axes = axes if len(curves) > 1 else [axes]
        for ax, (label, (js, sim, N, M, it)) in zip(axes, curves.items()):
            fine = [x / 20 for x in range(0, 20 * max(js) + 1)]
            ax.plot(fine, [math.sin((2 * x + 1) * math.asin(math.sqrt(M / N))) ** 2 for x in fine],
                    color=GREY, lw=1, label=r"$\sin^2((2j+1)\theta)$")
            ax.plot(js, sim, "o", color=BLUE, ms=4, label="simulated (Aer)")
            ax.axvline(it, color=ORANGE, ls="--", lw=1, label=r"$\lfloor \frac{\pi}{4}\sqrt{N}\rfloor$")
            ax.set_title(f"graph ({label}), N = {N}")
            ax.set_xlabel("Grover iterations j")
        axes[0].set_ylabel("P(measure the solution)")
        axes[-1].legend(fontsize=7, loc="lower right")
        fig.savefig(os.path.join(PLOTS, "unique_success_vs_iterations.png"))
        plt.close(fig)


def gate_count_table():
    rows = []
    for label, name, k in UNIQUE_INSTANCES:
        G = load(name)
        for variant in ("optimized", "hint"):
            qc, layout = build_verifier_circuit(G, k, variant)
            ops = qc.count_ops()
            rows.append([f"({label})", "Verifier" if variant == "optimized" else "Hint 3",
                         layout["num_qubits"], ops.get("x", 0), ops.get("cx", 0), ops.get("ccx", 0),
                         ops.get("mcx", 0), sum(ops.values())])
    write_table("verifier_gate_counts", ["graph", "variant", "qubits", "X", "CNOT", "CCNOT", "MCX", "total"],
                rows, ["Graph", "Variant", "Qubits", "X", "CNOT", "CCNOT", "MCX", "Total"], "llrrrrrr")


def qubit_formula_table():
    rows = []
    for n, k in [(4, 1), (4, 2), (8, 2), (8, 3), (16, 2), (16, 3), (32, 2)]:
        L = int(math.log2(n))
        rows.append([n, k, k * L, L, n, k, verifier_qubit_count(n, k), verifier_qubit_count(n, k, "hint")])
    write_table("qubit_counts", ["n", "k", "inputs k log n", "B", "e_v", "d_i", "Verifier", "Hint 3"], rows,
                ["$n$", "$k$", "Inputs $k\\log n$", "$B$", "$e_v$", "$d_i$", "Verifier", "Hint 3"], "rrrrrrrr")


# ----------------------------------------------------------------------
# Correctness
# ----------------------------------------------------------------------
def correctness_table():
    path = os.path.join(RESULTS, "correctness", "summary.csv")
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    write_table("correctness_detail",
                ["function", "instance", "qubits", "aux", "Aer cases", "Aer passed", "all inputs", "all passed"],
                [[r["function"], r["instance"], r["qubits"], r["aux_qubits"], r["aer_cases"], r["aer_passed"],
                  r["all_inputs"], r["classical_passed"]] for r in rows],
                ["Function", "Instance", "Qubits", "Aux", "Aer cases", "Passed", "All inputs", "Passed"],
                "llrrrrrr")
    agg = OrderedDict()
    for r in rows:
        a = agg.setdefault(r["function"], {"inst": 0, "maxq": 0, "aer": 0, "aerp": 0, "all": 0, "allp": 0})
        a["inst"] += 1
        a["maxq"] = max(a["maxq"], int(r["qubits"]))
        a["aer"] += int(r["aer_cases"])
        a["aerp"] += int(r["aer_passed"])
        a["all"] += int(r["all_inputs"])
        a["allp"] += int(r["classical_passed"])
    write_table("correctness_summary",
                ["function", "instances", "max qubits", "Aer cases passed", "all inputs passed"],
                [[f, a["inst"], a["maxq"], f"{a['aerp']}/{a['aer']}", f"{a['allp']}/{a['all']}"]
                 for f, a in agg.items()],
                ["Function", "Instances", "Max qubits", "Aer (MPS) cases passed", "Exhaustive check passed"],
                "lrrrr")


# ----------------------------------------------------------------------
# Multiple solutions and budget
# ----------------------------------------------------------------------
def multiple_results():
    path = os.path.join(RESULTS, "multiple", "multiple_solutions.json")
    if not os.path.exists(path):
        return
    data = read_json("multiple", "multiple_solutions.json")["instances"]
    rows = []
    for r in data:
        s = r["summary_distribution_mode"]
        fresh = r.get("summary_fresh_mode")
        rows.append([r["label"], r["N"], r["M"], r["num_qubits"],
                     f"{s['pi4_sqrt_N_over_M']:.2f}" if s["pi4_sqrt_N_over_M"] else "--",
                     f"{s['mean_iterations']:.2f}", f"{s['median_iterations']:.0f}",
                     f"{s['mean_rounds']:.2f}", f"{r['budget']:.1f}",
                     f"{100 * s['correct_answer_rate']:.2f}%",
                     f"{fresh['mean_iterations']:.2f}" if fresh else "--"])
    write_table("multiple_solutions",
                ["instance", "N", "M", "qubits", "pi/4 sqrt(N/M)", "mean iterations", "median",
                 "mean measurements", "budget", "correct answers", "fresh-mode mean"],
                rows,
                ["Instance", "$N$", "$M$", "Qubits", "$\\frac{\\pi}{4}\\sqrt{N/M}$", "Mean iter.",
                 "Median", "Meas.", "Budget", "Correct", "Fresh runs"], "lrrrrrrrrrr")

    with_sol = [r for r in data if r["M"] > 0]
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    xs = range(len(with_sol))
    means = [r["summary_distribution_mode"]["mean_iterations"] for r in with_sol]
    errs = [1.96 * r["summary_distribution_mode"]["std_iterations"] / math.sqrt(r["summary_distribution_mode"]["trials"])
            for r in with_sol]
    ref = [r["summary_distribution_mode"]["pi4_sqrt_N_over_M"] for r in with_sol]
    ax.bar([x - 0.2 for x in xs], means, 0.4, yerr=errs, color=BLUE, label="BBHT: mean total iterations (95% CI)")
    ax.bar([x + 0.2 for x in xs], ref, 0.4, color=ORANGE, label=r"$\frac{\pi}{4}\sqrt{N/M}$")
    ax.set_xticks(list(xs))
    ax.set_xticklabels([r["label"].replace(", ", "\n") + f"\nN={r['N']}, M={r['M']}" for r in with_sol],
                       fontsize=7)
    ax.set_ylabel("Grover iterations")
    ax.legend(fontsize=8)
    fig.savefig(os.path.join(PLOTS, "bbht_mean_iterations.png"))
    plt.close(fig)

    ncols = 6
    nrows = math.ceil(len(data) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(11, 2.3 * nrows))
    axes = axes.flatten()
    for ax, r in zip(axes, data):
        hist = r["iterations_histogram"]
        total = sum(hist)
        ax.bar(range(len(hist)), [h / total for h in hist], color=BLUE if r["M"] else GREY, width=0.85)
        ax.set_xlim(-0.8, max(len(hist) - 0.2, 4))
        ax.set_title(f"{r['label']} (N={r['N']}, M={r['M']})", fontsize=7.5)
        ax.tick_params(labelsize=7)
    for ax in axes[len(data):]:
        ax.axis("off")
    for row in range(nrows):
        axes[row * ncols].set_ylabel("fraction of runs", fontsize=8)
    fig.supxlabel("total number of Grover iterations of a BBHT run", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "bbht_iterations_histograms.png"))
    plt.close(fig)

    chosen = [d for d in data if d["label"] in ("P4, k=2", "Star3, k=2", "Stars+edges, k=2", "2xK4, k=2")]
    fig, axes = plt.subplots(1, len(chosen), figsize=(11, 2.6), sharey=True)
    for ax, r in zip(axes, chosen):
        js = list(range(len(r["success_per_j_simulated"])))
        th = math.asin(math.sqrt(r["M"] / r["N"]))
        fine = [x / 20 for x in range(0, 20 * max(js) + 1)]
        ax.plot(fine, [math.sin((2 * x + 1) * th) ** 2 for x in fine], "-", color=GREY, lw=1,
                label=r"$\sin^2((2j+1)\theta)$")
        ax.plot(js, r["success_per_j_simulated"], "o", color=BLUE, ms=4, label="simulated")
        ax.set_title(f"{r['label']} (N={r['N']}, M={r['M']})", fontsize=8)
        ax.set_xlabel("j")
    axes[0].set_ylabel("P(valid list)")
    axes[0].legend(fontsize=7)
    fig.savefig(os.path.join(PLOTS, "multiple_success_vs_iterations.png"))
    plt.close(fig)


def budget_results():
    path = os.path.join(RESULTS, "budget", "budget_analysis.json")
    if not os.path.exists(path):
        return
    data = read_json("budget", "budget_analysis.json")
    factors = [int(c) for c in data[0]["false_negative"]]
    rows = []
    for e in data:
        rows.append([e["N"], e["M"], f"{e['mean_iterations']:.2f}",
                     f"{e['mean_iterations'] / math.sqrt(e['N'] / e['M']):.2f}"]
                    + [f"{e['false_negative'][str(c)]:.4f}" for c in factors])
    write_table("budget_analysis", ["N", "M", "mean iterations", "mean/sqrt(N/M)"] + [f"c={c}" for c in factors],
                rows, ["$N$", "$M$", "Mean iter.", "Mean$/\\sqrt{N/M}$"] + [f"$c={c}$" for c in factors],
                "rr" + "r" * (2 + len(factors)))
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    for e in [d for d in data if d["M"] == 1]:
        ys = [max(e["false_negative"][str(c)], 1e-5) for c in factors]
        ax.semilogy(factors, ys, "o-", ms=3, label=f"N = {e['N']}")
    ax.axvline(4, color=ORANGE, ls="--", lw=1)
    ax.set_xlabel(r"budget factor c (budget = c$\sqrt{N}$ iterations)")
    ax.set_ylabel("P(wrong 'no solution'), M = 1")
    ax.set_ylim(5e-6, 1)
    ax.legend(fontsize=7)
    ax.text(4.1, 0.3, "chosen c = 4", color=ORANGE, fontsize=8)
    fig.savefig(os.path.join(PLOTS, "budget_false_negative.png"))
    plt.close(fig)


if __name__ == "__main__":
    gate_count_table()
    qubit_formula_table()
    unique_results()
    correctness_table()
    multiple_results()
    budget_results()
    print("plots:", sorted(os.listdir(PLOTS)))
    print("tables:", sorted(os.listdir(TABLES)))
