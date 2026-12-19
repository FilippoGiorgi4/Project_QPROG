"""Draw small example circuits for the report (matplotlib drawer of Qiskit).

Usage:  python draw_circuits.py
Output: Experiments/results/plots/circuit_*.png
"""

import os

import matplotlib

matplotlib.use("Agg")
from qiskit import QuantumCircuit, QuantumRegister  # noqa: E402

from common import load, results_dir  # noqa: E402
from dominating_set_circuits import Adj, Dominated, Less  # noqa: E402

PLOTS = results_dir("plots")
STYLE = {"name": "bw", "fontsize": 11}


def regs(*specs):
    registers = [QuantumRegister(size, name) for name, size in specs]
    return registers, QuantumCircuit(*registers)


def draw(qc, filename, scale=0.7):
    fig = qc.draw("mpl", style=STYLE, scale=scale, fold=-1)
    fig.savefig(os.path.join(PLOTS, filename), dpi=170, bbox_inches="tight")


def main():
    # Less for 3-bit numbers
    (A, B, b), qc = regs(("A", 3), ("B", 3), ("b", 1))
    Less(qc, list(A), list(B), b[0])
    draw(qc, "circuit_less_3bit.png")

    # Adj for the path 0-1-2-3 (n = 4, 2-bit registers)
    G = load("path4")
    (A, B, b), qc = regs(("A", 2), ("B", 2), ("b", 1))
    Adj(G, qc, list(A), list(B), b[0])
    draw(qc, "circuit_adj_path4.png")

    # Dominated for the star with 3 leaves, k = 1
    G = load("fig1a_star3")
    (A, B, d, b), qc = regs(("A1", 2), ("B", 2), ("d", 1), ("b", 1))
    Dominated(G, qc, [list(A)], list(B), list(d), b[0])
    draw(qc, "circuit_dominated_star3_k1.png", scale=0.6)
    print(sorted(f for f in os.listdir(PLOTS) if f.startswith("circuit_")))


if __name__ == "__main__":
    main()
