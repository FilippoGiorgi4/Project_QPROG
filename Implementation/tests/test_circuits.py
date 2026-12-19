"""Correctness tests for every function of the project.

For each function and each test instance we build the circuit once, and for
every test case we
  1. initialise the input registers with numbers of up to 4 bits (X gates),
     the output qubit with a bit b0 (0 or 1) and the auxiliary qubits with |0>,
  2. apply the function,
  3. measure ALL qubits with Qiskit Aer (method "matrix_product_state", after
     transpiling the circuit for the simulator, as suggested in the assignment;
     the MPS simulator has no native MCX gate, so the transpiler decomposes it),
and check that
  * the output qubit equals b0 XOR f(inputs), where f is computed classically,
  * the input registers are unchanged,
  * every auxiliary qubit is back to |0>,
  * all shots give the same outcome (the circuits map basis states to basis states).

Because Aer simulation of the largest circuits is slow, some instances are
tested on a sample of inputs with Aer. In addition, every circuit is
evaluated on ALL possible inputs by a classical evaluation of the very same
Qiskit circuit (the gates X, CNOT, CCNOT and MCX act on basis states as
classical reversible gates), see `classical_evaluation`.

Usage:  python tests/test_circuits.py [--quick]
Results are written to Experiments/results/correctness/.
"""

import argparse
import csv
import itertools
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
IMPLEMENTATION = os.path.dirname(HERE)
ROOT = os.path.dirname(IMPLEMENTATION)
sys.path.insert(0, IMPLEMENTATION)

from qiskit import QuantumCircuit, transpile  # noqa: E402
from qiskit_aer import AerSimulator  # noqa: E402

from classical import is_dominating_set, is_valid_list  # noqa: E402
from dominating_set_circuits import (Adj, AllDominated, Dominated, Equal, Less,  # noqa: E402
                                     Ordered, Verifier, VerifierHint, aux_all_dominated,
                                     aux_dominated, aux_ordered, aux_verifier,
                                     aux_verifier_hint, num_bits)
from graph import Graph  # noqa: E402

DATASETS = os.path.join(ROOT, "Experiments", "datasets")
OUT = os.path.join(ROOT, "Experiments", "results", "correctness")
SHOTS = 4


def load(name):
    return Graph.from_file(os.path.join(DATASETS, name + ".txt"))


# ----------------------------------------------------------------------
# Test specification
# ----------------------------------------------------------------------
class FunctionTest:
    """A function applied to a fixed qubit layout.

    regs:   dict register name -> list of qubits (input registers)
    aux:    list of auxiliary qubits
    out:    output qubit
    apply:  function(circuit) applying the gates under test
    f:      function(values: dict) -> 0/1, classical expected value
    """

    def __init__(self, function, instance, regs, aux, out, apply, f):
        self.function, self.instance = function, instance
        self.regs, self.aux, self.out, self.apply, self.f = regs, list(aux), out, apply, f
        self.num_qubits = 1 + max([out] + list(aux) + [q for r in regs.values() for q in r])
        self.body = QuantumCircuit(self.num_qubits)
        apply(self.body)

    def all_cases(self):
        names = list(self.regs)
        ranges = [range(2 ** len(self.regs[nm])) for nm in names]
        return [dict(zip(names, vals)) for vals in itertools.product(*ranges)]

    def initial_bits(self, case, b0):
        bits = [0] * self.num_qubits
        for name, value in case.items():
            for t, q in enumerate(self.regs[name]):
                bits[q] = (value >> t) & 1
        bits[self.out] = b0
        return bits

    def check(self, case, b0, final_bits):
        initial = self.initial_bits(case, b0)
        expected_out = b0 ^ int(self.f(case))
        out_ok = final_bits[self.out] == expected_out
        inputs_ok = all(final_bits[q] == initial[q] for r in self.regs.values() for q in r)
        aux_ok = all(final_bits[q] == 0 for q in self.aux)
        return out_ok, inputs_ok, aux_ok, expected_out


def classical_evaluation(circuit, bits):
    """Evaluate a circuit made of X / CNOT / CCNOT / MCX gates on a basis state."""
    bits = list(bits)
    for instruction in circuit.data:
        name = instruction.operation.name
        qubits = [circuit.find_bit(q).index for q in instruction.qubits]
        if name == "x":
            bits[qubits[0]] ^= 1
        elif name in ("cx", "ccx", "mcx"):
            if all(bits[q] for q in qubits[:-1]):
                bits[qubits[-1]] ^= 1
        else:
            raise ValueError(f"gate {name} is not allowed in these circuits")
    return bits


# ----------------------------------------------------------------------
# Builders for every function
# ----------------------------------------------------------------------
def test_adj(name):
    G = load(name)
    L = num_bits(G.n)
    A, B, b = list(range(L)), list(range(L, 2 * L)), 2 * L
    return FunctionTest("Adj", name, {"A": A, "B": B}, [], b,
                        lambda qc: Adj(G, qc, A, B, b),
                        lambda c: c["B"] in G.adj_list[c["A"]])


def test_equal(L):
    A, B, b = list(range(L)), list(range(L, 2 * L)), 2 * L
    return FunctionTest("Equal", f"{L}-bit", {"A": A, "B": B}, [], b,
                        lambda qc: Equal(qc, A, B, b), lambda c: c["A"] == c["B"])


def test_less(L):
    A, B, b = list(range(L)), list(range(L, 2 * L)), 2 * L
    return FunctionTest("Less", f"{L}-bit", {"A": A, "B": B}, [], b,
                        lambda qc: Less(qc, A, B, b), lambda c: c["A"] < c["B"])


def _list_regs(k, L):
    return {f"A{i + 1}": list(range(i * L, (i + 1) * L)) for i in range(k)}


def _values(c, k):
    return [c[f"A{i + 1}"] for i in range(k)]


def test_ordered(k, L):
    regs = _list_regs(k, L)
    b = k * L
    aux = list(range(b + 1, b + 1 + aux_ordered(k)))
    A_list = list(regs.values())
    return FunctionTest("Ordered", f"k={k}, {L}-bit", regs, aux, b,
                        lambda qc: Ordered(qc, A_list, aux, b),
                        lambda c: all(x < y for x, y in zip(_values(c, k), _values(c, k)[1:])))


def test_dominated(name, k):
    G = load(name)
    L = num_bits(G.n)
    regs = _list_regs(k, L)
    regs["B"] = list(range(k * L, (k + 1) * L))
    b = (k + 1) * L
    aux = list(range(b + 1, b + 1 + aux_dominated(k)))
    A_list = [regs[f"A{i + 1}"] for i in range(k)]
    return FunctionTest("Dominated", f"{name}, k={k}", regs, aux, b,
                        lambda qc: Dominated(G, qc, A_list, regs["B"], aux, b),
                        lambda c: any(c["B"] == a or c["B"] in G.adj_list[a] for a in _values(c, k)))


def test_all_dominated(name, k):
    G = load(name)
    L = num_bits(G.n)
    regs = _list_regs(k, L)
    b = k * L
    aux = list(range(b + 1, b + 1 + aux_all_dominated(G.n, k)))
    A_list = list(regs.values())
    return FunctionTest("AllDominated", f"{name}, k={k}", regs, aux, b,
                        lambda qc: AllDominated(G, qc, A_list, aux, b),
                        lambda c: is_dominating_set(G, _values(c, k)))


def test_verifier(name, k, hint=False):
    G = load(name)
    L = num_bits(G.n)
    regs = _list_regs(k, L)
    b = k * L
    n_aux = aux_verifier_hint(G.n, k) if hint else aux_verifier(G.n, k)
    aux = list(range(b + 1, b + 1 + n_aux))
    A_list = list(regs.values())
    fn = VerifierHint if hint else Verifier
    return FunctionTest("VerifierHint" if hint else "Verifier", f"{name}, k={k}", regs, aux, b,
                        lambda qc: fn(G, qc, A_list, aux, b),
                        lambda c: is_valid_list(G, _values(c, k)))


# (test, maximum number of cases simulated with Aer; None = all cases)
def test_plan(quick=False):
    s = 0.25 if quick else 1.0
    lim = lambda x: max(4, int(x * s))  # noqa: E731
    return [
        (test_adj("edge2"), None), (test_adj("fig1a_star3"), None), (test_adj("path4"), None),
        (test_adj("fig1c_two_stars_joined"), None), (test_adj("fig1d_two_stars_isolated"), None),
        (test_adj("random16"), lim(256)),
        (test_equal(1), None), (test_equal(2), None), (test_equal(3), None), (test_equal(4), lim(256)),
        (test_less(1), None), (test_less(2), None), (test_less(3), None), (test_less(4), lim(256)),
        (test_ordered(1, 2), None), (test_ordered(2, 2), None), (test_ordered(3, 2), None),
        (test_ordered(4, 2), lim(256)), (test_ordered(2, 4), lim(256)), (test_ordered(3, 3), lim(256)),
        (test_dominated("fig1a_star3", 1), None), (test_dominated("fig1a_star3", 2), None),
        (test_dominated("path4", 2), None), (test_dominated("cycle4", 3), lim(256)),
        (test_dominated("fig1c_two_stars_joined", 2), lim(256)),
        (test_dominated("fig1d_two_stars_isolated", 3), lim(200)),
        (test_dominated("random16", 2), lim(200)),
        (test_all_dominated("fig1a_star3", 1), None), (test_all_dominated("fig1a_star3", 2), None),
        (test_all_dominated("fig1a_star3", 3), None), (test_all_dominated("path4", 2), None),
        (test_all_dominated("cycle4", 2), None),
        (test_all_dominated("fig1c_two_stars_joined", 2), None),
        (test_all_dominated("fig1d_two_stars_isolated", 3), lim(96)),
        (test_all_dominated("random16", 2), lim(12)),
        (test_verifier("fig1a_star3", 1), None), (test_verifier("fig1b_path3_isolated", 2), None),
        (test_verifier("path4", 2), None), (test_verifier("path4", 3), None),
        (test_verifier("fig1c_two_stars_joined", 2), None),
        (test_verifier("star7", 2), lim(64)),
        (test_verifier("fig1d_two_stars_isolated", 3), lim(128)),
        (test_verifier("random16", 2), lim(12)),
        (test_verifier("fig1a_star3", 1, hint=True), None),
        (test_verifier("fig1b_path3_isolated", 2, hint=True), None),
        (test_verifier("fig1c_two_stars_joined", 2, hint=True), lim(64)),
        (test_verifier("fig1d_two_stars_isolated", 3, hint=True), lim(48)),
        (test_verifier("random16", 2, hint=True), lim(8)),
    ]


def choose_cases(test, limit, rng):
    """All cases, or a sample that always contains every accepted input and
    as many rejected ones as needed (so both outcomes are tested)."""
    cases = test.all_cases()
    if limit is None or len(cases) <= limit:
        return cases
    positive = [c for c in cases if test.f(c)]
    negative = [c for c in cases if not test.f(c)]
    rng.shuffle(positive)
    rng.shuffle(negative)
    take_pos = positive[:limit // 2]
    return take_pos + negative[:limit - len(take_pos)]


# ----------------------------------------------------------------------
# Graph class tests (plain Python)
# ----------------------------------------------------------------------
def graph_class_tests():
    results = []

    def record(name, ok):
        results.append({"test": name, "passed": bool(ok)})

    g = Graph()
    g.set_number_vertices(5)
    record("set_number_vertices creates n empty sub-lists", g.n == 5 and g.adj_list == [[]] * 5)
    for u, v in [(0, 1), (0, 3), (1, 2), (1, 3), (2, 3)]:
        g.add_edge(u, v)
    record("example of the assignment gives adj_list [[1,3],[0,2,3],[1,3],[0,1,2],[]]",
           [sorted(x) for x in g.adj_list] == [[1, 3], [0, 2, 3], [1, 3], [0, 1, 2], []])
    g.add_edge(1, 0)
    record("adding an existing edge (in either order) adds nothing", sorted(g.adj_list[0]) == [1, 3])
    try:
        g.add_edge(2, 2)
        record("self-loop is rejected", False)
    except ValueError:
        record("self-loop is rejected", True)
    f = load("fig1c_two_stars_joined")
    record("read_from_file reads n and all edges", f.n == 8 and len(f.edges()) == 7)
    record("print() runs", f.to_string().startswith("Graph with n = 8"))
    return results


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="fewer Aer cases")
    parser.add_argument("--only", default=None, help="run only tests whose function name matches")
    parser.add_argument("--resume", action="store_true",
                        help="skip the tests already stored in partial_results.jsonl")
    args = parser.parse_args()
    os.makedirs(OUT, exist_ok=True)
    partial_path = os.path.join(OUT, "partial_results.jsonl")
    done = {}
    if args.resume and os.path.exists(partial_path):
        with open(partial_path, encoding="utf-8") as f:
            for line in f:
                rec = json.loads(line)
                done[(rec["summary"]["function"], rec["summary"]["instance"])] = rec
    elif os.path.exists(partial_path):
        os.remove(partial_path)
    sim = AerSimulator(method="matrix_product_state")

    graph_results = graph_class_tests()
    with open(os.path.join(OUT, "graph_class_tests.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["test", "passed"])
        w.writeheader()
        w.writerows(graph_results)
    print("Graph class:", sum(r["passed"] for r in graph_results), "/", len(graph_results), "passed")

    case_rows, summary = [], []
    for test, limit in test_plan(args.quick):
        if args.only and args.only != test.function:
            continue
        if (test.function, test.instance) in done:
            rec = done[(test.function, test.instance)]
            summary.append(rec["summary"])
            case_rows += rec["cases"]
            print(f"{test.function:13s} {test.instance:32s} (stored result reused)", flush=True)
            continue
        first_case_row = len(case_rows)
        rng = random.Random(f"{test.function}|{test.instance}")  # reproducible per test
        # --- exhaustive classical evaluation of the same circuit -----------
        t0 = time.perf_counter()
        all_cases = test.all_cases()
        classical_pass = 0
        for i, case in enumerate(all_cases):
            b0 = i % 2  # alternate the initial value of the output qubit
            final = classical_evaluation(test.body, test.initial_bits(case, b0))
            classical_pass += all(test.check(case, b0, final)[:3])
        t_classical = time.perf_counter() - t0

        # --- simulation with Qiskit Aer --------------------------------------
        t0 = time.perf_counter()
        cases = choose_cases(test, limit, rng)
        # qubits_initially_zero=False: the body is transpiled once and the
        # input X gates are added in front of it afterwards, so the
        # transpiler must not assume that any qubit is |0> when it
        # decomposes the multicontrolled NOTs (otherwise it may use input
        # qubits as clean ancillas).
        tbody = transpile(test.body, sim, optimization_level=1, qubits_initially_zero=False)
        b0s = [rng.randint(0, 1) for _ in cases]
        # Circuits are built batch by batch; large circuits are run in small
        # batches to keep the memory use low.
        batch = max(1, min(64, 400_000 // max(1, len(tbody.data))))
        counts_list = []
        for start in range(0, len(cases), batch):
            circuits = []
            for case, b0 in zip(cases[start:start + batch], b0s[start:start + batch]):
                init = QuantumCircuit(test.num_qubits, test.num_qubits)
                for q, bit in enumerate(test.initial_bits(case, b0)):
                    if bit:
                        init.x(q)
                init.compose(tbody, inplace=True)
                init.measure(range(test.num_qubits), range(test.num_qubits))
                circuits.append(init)
            result = sim.run(circuits, shots=SHOTS).result()
            counts_list += [result.get_counts(i) for i in range(len(circuits))]
            del circuits, result
        aer_pass = 0
        for case, b0, counts in zip(cases, b0s, counts_list):
            deterministic = len(counts) == 1
            bitstring = max(counts, key=counts.get)
            final = [int(c) for c in reversed(bitstring)]
            out_ok, inputs_ok, aux_ok, expected = test.check(case, b0, final)
            ok = deterministic and out_ok and inputs_ok and aux_ok
            aer_pass += ok
            case_rows.append({
                "function": test.function, "instance": test.instance,
                "inputs": " ".join(f"{k}={v}" for k, v in case.items()), "b0": b0,
                "expected_output": expected, "measured_output": final[test.out],
                "inputs_unchanged": inputs_ok, "aux_reset": aux_ok,
                "deterministic": deterministic, "passed": ok})
        t_aer = time.perf_counter() - t0
        row = {"function": test.function, "instance": test.instance,
               "qubits": test.num_qubits, "aux_qubits": len(test.aux),
               "aer_cases": len(cases), "aer_passed": aer_pass,
               "all_inputs": len(all_cases), "classical_passed": classical_pass,
               "aer_seconds": round(t_aer, 2), "classical_seconds": round(t_classical, 2)}
        summary.append(row)
        with open(partial_path, "a", encoding="utf-8") as f:
            f.write(json.dumps({"summary": row, "cases": case_rows[first_case_row:]}) + "\n")
        print(f"{test.function:13s} {test.instance:32s} qubits={test.num_qubits:3d} "
              f"Aer {aer_pass}/{len(cases)}  all inputs {classical_pass}/{len(all_cases)}  "
              f"({t_aer:.1f}s)", flush=True)

    suffix = "_" + args.only if args.only else ""
    with open(os.path.join(OUT, f"aer_test_cases{suffix}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(case_rows[0]))
        w.writeheader()
        w.writerows(case_rows)
    with open(os.path.join(OUT, f"summary{suffix}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    total_aer = sum(r["aer_cases"] for r in summary)
    passed_aer = sum(r["aer_passed"] for r in summary)
    total_all = sum(r["all_inputs"] for r in summary)
    passed_all = sum(r["classical_passed"] for r in summary)
    print(f"\nAer: {passed_aer}/{total_aer} cases passed; "
          f"exhaustive evaluation: {passed_all}/{total_all} inputs passed")
    return 0 if passed_aer == total_aer and passed_all == total_all else 1


if __name__ == "__main__":
    sys.exit(main())
