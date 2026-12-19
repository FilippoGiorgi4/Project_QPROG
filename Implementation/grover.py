"""Grover's algorithm with the Dominating Set verifier as oracle (Sections 1.6 and 1.8).

The structure follows the code of Lecture 05 (hadamards, X_gates,
diffusion_operator, quantum_search), generalised to arbitrary lists of
input qubits.
"""

import math
import time

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

from classical import decode_bitstring, is_valid_list
from dominating_set_circuits import Verifier, mcx, verifier_layout

LAMBDA = 6 / 5            # growth factor of the simplified BBHT algorithm
DEFAULT_BUDGET_FACTOR = 4  # budget = DEFAULT_BUDGET_FACTOR * sqrt(N) Grover iterations


# ----------------------------------------------------------------------
# Building blocks (as in Lecture 05)
# ----------------------------------------------------------------------
def hadamards(circuit, qubits):
    for q in qubits:
        circuit.h(q)


def X_gates(circuit, qubits):
    for q in qubits:
        circuit.x(q)


def diffusion_operator(circuit, inputs):
    """Implements I - 2|phi><phi| = -W on the input qubits (W = Grover diffusion).

    H on all inputs, X on all inputs, a multicontrolled Z (H - MCX - H on the
    last input) and the inverse of the first two layers.
    """
    inputs = list(inputs)
    hadamards(circuit, inputs)
    X_gates(circuit, inputs)
    circuit.h(inputs[-1])
    mcx(circuit, inputs[:-1], inputs[-1])
    circuit.h(inputs[-1])
    X_gates(circuit, inputs)
    hadamards(circuit, inputs)


def phase_oracle(G, circuit, layout):
    """The verifier used as oracle. With the output qubit b in |->, phase
    kickback gives |x>|-> -> (-1)^Verifier(x) |x>|->. All auxiliary qubits
    are returned to |0> by the verifier, so no garbage is left behind."""
    Verifier(G, circuit, layout["A_list"], layout["AUX"], layout["b"])


def grover_circuit(G, k, iterations, measure=True, save_probabilities=False):
    """Grover circuit searching the k*log2(n) input qubits with `iterations`
    applications of oracle + diffusion. Returns (circuit, layout).

    If save_probabilities is True, the exact probabilities of the input
    register are stored (Aer instruction save_probabilities, label "p_j")
    before the first iteration and after every iteration j. This gives the
    success probability for every j = 0..iterations from a single run; it
    does not change the state.
    """
    layout = verifier_layout(G.n, k)
    inputs = layout["inputs"]
    qc = QuantumCircuit(layout["num_qubits"], len(inputs))
    qc.x(layout["b"])            # output qubit in |-> = H|1>
    qc.h(layout["b"])
    hadamards(qc, inputs)         # uniform superposition over all n^k lists
    if save_probabilities:
        qc.save_probabilities(inputs, label="p_0")
    for j in range(1, iterations + 1):
        phase_oracle(G, qc, layout)
        diffusion_operator(qc, inputs)
        if save_probabilities:
            qc.save_probabilities(inputs, label=f"p_{j}")
    if measure:
        qc.measure(inputs, list(range(len(inputs))))
    return qc, layout


# ----------------------------------------------------------------------
# Theory
# ----------------------------------------------------------------------
def search_space_size(n, k):
    """N = 2^(k log2 n) = n^k (all lists of k vertices, ordered or not)."""
    return n ** k


def theta(N, M):
    return math.asin(math.sqrt(M / N))


def success_probability(N, M, j):
    """Probability of measuring a marked list after j iterations: sin^2((2j+1) theta)."""
    if M == 0:
        return 0.0
    return math.sin((2 * j + 1) * theta(N, M)) ** 2


def iterations_unique(n, k):
    """floor(pi/4 * sqrt(n^k)) iterations for a unique solution (rounded down)."""
    return math.floor(math.pi / 4 * math.sqrt(search_space_size(n, k)))


def optimal_iterations(N, M):
    """floor(pi/4 * sqrt(N/M)), the number of iterations used when M is known."""
    return math.floor(math.pi / 4 * math.sqrt(N / M))


# ----------------------------------------------------------------------
# Simulation
# ----------------------------------------------------------------------
def default_simulator(seed=None):
    """Statevector simulator (Grover needs the full state, the input is a superposition).

    Single precision and no gate fusion: the circuit consists almost only of
    X / CNOT / multicontrolled NOT gates, for which Aer's gate fusion (which
    merges gates into dense matrices) made the simulation 2-3 times slower
    in our measurements. All gates except a few H are permutations, so single
    precision does not affect the results.
    """
    return AerSimulator(method="statevector", precision="single",
                        fusion_enable=False, seed_simulator=seed)


def transpile_for(circuit, simulator):
    """Transpile for the simulator. Optimization level 1 only removes
    cancelling gate pairs (e.g. X X), it keeps the gate set unchanged."""
    return transpile(circuit, simulator, optimization_level=1)


def run_grover(G, k, iterations, shots=1024, simulator=None, seed=None):
    """Build, transpile and run the Grover circuit. Returns a result dict."""
    simulator = simulator or default_simulator(seed)
    t0 = time.perf_counter()
    qc, layout = grover_circuit(G, k, iterations)
    tqc = transpile_for(qc, simulator)
    t1 = time.perf_counter()
    counts = simulator.run(tqc, shots=shots).result().get_counts()
    t2 = time.perf_counter()
    L = layout["L"]
    lists = {tuple(decode_bitstring(s, k, L)): c for s, c in counts.items()}
    valid = sum(c for lst, c in lists.items() if is_valid_list(G, list(lst)))
    best = max(lists.items(), key=lambda item: item[1])
    return {
        "iterations": iterations,
        "num_qubits": layout["num_qubits"],
        "shots": shots,
        "counts": lists,
        "valid_shots": valid,
        "success_rate": valid / shots,
        "most_frequent": list(best[0]),
        "most_frequent_count": best[1],
        "build_transpile_seconds": t1 - t0,
        "simulation_seconds": t2 - t1,
    }


def grover_unique(G, k, shots=1024, simulator=None, seed=None):
    """Section 1.6: Grover search assuming exactly one accepted list."""
    return run_grover(G, k, iterations_unique(G.n, k), shots, simulator, seed)


class GroverSampler:
    """Returns one measurement of the Grover circuit with j iterations.

    mode="fresh":        every call runs the circuit with j iterations and shots=1.
    mode="pool":         the circuit for a given j is simulated once with many
                         shots (memory=True keeps every single shot) and calls
                         return these shots one after the other.
    mode="distribution": ONE circuit with j_max iterations is simulated, storing
                         the exact output distribution of the input register
                         after every iteration j = 0..j_max (save_probabilities);
                         a call for j draws one outcome from the distribution
                         for j.
    Measurement outcomes are independent samples of the output distribution of
    the circuit, so the three modes are statistically equivalent; "pool" and
    "distribution" are much faster when the algorithm is repeated many times.
    """

    def __init__(self, G, k, mode="fresh", pool_size=4096, simulator=None, seed=None,
                 j_max=None):
        self.G, self.k, self.mode, self.pool_size = G, k, mode, pool_size
        self.simulator = simulator or default_simulator(seed)
        self.L = verifier_layout(G.n, k)["L"]
        self._circuits = {}
        self._pools = {}
        self.simulation_seconds = 0.0
        self.rng = np.random.default_rng(seed)
        self._distributions = None
        if j_max is None:
            j_max = math.ceil(math.sqrt(search_space_size(G.n, k))) - 1
        self.j_max = j_max

    def distributions(self):
        """Exact probabilities of the input register after j = 0..j_max iterations."""
        if self._distributions is None:
            qc, layout = grover_circuit(self.G, self.k, self.j_max, measure=False,
                                        save_probabilities=True)
            t0 = time.perf_counter()
            data = self.simulator.run(transpile_for(qc, self.simulator)).result().data(0)
            self.simulation_seconds += time.perf_counter() - t0
            dists = []
            for j in range(self.j_max + 1):
                p = np.clip(np.asarray(data[f"p_{j}"], dtype=float), 0, None)
                dists.append(p / p.sum())
            self._distributions = dists
        return self._distributions

    def _decode_index(self, index):
        mask = (1 << self.L) - 1
        return [(index >> (i * self.L)) & mask for i in range(self.k)]

    def _circuit(self, j):
        if j not in self._circuits:
            qc, _ = grover_circuit(self.G, self.k, j)
            self._circuits[j] = transpile_for(qc, self.simulator)
        return self._circuits[j]

    def _run(self, j, shots):
        t0 = time.perf_counter()
        # A new simulator seed for every execution: with a fixed seed, repeated
        # one-shot executions of the same circuit would return the same outcome.
        seed = int(self.rng.integers(2**31 - 1))
        memory = self.simulator.run(self._circuit(j), shots=shots, memory=True,
                                    seed_simulator=seed).result().get_memory()
        self.simulation_seconds += time.perf_counter() - t0
        return memory

    def sample(self, j):
        if self.mode == "distribution":
            p = self.distributions()[j]
            return self._decode_index(int(self.rng.choice(len(p), p=p)))
        if self.mode == "fresh":
            bitstring = self._run(j, 1)[0]
        else:
            pool = self._pools.get(j)
            if not pool:
                pool = list(reversed(self._run(j, self.pool_size)))
                self._pools[j] = pool
            bitstring = pool.pop()
        return decode_bitstring(bitstring, self.k, self.L)


def bbht_search(G, k, sampler=None, rng=None, budget_factor=DEFAULT_BUDGET_FACTOR,
                lam=LAMBDA, max_rounds=100000):
    """Section 1.8: simplified Boyer-Brassard-Hoyer-Tapp algorithm.

    m = 1; repeat: pick j uniformly in {0, ..., ceil(m)-1}, run Grover with j
    iterations, check the measured list classically; stop on success,
    otherwise m = min(lam * m, sqrt(N)). If the total number of Grover
    iterations exceeds budget_factor * sqrt(N) without success, report that
    there is no solution.
    """
    sampler = sampler or GroverSampler(G, k)
    rng = rng if rng is not None else np.random.default_rng()
    N = search_space_size(G.n, k)
    budget = budget_factor * math.sqrt(N)
    m, total, history = 1.0, 0, []
    for _ in range(max_rounds):
        j = int(rng.integers(0, math.ceil(m)))
        measured = sampler.sample(j)
        total += j
        ok = is_valid_list(G, measured)
        history.append((j, measured, ok))
        if ok:
            return {"found": True, "solution": measured, "total_iterations": total,
                    "rounds": len(history), "history": history, "budget": budget}
        if total > budget:
            break
        m = min(lam * m, math.sqrt(N))
    return {"found": False, "solution": None, "total_iterations": total,
            "rounds": len(history), "history": history, "budget": budget}
