# Implementation – Dominating Set using Grover's algorithm

Authors: Filippo Giorgi, Davide Chirichella (QPROG, Stockholm University).

## Files

| File | Content |
|---|---|
| `graph.py` | `Graph` class (Section 1.1): `n`, `adj_list`, `print()`, `set_number_vertices(n)`, `add_edge(u, v)`, `read_from_file(filename)` |
| `dominating_set_circuits.py` | `Adj` (1.2), `Equal` and `Dominated` (1.3), `AllDominated` (1.4), `Less`, `Ordered`, `Verifier` (1.5); `VerifierHint` = verifier exactly as in Hint 3; qubit layout and qubit counts |
| `grover.py` | Grover's algorithm: phase oracle, diffusion operator, unique solution (1.6), simplified BBHT algorithm (1.8), `GroverSampler` |
| `classical.py` | Brute-force checks: dominating sets of size k, number of solutions M, decoding of measured bit strings |
| `main.py` | Command-line program |
| `tests/test_circuits.py` | Correctness tests of every function (results in `../Experiments/results/correctness/`) |

Only the gates X, CNOT, CCNOT and multicontrolled NOT (`MCXGate`) are used in the circuits of
the Boolean functions; H (and an H–MCX–H multicontrolled Z) appear only in the output-qubit
preparation and in the diffusion operator.

## Installation

```
pip install -r requirements.txt
```

Tested with Python 3.13.18, Qiskit 2.6.3, Qiskit Aer 0.18.4, NumPy 2.5.3, Matplotlib 3.11.2.

## Usage

```
python main.py ../Experiments/datasets/fig1c_two_stars_joined.txt 2 --mode unique     # Section 1.6
python main.py ../Experiments/datasets/path4.txt 2 --mode multiple                     # Section 1.8
python main.py ../Experiments/datasets/fig1d_two_stars_isolated.txt 3 --mode info      # qubits, gates, brute force
python tests/test_circuits.py            # full correctness tests (add --quick for a shorter run)
```

Graph files: first line `n` (a power of 2), then one edge `u v` per line.

## Using the functions directly

```python
from qiskit import QuantumCircuit
from graph import Graph
from dominating_set_circuits import Verifier, verifier_layout

G = Graph.from_file("../Experiments/datasets/fig1c_two_stars_joined.txt")
layout = verifier_layout(G.n, k=2)          # A_list, b, AUX and the number of qubits
qc = QuantumCircuit(layout["num_qubits"])
Verifier(G, qc, layout["A_list"], layout["AUX"], layout["b"])
```
