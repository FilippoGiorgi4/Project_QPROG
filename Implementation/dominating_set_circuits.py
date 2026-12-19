"""Quantum circuits for the Dominating Set verifier (Sections 1.2 - 1.5).

All functions below only use the gates X, CNOT, CCNOT and multicontrolled
NOT (``MCXGate``), as required by the assignment.

Conventions (same as the assignment glossary)
---------------------------------------------
* A register is a Python list of qubit indices; ``A[0]`` is the least
  significant bit.
* ``A_list`` is a list ``[A_1, ..., A_k]`` of registers, each storing one
  vertex with L = log2(n) bits.
* ``AUX`` is a list of auxiliary qubits. Every function assumes that the
  auxiliary qubits it uses are |0> before the call and leaves them in |0>
  after the call. A function only uses a prefix of ``AUX``; the remaining
  qubits are passed on to the functions it calls, so auxiliary qubits are
  reused as much as possible.
* "Sets qubit b to 1 iff condition" means: b is flipped iff the condition
  holds. Applying a function twice therefore restores b.
"""

from qiskit import QuantumCircuit
from qiskit.circuit.library import MCXGate


# ----------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------
def num_bits(n):
    """Number of bits L = log2(n) used to store a vertex. n must be a power of 2."""
    if n < 2 or n & (n - 1):
        raise ValueError(f"the number of vertices must be a power of 2 (>= 2), got {n}")
    return n.bit_length() - 1


def bits_of(value, length):
    """Bits of ``value``, least significant first."""
    return [(value >> i) & 1 for i in range(length)]


def mcx(circuit, controls, target):
    """NOT on ``target`` controlled by all qubits in ``controls``.

    0 controls -> X, 1 control -> CNOT, 2 controls -> CCNOT,
    more controls -> MCXGate.
    """
    controls = list(controls)
    if len(controls) == 0:
        circuit.x(target)
    elif len(controls) == 1:
        circuit.cx(controls[0], target)
    elif len(controls) == 2:
        circuit.ccx(controls[0], controls[1], target)
    else:
        circuit.append(MCXGate(len(controls)), controls + [target])


def set_bits(circuit, A, X):
    """Apply X to A[i] for every i with X[i] = 1 (writes the bit list X into A)."""
    for qubit, bit in zip(A, X):
        if bit:
            circuit.x(qubit)


def _order_patterns(patterns):
    """Greedy ordering of the patterns that keeps consecutive patterns close in
    Hamming distance, so that few X gates have to be toggled between them.
    All the gates have the same target, so they commute and any order is valid.
    """
    remaining = [list(p) for p in dict.fromkeys(tuple(p) for p in patterns)]
    if len(remaining) != len(patterns):
        # the same pattern twice would flip the target twice (no effect);
        # keep the semantics exactly: duplicated patterns cancel in pairs
        from collections import Counter
        counts = Counter(tuple(p) for p in patterns)
        remaining = [list(p) for p, c in counts.items() if c % 2 == 1]
    ordered = []
    current = [1] * (len(remaining[0]) if remaining else 0)  # no X applied <=> pattern of ones
    while remaining:
        best = min(range(len(remaining)),
                   key=lambda i: sum(a != b for a, b in zip(remaining[i], current)))
        current = remaining.pop(best)
        ordered.append(current)
    return ordered


def pattern_controlled_nots(circuit, controls, patterns, target):
    """Flip ``target`` once for every pattern p in ``patterns`` that equals the
    current value of the ``controls`` qubits.

    Each pattern is a list of bits (one per control qubit). A control that
    must be 0 is turned into a control on 1 by surrounding the
    multicontrolled NOT with X gates. Instead of applying the X gates before
    and after every gate (X X = I between two consecutive gates), we only
    toggle the qubits whose required value changes from one pattern to the
    next, and restore everything at the end. The resulting circuit is
    identical to the naive one with the cancelling X pairs removed. The
    patterns are visited in a greedy order that keeps consecutive patterns
    close, which further reduces the number of X gates.
    """
    flipped = [0] * len(controls)  # 1 if an X is currently applied to the qubit
    for pattern in _order_patterns(patterns):
        for i, bit in enumerate(pattern):
            want = 1 - bit  # an X is needed iff the control must be 0
            if flipped[i] != want:
                circuit.x(controls[i])
                flipped[i] = want
        mcx(circuit, controls, target)
    for i, f in enumerate(flipped):
        if f:
            circuit.x(controls[i])


# ----------------------------------------------------------------------
# 1.2 Adjacency circuit
# ----------------------------------------------------------------------
def Adj(G, circuit, A, B, b):
    """Flip b iff {number(A), number(B)} is an edge of G.

    For every edge {u, v} two multicontrolled NOTs are applied: one firing on
    (A, B) = (u, v) and one firing on (A, B) = (v, u). For a given input at
    most one of the gates fires. No auxiliary qubits are needed.
    """
    L = num_bits(G.n)
    if len(A) != L or len(B) != L:
        raise ValueError("A and B must have log2(G.n) qubits")
    patterns = []
    for u, v in G.edges():
        patterns.append(bits_of(u, L) + bits_of(v, L))
        patterns.append(bits_of(v, L) + bits_of(u, L))
    pattern_controlled_nots(circuit, list(A) + list(B), patterns, b)


def Equal(circuit, A, B, b):
    """Flip b iff number(A) = number(B). Uses no auxiliary qubits.

    CNOT from B[j] to A[j] makes A all zeros iff the numbers are equal; an
    X-wrapped multicontrolled NOT tests this; then everything is undone.
    """
    for a_q, b_q in zip(A, B):
        circuit.cx(b_q, a_q)
    for a_q in A:
        circuit.x(a_q)
    mcx(circuit, A, b)
    for a_q in A:
        circuit.x(a_q)
    for a_q, b_q in zip(A, B):
        circuit.cx(b_q, a_q)


# ----------------------------------------------------------------------
# 1.3 Dominated vertex
# ----------------------------------------------------------------------
def aux_dominated(k):
    """Auxiliary qubits used by Dominated: one qubit d_i per vertex in the list."""
    return k


def _dominated_terms(G, circuit, A_list, B, d):
    # d_i ^= [A_i adjacent to B] xor [A_i = B]. Without self-loops at most one
    # of the two conditions holds, so d_i = 1 iff A_i dominates B.
    for A, d_i in zip(A_list, d):
        Adj(G, circuit, A, B, d_i)
        Equal(circuit, A, B, d_i)


def Dominated(G, circuit, A_list, B, AUX, b):
    """Flip b iff number(B) = number(A_i) or {number(B), number(A_i)} is an
    edge of G for some i, i.e. iff vertex number(B) is dominated by the set
    {number(A_1), ..., number(A_k)}.

    The OR d_1 v ... v d_k is computed with De Morgan's law:
    NOT(NOT d_1 AND ... AND NOT d_k).
    """
    k = len(A_list)
    if len(AUX) < aux_dominated(k):
        raise ValueError(f"Dominated needs {aux_dominated(k)} auxiliary qubits")
    d = list(AUX[:k])
    _dominated_terms(G, circuit, A_list, B, d)          # compute d_1..d_k
    for q in d:
        circuit.x(q)
    mcx(circuit, d, b)                                   # b ^= AND of NOT d_i
    for q in d:
        circuit.x(q)
    circuit.x(b)                                         # b ^= 1  => b ^= OR d_i
    _dominated_terms(G, circuit, A_list, B, d)          # uncompute d_1..d_k


# ----------------------------------------------------------------------
# 1.4 All vertices dominated
# ----------------------------------------------------------------------
def aux_all_dominated(n, k):
    """log2(n) qubits for B, n qubits e_0..e_{n-1}, k qubits for Dominated."""
    return num_bits(n) + n + aux_dominated(k)


def _all_dominated_terms(G, circuit, A_list, B, e, rest):
    # e_v ^= [v is dominated], for every vertex v. B is written with X gates;
    # between two consecutive vertices only the bits that change are toggled
    # (identical to "write v, apply Dominated, erase v" with X X pairs removed).
    L = len(B)
    current = 0
    for v in range(G.n):
        set_bits(circuit, B, bits_of(current ^ v, L))
        current = v
        Dominated(G, circuit, A_list, B, rest, e[v])
    set_bits(circuit, B, bits_of(current, L))          # B back to |0>


def AllDominated(G, circuit, A_list, AUX, b, extra_controls=()):
    """Flip b iff every vertex of G is dominated by {number(A_1), ..., number(A_k)}.

    This is the verifier for the dominating set problem with k fixed.
    AUX layout: [B (log2 n qubits) | e_0..e_{n-1} | auxiliary qubits of Dominated].

    Optional ``extra_controls``: qubits added as controls of the final
    multicontrolled NOT, so that b is flipped iff all vertices are dominated
    AND all extra controls are |1>. This is the "controlled version" of the
    function; Verifier uses it to avoid a second application of AllDominated.
    """
    n, k = G.n, len(A_list)
    L = num_bits(n)
    if len(AUX) < aux_all_dominated(n, k):
        raise ValueError(f"AllDominated needs {aux_all_dominated(n, k)} auxiliary qubits")
    B = list(AUX[:L])
    e = list(AUX[L:L + n])
    rest = list(AUX[L + n:])
    _all_dominated_terms(G, circuit, A_list, B, e, rest)   # compute e_v
    mcx(circuit, e + list(extra_controls), b)              # b ^= AND of all e_v (and controls)
    _all_dominated_terms(G, circuit, A_list, B, e, rest)   # uncompute e_v


# ----------------------------------------------------------------------
# 1.5 Ordered lists and the verifier
# ----------------------------------------------------------------------
def Less(circuit, A, B, b):
    """Flip b iff number(A) < number(B). Uses no auxiliary qubits.

    After CNOT B[i] -> A[i], A[i] = 1 exactly where A and B differ. For each
    position j a multicontrolled NOT fires iff A[i] = 0 for all i > j,
    A[j] = 1 and B[j] = 1 (the most significant difference is at j and there
    B has a 1, so A < B). At most one of the gates fires.
    """
    L = len(A)
    if len(B) != L:
        raise ValueError("A and B must have the same length")
    for i in range(L):
        circuit.cx(B[i], A[i])
    # j runs from the most significant position down. Before the gate for j,
    # the qubits A[j+1..L-1] carry an X so that they act as controls on 0.
    for j in range(L - 1, -1, -1):
        if j < L - 1:
            circuit.x(A[j + 1])
        mcx(circuit, [A[i] for i in range(j + 1, L)] + [A[j], B[j]], b)
    for i in range(1, L):
        circuit.x(A[i])
    for i in range(L):
        circuit.cx(B[i], A[i])


def aux_ordered(k):
    """Auxiliary qubits used by Ordered: c_1..c_{k-1}."""
    return max(k - 1, 0)


def Ordered(circuit, A_list, AUX, b):
    """Flip b iff number(A_1) < number(A_2) < ... < number(A_k).

    For k = 1 the condition always holds, so b is simply flipped.
    """
    k = len(A_list)
    if k == 1:
        circuit.x(b)
        return
    if len(AUX) < aux_ordered(k):
        raise ValueError(f"Ordered needs {aux_ordered(k)} auxiliary qubits")
    c = list(AUX[:k - 1])
    for i in range(k - 1):
        Less(circuit, A_list[i], A_list[i + 1], c[i])
    mcx(circuit, c, b)
    for i in reversed(range(k - 1)):
        Less(circuit, A_list[i], A_list[i + 1], c[i])


def aux_verifier(n, k):
    """One qubit o plus the qubits shared by Ordered and AllDominated."""
    return 1 + max(aux_ordered(k), aux_all_dominated(n, k))


def Verifier(G, circuit, A_list, AUX, b):
    """Flip b iff the list is strictly increasing and {number(A_1), ...,
    number(A_k)} is a dominating set of G. This is the oracle used by Grover.

    AUX layout: [o | qubits shared by Ordered and AllDominated].

    1. Ordered writes [A_1 < ... < A_k] into o.
    2. AllDominated is applied with o as an extra control of its final
       multicontrolled NOT, so it flips b iff o = 1 and all vertices are
       dominated, i.e. iff the list is ordered and dominating.
    3. Ordered is applied again to reset o.
    Compared with Hint 3 (see VerifierHint) this saves the auxiliary qubit a
    and applies AllDominated once instead of twice (half of the gates).
    """
    n, k = G.n, len(A_list)
    if len(AUX) < aux_verifier(n, k):
        raise ValueError(f"Verifier needs {aux_verifier(n, k)} auxiliary qubits")
    o = AUX[0]
    rest = list(AUX[1:])
    Ordered(circuit, A_list, rest, o)
    AllDominated(G, circuit, A_list, rest, b, extra_controls=[o])
    Ordered(circuit, A_list, rest, o)


def aux_verifier_hint(n, k):
    """Two qubits (o, a) plus the qubits shared by Ordered and AllDominated."""
    return 2 + max(aux_ordered(k), aux_all_dominated(n, k))


def VerifierHint(G, circuit, A_list, AUX, b):
    """Verifier exactly as described in Hint 3: Ordered into o, AllDominated
    into a, CCNOT(o, a, b), then reset a and o by repeating the computation.

    AUX layout: [o | a | qubits shared by Ordered and AllDominated].
    Kept for comparison; it uses one qubit more and twice as many
    AllDominated gates as Verifier.
    """
    n, k = G.n, len(A_list)
    if len(AUX) < aux_verifier_hint(n, k):
        raise ValueError(f"VerifierHint needs {aux_verifier_hint(n, k)} auxiliary qubits")
    o, a = AUX[0], AUX[1]
    rest = list(AUX[2:])
    Ordered(circuit, A_list, rest, o)
    AllDominated(G, circuit, A_list, rest, a)
    circuit.ccx(o, a, b)
    AllDominated(G, circuit, A_list, rest, a)
    Ordered(circuit, A_list, rest, o)


# ----------------------------------------------------------------------
# Qubit layout used by the tests and by Grover's algorithm
# ----------------------------------------------------------------------
def verifier_layout(n, k, variant="optimized"):
    """Qubit layout for the verifier of an n-vertex graph and lists of length k.

    Qubits 0 .. k*L-1 hold A_1, ..., A_k (A_1 first, each least significant
    bit first), qubit k*L is the output b, the remaining qubits are AUX.
    Returns a dict with the registers and the total number of qubits.
    """
    L = num_bits(n)
    A_list = [list(range(i * L, (i + 1) * L)) for i in range(k)]
    b = k * L
    n_aux = aux_verifier(n, k) if variant == "optimized" else aux_verifier_hint(n, k)
    AUX = list(range(k * L + 1, k * L + 1 + n_aux))
    return {"L": L, "A_list": A_list, "b": b, "AUX": AUX,
            "inputs": list(range(k * L)), "num_qubits": k * L + 1 + len(AUX)}


def verifier_qubit_count(n, k, variant="optimized"):
    """Optimized: k log n inputs + 1 output + 1 (o) + log n (B) + n (e_v) + k (d_i).
    Hint 3 variant: one more qubit (a)."""
    return verifier_layout(n, k, variant)["num_qubits"]


def build_verifier_circuit(G, k, variant="optimized"):
    """Return (circuit, layout) where circuit applies the verifier once."""
    layout = verifier_layout(G.n, k, variant)
    qc = QuantumCircuit(layout["num_qubits"])
    fn = Verifier if variant == "optimized" else VerifierHint
    fn(G, qc, layout["A_list"], layout["AUX"], layout["b"])
    return qc, layout
