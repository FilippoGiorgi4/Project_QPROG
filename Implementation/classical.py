"""Classical (brute-force) routines used to check the quantum results."""

from itertools import combinations


def is_dominating_set(G, S):
    """True iff every vertex of G is in S or adjacent to a vertex of S."""
    S = set(S)
    return all(v in S or any(u in S for u in G.adj_list[v]) for v in range(G.n))


def is_valid_list(G, vertices):
    """True iff the list is strictly increasing and its set is a dominating set.

    This is exactly the function computed by the quantum Verifier.
    """
    increasing = all(vertices[i] < vertices[i + 1] for i in range(len(vertices) - 1))
    return increasing and is_dominating_set(G, vertices)


def dominating_sets_of_size(G, k):
    """All dominating sets of size exactly k, as increasing tuples (brute force)."""
    return [S for S in combinations(range(G.n), k) if is_dominating_set(G, S)]


def count_solutions(G, k):
    """M = number of lists accepted by the verifier = number of dominating sets of size k."""
    return len(dominating_sets_of_size(G, k))


def minimum_dominating_set(G):
    """A minimum dominating set found by brute force (increasing size)."""
    for k in range(1, G.n + 1):
        sets = dominating_sets_of_size(G, k)
        if sets:
            return sets[0]
    return tuple()


def domination_number(G):
    return len(minimum_dominating_set(G))


def decode_bitstring(bitstring, k, L):
    """Decode a Qiskit measurement string into the list [number(A_1), ..., number(A_k)].

    Qiskit prints the most significant classical bit on the left, so the
    string is reversed first. Classical bit i holds qubit i of the inputs.
    """
    bits = [int(c) for c in reversed(bitstring.replace(" ", ""))]
    return [sum(bits[i * L + t] << t for t in range(L)) for i in range(k)]
