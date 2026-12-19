"""Graph class used throughout the project (Section 1.1 of the assignment).

Vertices are numbered 0, ..., n-1. The graph is undirected and has no
self-loops. ``adj_list[v]`` is the list of neighbours of vertex ``v``.
"""


class Graph:
    """Undirected simple graph stored as an adjacency list."""

    def __init__(self, n=0):
        self.n = 0
        self.adj_list = []
        self.set_number_vertices(n)

    # ------------------------------------------------------------------
    # Methods required by the assignment
    # ------------------------------------------------------------------
    def set_number_vertices(self, n):
        """Set the number of vertices to ``n``.

        ``adj_list`` becomes a list of ``n`` empty sub-lists, so any edges
        stored before are removed.
        """
        if n < 0:
            raise ValueError("the number of vertices must be non-negative")
        self.n = n
        self.adj_list = [[] for _ in range(n)]

    def add_edge(self, u, v):
        """Add the undirected edge {u, v}.

        Self-loops are rejected with a ``ValueError``. If the edge is already
        present nothing is added (a duplicated edge would make the adjacency
        circuit apply the same gate twice, and the two copies would cancel).
        """
        if not (0 <= u < self.n and 0 <= v < self.n):
            raise ValueError(f"edge ({u}, {v}) has an endpoint outside 0..{self.n - 1}")
        if u == v:
            raise ValueError(f"self-loop ({u}, {v}) rejected: graphs have no self-loops")
        if v in self.adj_list[u]:
            return
        self.adj_list[u].append(v)
        self.adj_list[v].append(u)

    def print(self):
        """Print the number of vertices, the edges and the adjacency list."""
        print(self.to_string())

    def read_from_file(self, filename):
        """Read a graph from a text file.

        Format: the first line contains n; each further line contains two
        vertex numbers separated by a single whitespace, one edge per line.
        Empty lines are ignored.
        """
        with open(filename, "r", encoding="utf-8") as f:
            lines = [line.strip() for line in f if line.strip()]
        if not lines:
            raise ValueError(f"{filename} is empty")
        self.set_number_vertices(int(lines[0]))
        for line_number, line in enumerate(lines[1:], start=2):
            parts = line.split()
            if len(parts) != 2:
                raise ValueError(f"{filename}, line {line_number}: expected two vertices, got '{line}'")
            self.add_edge(int(parts[0]), int(parts[1]))

    # ------------------------------------------------------------------
    # Convenience methods (not required, used by the rest of the code)
    # ------------------------------------------------------------------
    @classmethod
    def from_file(cls, filename):
        g = cls()
        g.read_from_file(filename)
        return g

    @classmethod
    def from_edges(cls, n, edges):
        g = cls(n)
        for u, v in edges:
            g.add_edge(u, v)
        return g

    def write_to_file(self, filename):
        with open(filename, "w", encoding="utf-8") as f:
            f.write(f"{self.n}\n")
            for u, v in self.edges():
                f.write(f"{u} {v}\n")

    def edges(self):
        """Return the edges as a sorted list of pairs (u, v) with u < v."""
        return sorted((u, v) for u in range(self.n) for v in self.adj_list[u] if u < v)

    def closed_neighbourhood(self, v):
        """Return N[v] = {v} together with the neighbours of v."""
        return {v, *self.adj_list[v]}

    def to_string(self):
        lines = [f"Graph with n = {self.n} vertices and {len(self.edges())} edges"]
        lines.append("Edges: " + (", ".join(f"{{{u},{v}}}" for u, v in self.edges()) or "none"))
        for v in range(self.n):
            lines.append(f"  {v}: {sorted(self.adj_list[v])}")
        return "\n".join(lines)

    def __repr__(self):
        return f"Graph(n={self.n}, edges={self.edges()})"
