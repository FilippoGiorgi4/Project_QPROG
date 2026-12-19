"""Shared paths and instance definitions for the experiment scripts."""

import json
import os
import platform
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
IMPLEMENTATION = os.path.join(ROOT, "Implementation")
DATASETS = os.path.join(ROOT, "Experiments", "datasets")
RESULTS = os.path.join(ROOT, "Experiments", "results")
sys.path.insert(0, IMPLEMENTATION)

from graph import Graph  # noqa: E402


def dataset(name):
    return os.path.join(DATASETS, name + ".txt")


def load(name):
    return Graph.from_file(dataset(name))


def results_dir(*parts):
    path = os.path.join(RESULTS, *parts)
    os.makedirs(path, exist_ok=True)
    return path


def save_json(obj, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)


def environment():
    import numpy
    import qiskit
    import qiskit_aer
    return {"python": platform.python_version(), "qiskit": qiskit.__version__,
            "qiskit_aer": qiskit_aer.__version__, "numpy": numpy.__version__,
            "machine": f"{platform.system()} {platform.machine()}, {os.cpu_count()} CPU cores"}


# Instances of Figure 1 (unique minimum dominating set of size exactly k)
UNIQUE_INSTANCES = [
    ("a", "fig1a_star3", 1),
    ("b", "fig1b_path3_isolated", 2),
    ("c", "fig1c_two_stars_joined", 2),
    ("d", "fig1d_two_stars_isolated", 3),
]

# Instances for the multiple-solutions experiment: (label, dataset, k)
MULTIPLE_INSTANCES = [
    ("P4, k=2", "path4", 2),
    ("C4, k=2", "cycle4", 2),
    ("Star3, k=2", "fig1a_star3", 2),
    ("P4, k=3", "path4", 3),
    ("K4, k=1", "complete4", 1),
    ("Stars+edges, k=2", "two_stars_extra_edges", 2),
    ("Star7, k=2", "star7", 2),
    ("2xK4, k=2", "two_complete4", 2),
    # no solution (k smaller than the domination number)
    ("P4, k=1", "path4", 1),
    ("Fig1c, k=1", "fig1c_two_stars_joined", 1),
    ("Fig1d, k=2", "fig1d_two_stars_isolated", 2),
]
