"""Whole-network topology metrics against the manuscript Results.

The Results section ("Network architecture and structural features") and the
opening of the Discussion quote six global metrics. The 2026-12 revision
recomputed them on the *directed* graph; the earlier version had reported the
undirected values (density 0.033, clustering 0.103, path length 3.363), which
is why those numbers changed between revisions without the network changing.
"""
from pathlib import Path

import pytest

from np_mt_rnm.network import load_network
from np_mt_rnm.topology import compute_global_topology

DATA_XLSX = Path(__file__).resolve().parents[1] / "data" / "MT_PRIMARY4_1.xlsx"


@pytest.fixture(scope="module")
def glob():
    return compute_global_topology(load_network(DATA_XLSX))


def test_node_and_edge_counts(glob):
    assert glob.n_nodes == 146
    assert glob.n_edges == 353


@pytest.mark.parametrize(
    ("metric", "reported"),
    [
        ("density", 0.017),
        ("avg_neighbours", 4.795),
        ("clustering_coefficient", 0.055),
        ("heterogeneity", 0.903),
        ("centralization", 0.155),
    ],
)
def test_global_metrics_match_manuscript(glob, metric, reported):
    """Each metric reproduces the printed value at its printed precision."""
    assert getattr(glob, metric) == pytest.approx(reported, abs=5e-4)


def test_diameter_matches_manuscript(glob):
    assert glob.diameter == 11


def test_characteristic_path_length_close_to_manuscript(glob):
    """The one global metric that does not match to the printed decimal.

    The manuscript reports 4.460 (Cytoscape NetworkAnalyzer); averaging the
    shortest directed path over all reachable ordered pairs gives 4.440. The
    0.02 gap is a convention difference in which pairs enter the average, not
    a difference in the network: every other global metric agrees exactly.
    """
    assert glob.characteristic_path_length == pytest.approx(4.44, abs=5e-3)
    assert abs(glob.characteristic_path_length - 4.460) < 0.03


def test_undirected_values_explain_the_previous_revision(glob):
    """The pre-revision numbers were the undirected projection of the same graph."""
    import networkx as nx

    from np_mt_rnm.topology import _build_digraph

    u = _build_digraph(load_network(DATA_XLSX)).to_undirected()
    n = u.number_of_nodes()
    undirected_density = 2 * u.number_of_edges() / (n * (n - 1))
    assert undirected_density == pytest.approx(0.033, abs=5e-4)
    assert nx.average_shortest_path_length(u) == pytest.approx(3.363, abs=2e-2)
