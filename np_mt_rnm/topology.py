"""Topology metrics on the signed regulatory network.

Reproduces paper Figure 3: signed out-degree, betweenness centrality,
harmonic closeness centrality (all computed on the directed graph), and
the global metrics quoted in the Results ("Network architecture and
structural features") and the Discussion.
"""
from __future__ import annotations

from dataclasses import dataclass

import networkx as nx

from np_mt_rnm.network import Network


@dataclass(frozen=True)
class GlobalTopology:
    """Whole-network metrics, as reported in the manuscript Results.

    The manuscript reports the first five on the directed graph and the last
    two on its undirected projection, matching Cytoscape's NetworkAnalyzer,
    which was used for the published values.
    """

    n_nodes: int
    n_edges: int
    density: float
    avg_neighbours: float
    clustering_coefficient: float
    characteristic_path_length: float
    diameter: int
    heterogeneity: float
    centralization: float


@dataclass(frozen=True)
class TopologyMetrics:
    node_names: list[str]
    signed_out_degree: dict[str, int]
    betweenness: dict[str, float]
    harmonic_closeness: dict[str, float]
    out_activating: dict[str, int]
    out_inhibiting: dict[str, int]


def compute_topology(net: Network) -> TopologyMetrics:
    n = len(net.node_names)
    G = nx.DiGraph()
    G.add_nodes_from(net.node_names)
    # Edge i ← j means j regulates i. We add the edge j → i (regulator → target)
    # so out-degree counts outgoing regulatory influence.
    for i in range(n):
        for j in range(n):
            if net.mact[i, j]:
                G.add_edge(net.node_names[j], net.node_names[i], sign=+1)
            if net.minh[i, j]:
                G.add_edge(net.node_names[j], net.node_names[i], sign=-1)

    out_act = {node: 0 for node in G.nodes()}
    out_inh = {node: 0 for node in G.nodes()}
    for src, dst, data in G.edges(data=True):
        if data["sign"] > 0:
            out_act[src] += 1
        else:
            out_inh[src] += 1
    signed_out = {node: out_act[node] + out_inh[node] for node in G.nodes()}

    bet = nx.betweenness_centrality(G, normalized=True)
    # Harmonic closeness (out-closeness on the directed graph): how easily
    # a node reaches all others. Paper Fig 3C ranks broadcasters (ROS, NF-κB)
    # highest, so we compute on G.reverse() which makes harmonic_centrality
    # measure outgoing reach from the source node.
    hclose = nx.harmonic_centrality(G.reverse(copy=False))
    if n > 1:
        hclose = {k: v / (n - 1) for k, v in hclose.items()}

    return TopologyMetrics(
        node_names=list(net.node_names),
        signed_out_degree=signed_out,
        betweenness=bet,
        harmonic_closeness=hclose,
        out_activating=out_act,
        out_inhibiting=out_inh,
    )


def _build_digraph(net: Network) -> nx.DiGraph:
    """Regulator -> target directed graph, as used for every metric here."""
    n = len(net.node_names)
    G = nx.DiGraph()
    G.add_nodes_from(net.node_names)
    for i in range(n):
        for j in range(n):
            if net.mact[i, j] or net.minh[i, j]:
                G.add_edge(net.node_names[j], net.node_names[i])
    return G


def compute_global_topology(net: Network) -> GlobalTopology:
    """Whole-network metrics quoted in the manuscript Results.

    Definitions follow Cytoscape's NetworkAnalyzer, which produced the
    published numbers:

    - ``density``          directed, ``E / (N * (N - 1))``.
    - ``avg_neighbours``   on the undirected projection, so the three
      reciprocal node pairs count once rather than twice.
    - ``clustering_coefficient``, ``characteristic_path_length``,
      ``diameter``   on the directed graph; the path length and diameter
      average over ordered pairs that are actually reachable.
    - ``heterogeneity``    ``sd(k) / mean(k)`` on the undirected projection.
    - ``centralization``   ``(N / (N - 2)) * (k_max / (N - 1) - density)``,
      also undirected.
    """
    G = _build_digraph(net)
    U = G.to_undirected()
    n = G.number_of_nodes()
    n_edges = G.number_of_edges()
    n_undirected = U.number_of_edges()

    total = 0
    pairs = 0
    diameter = 0
    for _, lengths in nx.all_pairs_shortest_path_length(G):
        for length in lengths.values():
            if length:  # skip the source itself
                total += length
                pairs += 1
                diameter = max(diameter, length)

    degrees = [deg for _, deg in U.degree()]
    mean_degree = sum(degrees) / n
    variance = sum((deg - mean_degree) ** 2 for deg in degrees) / n
    density_undirected = 2 * n_undirected / (n * (n - 1))

    return GlobalTopology(
        n_nodes=n,
        n_edges=n_edges,
        density=n_edges / (n * (n - 1)),
        avg_neighbours=2 * n_undirected / n,
        clustering_coefficient=nx.average_clustering(G),
        characteristic_path_length=total / pairs,
        diameter=diameter,
        heterogeneity=variance**0.5 / mean_degree,
        centralization=(n / (n - 2)) * (max(degrees) / (n - 1) - density_undirected),
    )
