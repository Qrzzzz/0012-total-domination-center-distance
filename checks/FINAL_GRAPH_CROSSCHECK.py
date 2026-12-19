"""Independent graph-data and distance-table audit using NetworkX."""

import argparse
import json
from itertools import combinations, product
from math import comb
from pathlib import Path

import networkx as nx


def make_family(t, s, *, leaves=False):
    graph = nx.Graph([("a1", "b1"), ("a2", "b2")])
    block_a = []
    block_b = []
    for i in range(1, t + 1):
        p, x, q, z = (f"{letter}_{i}" for letter in "pxqz")
        graph.add_edges_from(
            [("a1", p), (p, q), (q, "a2"), ("a1", x),
             (x, p), ("a2", z), (z, q)]
        )
        block_a.append((p, x, q, z))
    for j in range(1, s + 1):
        u, v = (f"{letter}_{j}" for letter in "uv")
        graph.add_edges_from([("b1", u), (u, v), (v, "b2")])
        block_b.append((u, v))
    if leaves:
        graph.add_edges_from([("a1", "L_a1"), ("a2", "L_a2")])
    return graph, block_a, block_b


def measurements(graph):
    distance = dict(nx.all_pairs_shortest_path_length(graph))
    eccentricity = nx.eccentricity(graph, sp=distance)
    radius = min(eccentricity.values())
    center = {v for v, e in eccentricity.items() if e == radius}
    pairs = comb(len(center), 2)
    center_sum = sum(distance[u][v] for u, v in combinations(center, 2))
    return radius, center, pairs, center_sum, distance


def counts(pairs, distance):
    items = [distance[u][v] for u, v in pairs]
    return tuple(items.count(d) for d in range(1, 5))


def verify_table():
    graph, a, b = make_family(2, 2)
    _, _, _, _, distance = measurements(graph)
    a_hubs, b_hubs = ("a1", "a2"), ("b1", "b2")
    categories = [
        (combinations(a[0], 2), (3, 2, 1, 0)),
        (product(a[0], a[1]), (0, 8, 6, 2)),
        (combinations(b[0], 2), (1, 0, 0, 0)),
        (product(b[0], b[1]), (0, 2, 2, 0)),
        (product(a[0], b[0]), (0, 0, 4, 4)),
        (product(a_hubs, a[0]), (4, 2, 2, 0)),
        (product(a_hubs, b[0]), (0, 2, 2, 0)),
        (combinations(a_hubs, 2), (0, 0, 1, 0)),
        (product(b_hubs, a[0]), (0, 4, 2, 2)),
        (product(b_hubs, b[0]), (2, 2, 0, 0)),
        ([("b1", "b2"), *product(a_hubs, b_hubs)], (2, 0, 1, 2)),
    ]
    for pairs, expected in categories:
        assert counts(pairs, distance) == expected
    print("All 11 center-distance frequency rows independently checked.")


def verify_families():
    for leaves in (True, False):
        for t, s in [(t, s) for t in range(1, 5) for s in range(1, 5)] + [(4, 7), (40, 70)]:
            graph, _, _ = make_family(t, s, leaves=leaves)
            radius, center, pairs, center_sum, _ = measurements(graph)
            expected_center = set(graph) - ({"b1", "b2", "L_a1", "L_a2"} if leaves else set())
            quadratic = 4 * t * s - s * s - 3 * t * t
            correction = 15 * t + 3 * s if leaves else 17 * t + 9 * s + 2
            assert radius == 4 and center == expected_center
            assert center_sum - 3 * pairs == quadratic - correction
    print("36 family instances checked against center sets and exact excess formulas.")


def verify_serialized_witnesses(directory):
    cases = [
        ("counterexample_f1_n170.json", 21, 40, True, False, (170, 271, 166, 13695, 41087)),
        ("counterexample_f1_22_38_n170.json", 22, 38, True, False, (170, 272, 166, 13695, 41089)),
        ("counterexample_f1_22_38_plus_e_n170.json", 22, 38, True, True, (170, 273, 166, 13695, 41086)),
        ("counterexample_f2_2conn_n268.json", 35, 62, False, False, (268, 433, 268, 35778, 107340)),
    ]
    for filename, t, s, leaves, extra, expected in cases:
        data = json.loads((directory / filename).read_text(encoding="utf-8"))
        graph = nx.Graph()
        graph.add_nodes_from(range(len(data["vertex_labels"])))
        graph.add_edges_from(data["edges"])
        assert not nx.number_of_selfloops(graph)
        assert graph.number_of_edges() == len(data["edges"])
        decoded = nx.from_graph6_bytes(data["graph6"].strip().encode("ascii"))
        edge_set = {frozenset(edge) for edge in graph.edges}
        assert set(decoded) == set(graph)
        assert {frozenset(edge) for edge in decoded.edges} == edge_set

        rebuilt, _, _ = make_family(t, s, leaves=leaves)
        if extra:
            rebuilt.add_edge("u_1", "u_2")
        named = nx.relabel_nodes(graph, dict(enumerate(data["vertex_labels"])))
        assert set(named) == set(rebuilt)
        assert {frozenset(edge) for edge in named.edges} == {
            frozenset(edge) for edge in rebuilt.edges
        }

        radius, center, pairs, center_sum, _ = measurements(graph)
        observed = len(graph), graph.number_of_edges(), len(center), pairs, center_sum
        assert observed == expected and radius == 4
        assert observed == tuple(data[key] for key in ("n", "m", "center_size", "M", "S"))
        assert data["radius"] == radius and data["gamma_t"] == 4
        assert data["S_minus_3M"] == center_sum - 3 * pairs
        assert nx.check_planarity(graph)[0]
        assert nx.is_biconnected(graph) == (not leaves)
        assert (set(center) == set(graph)) == (not leaves)
        for field, value in (
            ("is_planar", True), ("is_2_connected", not leaves),
            ("is_self_centered", not leaves),
        ):
            if field in data:
                assert data[field] == value
        assert all(len(set(graph[u]) & set(graph[v])) <= 1 for u, v in combinations(graph, 2))
        hubs = [data["vertex_labels"].index(name) for name in ("a1", "b1", "a2", "b2")]
        neighborhoods = [set(graph[hub]) for hub in hubs]
        assert set().union(*neighborhoods) == set(graph)
        assert sum(map(len, neighborhoods)) == len(graph)
        print(f"{filename}: (n, m, |C|, M, S)={observed}, excess={center_sum - 3 * pairs}, planar")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("witness_directory", type=Path)
    args = parser.parse_args()
    print(f"NetworkX {nx.__version__}")
    verify_table()
    verify_families()
    verify_serialized_witnesses(args.witness_directory)
