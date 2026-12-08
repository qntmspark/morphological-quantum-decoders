from collections import deque

import numpy as np
import pytest

from mqd.codes import planar_code, spacetime_graph, toric_code
from mqd.decoders import DiffusionRule, LocalToricDecoder, MatchingDecoder, ResidualMatching


@pytest.mark.parametrize("build", [toric_code, planar_code])
def test_matching_against_exhaustive_syndrome_space_oracle(build):
    graph = build(3).x
    bits = np.arange(graph.nodes)
    generators = graph.syndrome(np.eye(len(graph.edges), dtype=bool)) @ (1 << bits)
    distance = {0: 0}
    queue = deque([0])
    while queue:
        current = queue.popleft()
        for edge in generators:
            target = current ^ int(edge)
            if target not in distance:
                distance[target] = distance[current] + 1
                queue.append(target)
    syndromes = np.array(list(distance))[:, None] & (1 << bits) != 0
    correction = MatchingDecoder(graph, np.full(len(graph.edges), 0.08)).decode(syndromes).corrections
    np.testing.assert_array_equal(graph.syndrome(correction), syndromes)
    np.testing.assert_array_equal(correction.sum(axis=1), list(distance.values()))


def test_weighted_matching_uses_temporal_edge_for_measurement_pair():
    physical = toric_code(3).x
    graph = spacetime_graph(physical, 2)
    data_edges = 2 * len(physical.edges)
    fault = np.zeros((1, len(graph.edges)), dtype=bool)
    fault[0, data_edges] = True
    rates = np.full(len(graph.edges), 0.005)
    rates[data_edges:] = 0.02
    decoder = MatchingDecoder(graph, rates)
    np.testing.assert_array_equal(decoder.decode(graph.syndrome(fault)).corrections, fault)


@pytest.mark.parametrize("d", [5, 6])
@pytest.mark.parametrize("sector", [0, 1])
def test_local_adjacent_clears_single_fault_and_diffusion_clears_separated_pair(d, sector):
    code = toric_code(d)
    order = code.toric_edge_orders[sector]
    graph = (code.x, code.z)[sector]
    ca = LocalToricDecoder(d, order)
    np.testing.assert_array_equal(
        ca.decode(graph.syndrome(np.eye(code.qubits, dtype=bool))).corrections,
        np.eye(code.qubits, dtype=bool),
    )
    error = np.zeros((1, code.qubits), dtype=bool)
    error[0, order[:2]] = True
    syndrome = graph.syndrome(error)
    assert not ca.decode(syndrome).corrections.any()
    local = LocalToricDecoder(d, order, DiffusionRule(cycles=1))
    correction = local.decode(syndrome).corrections
    np.testing.assert_array_equal(correction, error)


def test_hybrid_composes_with_residual_syndrome_and_disabled_diffusion_reduces_to_ca():
    code = toric_code(7)
    graph = code.x
    order = code.toric_edge_orders[0]
    faults = np.random.default_rng(31).random((100, code.qubits)) < 0.08
    syndrome = graph.syndrome(faults)
    adjacent = LocalToricDecoder(7, order)
    direct = adjacent.decode(syndrome).corrections
    ablated = LocalToricDecoder(7, order, DiffusionRule(diffusion=0))
    np.testing.assert_array_equal(ablated.decode(syndrome).corrections, direct)
    matching = MatchingDecoder(graph, np.full(code.qubits, 0.08))
    for local in (adjacent, LocalToricDecoder(7, order, DiffusionRule())):
        hybrid = ResidualMatching(graph, local, matching).decode(syndrome)
        expected_fallback = (syndrome ^ graph.syndrome(local.decode(syndrome).corrections)).any(axis=1)
        np.testing.assert_array_equal(hybrid.fallback, expected_fallback)
        np.testing.assert_array_equal(graph.syndrome(hybrid.corrections), syndrome)
