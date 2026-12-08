import numpy as np
import pytest

from mqd.clustering import ClusterGrowth
from mqd.codes import toric_code


def test_cluster_peeling_clears_all_even_distance_three_syndromes():
    code = toric_code(3)
    graph = code.x
    bits = (np.arange(1 << graph.nodes)[:,None] & (1 << np.arange(graph.nodes))) != 0
    bits = bits[bits.sum(axis=1)%2 == 0]
    correction = ClusterGrowth(graph).decode(bits).corrections
    np.testing.assert_array_equal(graph.syndrome(correction),bits)


@pytest.mark.parametrize("d",[3,4,5])
def test_cluster_growth_matches_each_single_edge(d):
    code = toric_code(d)
    fault = np.eye(code.qubits,dtype=bool)
    syndrome = code.x.syndrome(fault)
    np.testing.assert_array_equal(ClusterGrowth(code.x).decode(syndrome).corrections,fault)
