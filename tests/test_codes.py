import numpy as np
import pytest

from mqd.codes import planar_code, spacetime_graph, toric_code
from mqd.noise import PauliNoise


def rank_gf2(matrix):
    matrix = matrix.copy()
    rank = 0
    for col in range(matrix.shape[1]):
        candidates = np.flatnonzero(matrix[rank:, col])
        if not len(candidates):
            continue
        row = rank + candidates[0]
        matrix[[rank, row]] = matrix[[row, rank]]
        others = matrix[:, col].copy()
        others[rank] = False
        matrix[others] ^= matrix[rank]
        rank += 1
    return rank


@pytest.mark.parametrize("build,k", [(toric_code, 2), (planar_code, 1)])
@pytest.mark.parametrize("d", [3, 4, 5])
def test_css_checks_and_logicals_commute_as_required(build, k, d):
    code = build(d)
    identity = np.eye(code.qubits, dtype=bool)
    hx, hz = code.x.syndrome(identity).T, code.z.syndrome(identity).T
    lx, lz = code.x.observables, code.z.observables
    assert not ((hx.astype(int) @ hz.T) % 2).any()
    assert not ((lx.astype(int) @ hz.T) % 2).any()
    assert not ((lz.astype(int) @ hx.T) % 2).any()
    assert rank_gf2((lx.astype(int) @ lz.T) % 2 != 0) == k
    assert code.qubits - rank_gf2(hx) - rank_gf2(hz) == k


@pytest.mark.parametrize("build", [toric_code, planar_code])
def test_weight_d_logical_chain_and_contractible_square(build):
    d = 5
    code = build(d)
    row = np.zeros(code.qubits, dtype=bool)
    row[:d] = True
    assert not code.x.syndrome(row).any()
    assert np.count_nonzero(code.x.observable_parities(row)) == 1
    square = np.zeros_like(row)
    if code.geometry == "toric":
        square[[0, d, d*d, d*d + 1]] = True
    else:
        square[[1, d+1, d*d, d*d+1]] = True
    assert not code.x.syndrome(square).any()
    assert not code.x.observable_parities(square).any()


@pytest.mark.parametrize("build", [toric_code, planar_code])
def test_spacetime_graph_matches_explicit_readout_differencing(build):
    graph = build(3).x
    rng = np.random.default_rng(2)
    rounds, shots = 4, 80
    data = rng.random((shots, rounds, len(graph.edges))) < 0.17
    faults = rng.random((shots, rounds, graph.nodes)) < 0.1
    history = np.logical_xor.accumulate(graph.syndrome(data), axis=1)
    readouts = np.concatenate((np.zeros_like(history[:, :1]), history ^ faults, history[:, -1:]), axis=1)
    explicit = readouts[:, 1:] ^ readouts[:, :-1]
    lifted = spacetime_graph(graph, rounds)
    chains = np.concatenate((data.reshape(shots, -1), faults.reshape(shots, -1)), axis=1)
    np.testing.assert_array_equal(explicit.reshape(shots, -1), lifted.syndrome(chains))
    np.testing.assert_array_equal(
        graph.observable_parities(np.logical_xor.reduce(data, axis=1)),
        lifted.observable_parities(chains),
    )


@pytest.mark.parametrize("pauli,expected", [((1, 0, 0), (True, False)), ((0, 1, 0), (True, True)),
                                            ((0, 0, 1), (False, True))])
def test_pauli_components_share_the_physical_draw(pauli, expected):
    x, z = PauliNoise(pauli).sample(np.random.default_rng(2), 1, (100,))
    assert (x == expected[0]).all()
    assert (z == expected[1]).all()
