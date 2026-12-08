from itertools import combinations

import numpy as np
import pytest

from mqd.codes import planar_code, toric_code
from mqd.excitation import Excitation, ExcitableTaggedDecoder
from mqd.fast_wave import FastToricTagged
from mqd.wave import TaggedDecoder, TaggedWave, trivial_cycle_support


@pytest.mark.parametrize("weight", [0, 1, 2])
@pytest.mark.parametrize("sector", ["x", "z"])
def test_exhaustive_distance_five_through_two_faults(weight, sector):
    code = toric_code(5)
    graph = getattr(code, sector)
    patterns = np.array(list(combinations(range(code.qubits), weight)))
    faults = np.zeros((len(patterns), code.qubits), dtype=bool)
    if weight:
        faults[np.arange(len(faults))[:, None], patterns] = True
    syndromes = graph.syndrome(faults)
    correction = TaggedDecoder(graph).decode(syndromes).corrections
    np.testing.assert_array_equal(FastToricTagged(code,sector).decode(syndromes).corrections,correction)
    residual = faults ^ correction
    assert not graph.syndrome(residual).any()
    assert not graph.observable_parities(residual).any()


def test_witness_selects_both_original_pairs_without_an_ordered_annihilation():
    graph = toric_code(5).x
    syndrome = np.zeros((1,graph.nodes),dtype=bool)
    syndrome[0,[1,2,3,4]]=True
    result = TaggedDecoder(graph).decode(syndrome).corrections
    np.testing.assert_array_equal(np.flatnonzero(result[0]),[1,3])
    np.testing.assert_array_equal(graph.syndrome(result),syndrome)


def test_arrivals_retain_competing_predecessors_and_cache_semantics():
    graph = toric_code(5).x
    cached=TaggedWave(graph)
    direct=TaggedWave(graph,cache=False)
    from_zero=cached.propagate(0)
    assert from_zero==direct.propagate(0)
    assert from_zero[6].origin==0
    assert from_zero[6].tick==2
    assert len(cached.paths(from_zero,6))==2
    assert 12 not in from_zero


def test_support_certificate_distinguishes_winding_from_seam_crossing():
    graph = toric_code(5).x
    assert trivial_cycle_support(graph,{4})
    assert trivial_cycle_support(graph,{0,5,25,26})
    assert not trivial_cycle_support(graph,{0,1,2,3,4})
    planar=planar_code(5).x
    assert not trivial_cycle_support(planar,{0})


def test_certificate_has_limits_under_alternative_hidden_errors():
    # The same two endpoints also bound a four-edge complement on the torus.
    graph=toric_code(5).x
    faults=np.zeros((2,len(graph.edges)),dtype=bool)
    faults[0,0]=True
    faults[1,1:5]=True
    syndromes=graph.syndrome(faults)
    correction=TaggedDecoder(graph).decode(syndromes).corrections
    np.testing.assert_array_equal(syndromes[0],syndromes[1])
    np.testing.assert_array_equal(correction[0],correction[1])
    assert not graph.syndrome(faults^correction).any()
    assert graph.observable_parities(faults^correction).any(axis=1).tolist()==[False,True]


def test_excitation_is_syndrome_conditioned_and_treatments_share_rest_state():
    graph=toric_code(7).x
    syndrome=np.zeros((2,graph.nodes),dtype=bool)
    syndrome[1,[10,17]]=True
    linear=Excitation("linear").potential(syndrome,7)
    model=Excitation("nonlinear")
    other=model.potential(syndrome,7)
    assert not linear[0].any() and not other[0].any()
    assert np.max(np.abs(linear[1]-other[1]))>0.01
    tested=ExcitableTaggedDecoder(TaggedDecoder(graph),7,model)
    correction=tested.decode(syndrome).corrections
    np.testing.assert_array_equal(graph.syndrome(correction),syndrome)


@pytest.mark.parametrize("sector",["x","z"])
def test_vectorized_toric_path_matches_decisions_on_random_dense_and_sparse_rows(sector):
    rng=np.random.default_rng(253)
    for d in (5,6,9):
        code=toric_code(d)
        graph=getattr(code,sector)
        faults=rng.random((100,code.qubits)) < np.linspace(0,.21,100)[:,None]
        source=graph.syndrome(faults)
        np.testing.assert_array_equal(
            FastToricTagged(code,sector).decode(source).corrections,TaggedDecoder(graph).decode(source).corrections,
        )
