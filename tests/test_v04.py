from itertools import product

import numpy as np
import pytest

from mqd.bounded import BoundedTaggedDecoder, probe_component
from mqd.circuit_stream import CircuitRolling
from mqd.codes import Graph, toric_code
from mqd.confidence import PatchPosterior, isolated_edge_candidates, patch_belief_propagation, pathway_fields
from mqd.correlated import Generator, GeneratorMatching, ParityNoise, controlled_strings, hotspot_marginals, sticky_readout
from mqd.envelope import relative_support_certificate
from mqd.streaming import RollingDecoder
from mqd.wave import TaggedDecoder


def test_relative_certificate_matches_exhaustive_chain_classes():
    graph = Graph(3, np.array([[-1, 0], [0, 1], [1, 2], [2, -1], [1, 2], [0, 0], [-1, -1]]),
                  np.array([[False, False, True, False, False, False, True]]))
    masks = np.array(list(product((False, True), repeat=len(graph.edges))))
    syndromes = graph.syndrome(masks)
    outcomes = graph.observable_parities(masks)[:, 0]
    for active in masks:
        classes = {}
        supported = ~(masks & ~active).any(axis=1)
        for site, outcome in zip(syndromes[supported], outcomes[supported], strict=True):
            classes.setdefault(tuple(site), set()).add(outcome)
        assert relative_support_certificate(graph, set(np.flatnonzero(active))) == all(
            len(logicals) == 1 for logicals in classes.values()
        )


def test_patch_beliefs_agree_with_exact_inference_on_a_tree():
    graph = Graph(2, np.array([[0, 1], [0, -1]]), np.zeros((1, 2), dtype=bool))
    noise = ParityNoise(np.array([.08, .19]), ())
    observations = np.array(list(product((False, True), repeat=2)))
    exact = PatchPosterior.build(graph, noise, 0).infer(observations)
    estimate = patch_belief_propagation(graph, noise, 0, observations)
    np.testing.assert_allclose(estimate, exact, atol=1e-9)


def test_exact_patch_marginalizes_generator_endpoints_outside_observed_patch():
    graph = toric_code(5).x
    model = ParityNoise(np.zeros(len(graph.edges)),(
        Generator((0,),.08),Generator((1,2),.17),Generator((0,1),.10),
        Generator((4,),.07),Generator((46,),.15),
    ))
    posterior = PatchPosterior.build(graph,model,0)
    totals = {}
    for mask in product((False,True),repeat=len(model.shared)):
        physical = np.zeros(len(graph.edges),dtype=bool)
        probability = 1.
        for chosen,mechanism in zip(mask,model.shared,strict=True):
            probability *= mechanism.probability if chosen else 1-mechanism.probability
            if chosen:
                physical[list(mechanism.edges)] ^= True
        syndrome = graph.syndrome(physical)
        key = tuple(syndrome)
        totals.setdefault(key,[0.,0.])
        totals[key][0] += probability
        totals[key][1] += probability*physical[0]
    grouped = {}
    values = posterior.infer(np.array(list(totals)))
    for (key,(mass,query)),p in zip(totals.items(),values,strict=True):
        local = tuple(np.array(key)[posterior.sites])
        entry = grouped.setdefault(local,[0.,0.,p])
        entry[0] += mass
        entry[1] += query
    for total,numerator,p in grouped.values():
        assert numerator/total == pytest.approx(p)


def test_controlled_strings_match_marginal_and_project_each_fault_into_matching():
    code=toric_code(9)
    target=hotspot_marginals(9,.045,5)
    model=controlled_strings(code,target,length=3)
    np.testing.assert_allclose(model.exact_marginals(),target,atol=2e-16)
    graph=code.x
    prediction=GeneratorMatching(graph,model)
    pure=np.zeros((len(model.shared),code.qubits),dtype=bool)
    for i,event in enumerate(model.shared):
        pure[i,list(event.edges)]=True
    np.testing.assert_array_equal(prediction.predict(graph.syndrome(pure)),graph.observable_parities(pure))


def test_readout_persistence_and_fixed_marginal():
    read=sticky_readout(np.random.default_rng(52),10000,12,2,.09,.67)
    assert read.mean() == pytest.approx(.09,abs=.003)
    assert np.corrcoef(read[1:].ravel(),read[:-1].ravel())[0,1] == pytest.approx(.67,abs=.02)


def test_component_cap_has_bounded_work_and_preserves_reference_edges():
    path={i:tuple(j for j in (i-1,i+1) if 0<=j<5000) for i in range(5000)}
    record=probe_component(path,0,4)
    assert record.oversized and len(record.sites)==5 and record.expanded<=4
    code=toric_code(7)
    batch=code.x.syndrome(np.random.default_rng(8).random((256,code.qubits)) < .1)
    bounded=BoundedTaggedDecoder(code.x).decode(batch).corrections
    original=TaggedDecoder(code.x).decode(batch).corrections
    np.testing.assert_array_equal(bounded,original)


@pytest.mark.parametrize("lag",[1,2,4])
def test_stream_preserves_prefix_and_closes_known_faults(lag):
    code=toric_code(5)
    physical=np.zeros((7,2,code.qubits),dtype=bool)
    physical[2,:,3]=True
    measured=np.logical_xor.accumulate(code.x.syndrome(physical),axis=0)
    measured[3,1,4]^=True
    terminal=code.x.syndrome(np.logical_xor.reduce(physical,axis=0)) ^ measured[-1]
    events=measured ^ np.concatenate((np.zeros_like(measured[:1]),measured[:-1]),axis=0)
    left=RollingDecoder(code.x,.02,.01,2,lag=lag)
    right=RollingDecoder(code.x,.02,.01,2,lag=lag)
    for row in events[:5]:
        a,b=left.observe(row),right.observe(row.copy())
        if a:
            assert a.arrival - a.time == lag and b.arrival - b.time == lag
            np.testing.assert_array_equal(a.spatial,b.spatial)
            np.testing.assert_array_equal(a.forward,b.forward)
    for row in events[5:]:
        left.observe(row)
    for row in ~events[5:]:
        right.observe(row)
    assert left.max_rows == lag+1
    prediction=left.finalize(terminal)
    np.testing.assert_array_equal(prediction,code.x.observable_parities(np.logical_xor.reduce(physical,axis=0)))
    with pytest.raises(ValueError):
        left.observe(events[0])


def test_pathway_comparison_uses_distinct_competition_and_finite_fields():
    patch=np.zeros((1,7,7),dtype=bool)
    patch[:,3,3:5]=True
    patch[:,5,4]=True
    linear=pathway_fields(patch,nonlinear=False)
    nonlinear=pathway_fields(patch,nonlinear=True)
    assert linear.shape == nonlinear.shape == (1,3,7,7)
    assert 0 <= nonlinear.min() <= nonlinear.max() <= 1
    no_exterior=patch.copy()
    no_exterior[:,5,4]=False
    unopposed=pathway_fields(no_exterior,nonlinear=True)
    np.testing.assert_array_equal(linear[:,:2],pathway_fields(no_exterior,nonlinear=False)[:,:2])
    assert np.sum(nonlinear[0,:2,3,3:5]) < np.sum(unopposed[0,:2,3,3:5])
    graph=toric_code(5).x
    case=np.zeros((1,graph.nodes),dtype=bool)
    case[0,[1,2,3,4]]=1
    assert list(isolated_edge_candidates(graph,case)[0]) == []


def test_stim_stream_observes_only_scheduled_prefix_and_needs_no_extra_readout():
    stim=pytest.importorskip("stim")
    pymatching=pytest.importorskip("pymatching")
    circuit=stim.Circuit.generated("surface_code:rotated_memory_z",distance=3,rounds=6,
                                   before_measure_flip_probability=.005,after_clifford_depolarization=.005)
    dem=circuit.detector_error_model(decompose_errors=True)
    graph=pymatching.Matching.from_detector_error_model(dem)
    times=np.array([c[-1] for _,c in sorted(dem.get_detector_coordinates().items())])
    source,_=circuit.compile_detector_sampler(seed=741).sample(16,separate_observables=True)
    a,b=[CircuitRolling(graph,times,16,lag=2) for _ in range(2)]
    for observed in a.groups[:4]:
        first=a.observe(source[:,observed])
        second=b.observe(source[:,observed].copy())
        if first is not None:
            np.testing.assert_array_equal(first,second)
    with pytest.raises(ValueError):
        b.finalize()
    for observed in a.groups[4:]:
        a.observe(source[:,observed])
    outcome=a.finalize()
    assert outcome.shape==(16,1) and a.max_rows==3
