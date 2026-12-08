from itertools import product

import numpy as np
import pytest

from mqd.ambiguity import HomologyPosterior, affine_ambiguity, bit_labels, incidence
from mqd.codes import Graph, planar_code, toric_code
from mqd.commitment import (ExchangeGuard, compatible_supports, guard_witness, logical_counterfactual,
                            toric_witness)
from mqd.correlated import Generator, ParityNoise
from mqd.decoders import MatchingDecoder


def brute_force(graph, noise):
    all_gen = noise.generators
    states = np.array(list(product((False,True),repeat=len(all_gen))))
    physical = np.zeros((len(states),len(graph.edges)),bool)
    probability = np.ones(len(states))
    for j,generator in enumerate(all_gen):
        physical[:,list(generator.edges)] ^= states[:,j:j+1]
        probability *= np.where(states[:,j],generator.probability,1-generator.probability)
    return physical,probability


@pytest.mark.parametrize("kind",["independent","correlated"])
def test_joint_oracle_matches_independent_enumeration_for_full_and_local_bits(kind):
    graph = toric_code(3).x
    if kind == "independent":
        noise = ParityNoise(np.full(len(graph.edges),.071),())
    else:
        probabilities = np.zeros(len(graph.edges))
        probabilities[[0,1,2,15]] = [.06,.15,.08,.04]
        noise = ParityNoise(probabilities,(Generator((0,1),.25),Generator((0,1),.055), Generator((2,15),.09)))
    faults,weights = brute_force(graph,noise)
    measured = graph.syndrome(faults)
    logical = bit_labels(graph.observable_parities(faults))
    for mask in (tuple(range(graph.nodes)),(0,1,8),()):
        model = HomologyPosterior.build(graph,noise,mask)
        target = np.zeros_like(model.joint)
        np.add.at(target,(bit_labels(measured[:,list(mask)]),logical),weights)
        np.testing.assert_allclose(model.joint,target,atol=3e-14)
        assert model.joint.sum() == pytest.approx(1)
        assert model.distribution(measured[:2,list(mask)]).sum(axis=1) == pytest.approx([1.,1.])


def test_local_commitment_risk_averages_counterfactuals_over_hidden_syndromes():
    graph = toric_code(3).x
    p = np.zeros(len(graph.edges))
    p[[0,1,2,4,6,9]] = .08
    model = ParityNoise(p,(Generator((0,1),.11),))
    full = HomologyPosterior.build(graph,model)
    faults,weights = brute_force(graph,model)
    measured = graph.syndrome(faults)
    states = np.array(list(product((False,True),repeat=graph.nodes)))
    states = states[states.sum(axis=1)%2==0]
    solver = MatchingDecoder(graph,np.full(len(graph.edges),.055))
    fallback = np.full(1<<graph.nodes,-1)
    fallback[bit_labels(states)] = bit_labels(graph.observable_parities(solver.decode(states).corrections))
    action = np.arange(len(graph.edges))==0
    syndrome = graph.syndrome(action)
    condition = np.arange(graph.nodes) < 2
    use = (measured[:,condition]==syndrome[condition]).all(axis=1)
    truth = graph.observable_parities(faults[use])
    direct = graph.observable_parities(solver.decode(measured[use]).corrections)
    forced = graph.observable_parities(solver.decode(measured[use]^syndrome).corrections^action)
    labels = logical_counterfactual(truth,direct,forced)
    exact = full.commitment_risk(graph,fallback,action,condition,syndrome)
    assert exact.harmful == pytest.approx(np.average(labels==1,weights=weights[use]))
    assert exact.beneficial == pytest.approx(np.average(labels==2,weights=weights[use]))
    assert exact.commit_failure-exact.defer_failure == pytest.approx(exact.excess)


def test_affine_signature_dimension_changes_under_erasure_support_and_union():
    code = planar_code(3)
    rows = incidence(code.x)
    assert affine_ambiguity(rows[:,[0]],code.x.observables[:,[0]]).signature_dimension == 0
    assert affine_ambiguity(rows[:,:3],code.x.observables[:,:3]).signature_dimension == 1
    assert compatible_supports(code.x,[{0},{1}])
    assert not compatible_supports(code.x,[{0},{1,2}])


@pytest.mark.parametrize("radius",[0,1,2,3])
def test_frozen_wrong_edge_forces_winding_at_saturated_radius(radius):
    summary = toric_witness(2*radius+3,radius)
    for i,case in enumerate(summary["cases"]):
        assert case["observed"] == [0]
        assert case["best_uses_mark"] is (i==0)
        assert case["correct_cost"] == radius+1
        assert case["opposite_cost"] == radius+2
        assert case["forced_logicals"] == [1,0]


def test_weighted_exchange_guard_preserves_global_minimum_cost():
    graph = Graph(6,np.array([[0,1],[0,2],[1,2],[2,3],[3,4],[3,5],[4,5]]),np.zeros((1,7),bool))
    cost = np.array([1,2,2,2,2,2,2],dtype=float)
    guard = ExchangeGuard.build(graph,cost,1)
    probability = 1/(1+np.exp(cost))
    matcher = MatchingDecoder(graph,probability)
    source = np.array([[True,True,False,False,True,True],
                       [False,False,True,False,True,False]])
    accepted = guard.accepts(source,np.zeros(len(source),dtype=int))
    np.testing.assert_array_equal(accepted,[True,False])
    chain = np.arange(len(graph.edges)) == 0
    direct = matcher.decode(source[:1]).corrections[0]
    residual = matcher.decode(source[:1]^graph.syndrome(chain)).corrections[0] ^ chain
    assert residual@cost == pytest.approx(direct@cost)


@pytest.mark.parametrize("distance",[3,5,7,9,11])
def test_empty_guard_threshold_and_matching_counterexample(distance):
    witness = guard_witness(distance)
    assert witness["visible_defects"] == [0,1]
    assert witness["direct_cost"] == distance-1
    assert witness["forced_cost"] == distance
    assert witness["winding"] == [1,0]
    graph = toric_code(distance).x
    costs = np.ones(len(graph.edges))
    lower = ExchangeGuard.build(graph,costs,distance//2-1)
    upper = ExchangeGuard.build(graph,costs,distance//2)
    assert lower.margins[0] < 0 < upper.margins[0]
    assert upper.neighborhood[0].sum() == (distance*distance+2*distance-1)//2
