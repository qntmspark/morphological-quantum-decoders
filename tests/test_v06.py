import numpy as np
import pytest

from mqd.codes import Graph, planar_code, toric_code
from mqd.decoders import MatchingDecoder
from mqd.locality import CompletionMetric, GuardedPairs, worst_fault_order


@pytest.mark.parametrize("d,r,cap,order",[(5,0,1,2),(7,0,2,3),(9,0,1,4),(9,0,2,3),
                                          (13,1,2,6),(15,1,4,6),(7,1,None,4),(7,1,0,4)])
def test_capped_order_exact_formula(d,r,cap,order):
    assert worst_fault_order(d,r,cap) == order


def test_hybrid_schedules_use_disjoint_pairs_and_recheck_the_guard():
    d = 7
    code = toric_code(d)
    graph = code.x
    fault = np.isin(np.arange(code.qubits),[d-1,1,3])[None,:]
    observation = graph.syndrome(fault)
    matcher = MatchingDecoder(graph,np.full(code.qubits,.06))
    guard = GuardedPairs.build(graph,0)
    single = guard.predecode(observation,"single")
    np.testing.assert_array_equal(np.flatnonzero(single),[0])
    simultaneous = guard.predecode(observation,"simultaneous",2)
    sequential = guard.predecode(observation,"sequential",2)
    np.testing.assert_array_equal(simultaneous,sequential)
    np.testing.assert_array_equal(np.flatnonzero(sequential),[0,2])
    after = observation^graph.syndrome(sequential)
    correction = matcher.decode(after).corrections^sequential
    assert not graph.syndrome(fault^correction).any()
    assert graph.observable_parities(fault^correction).tolist() == [[True,False]]
    protected = GuardedPairs.build(graph,1).predecode(observation,"sequential")
    assert not protected.any()


def test_asymmetric_fractional_observations_suffice_at_even_integer_budget():
    graph = toric_code(13).x
    metric = CompletionMetric.build(graph,np.ones(len(graph.edges)))
    observed = metric.distance[1] <= 3
    occupied = np.isin(np.arange(graph.nodes),[0,1])
    symmetric = np.minimum(metric.distance[0],metric.distance[1]) <= 3
    assert observed.sum()==25 and symmetric.sum()==32
    assert metric.split_lower_bound(0,observed,occupied) >= 7
    assert metric.certifies(0,observed,occupied,6)
    assert not metric.certifies(0,occupied,occupied,6)
    with pytest.raises(ValueError):
        metric.certifies(0,np.zeros_like(occupied),occupied,6)


def test_weighted_relative_bounds_include_reusable_unmeasured_endpoints():
    graph = Graph(4,np.array([[0,1],[0,2],[1,3],[0,-1],[1,-1]]),np.zeros((1,5),bool))
    costs = np.array([1.,4.,5.,.4,.6])
    metric = CompletionMetric.build(graph,costs)
    seen,occupancy = np.ones(4,bool),np.array([True,True,False,False])
    assert metric.split_lower_bound(0,seen,occupancy) == pytest.approx(1)
    assert not metric.certifies(0,seen,occupancy,1)
    costs[-2:] = [1,2]
    metric = CompletionMetric.build(graph,costs)
    assert metric.split_lower_bound(0,seen,occupancy) == pytest.approx(3)
    assert metric.certifies(0,seen,occupancy,1)
    won = MatchingDecoder(graph,1/(1+np.exp(costs))).decode(occupancy[None,:]).corrections[0]
    assert won.sum()==1 and won[0]
    planar = planar_code(5).x
    relative = CompletionMetric.build(planar,np.ones(len(planar.edges)))
    assert np.isfinite(relative.boundary_distance).all()
