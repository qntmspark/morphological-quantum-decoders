"""Regression tests for strict outgoing-cost certificates and relative boundaries."""

import math

import numpy as np
import pytest

from mqd.codes import Graph, toric_code
from mqd.locality import CompletionMetric
from mqd.observation import minimum_outgoing_mask, optimize_observations, toric_masks


@pytest.mark.parametrize(("d", "budget", "size"), [(3, 0, 2), (3, 2, 5), (3, 3, 7),
                                                    (13, 6, 25), (15, 7, 32), (33, 32, 545),
                                                    (33, 33, 577)])
def test_balanced_mask_matches_geometry_and_optimizer(d, budget, size):
    masks = toric_masks(d, budget)
    assert len(masks["optimized"]) == size
    graph = toric_code(d).x
    metric = CompletionMetric.build(graph, np.ones(len(graph.edges)))
    candidate = optimize_observations(metric, 0, budget)
    assert len(candidate.observed) == size
    occupied = np.isin(np.arange(d*d), (0, 1))
    observed = np.isin(np.arange(d*d), masks["optimized"])
    assert metric.certifies(0, observed, occupied, budget)


def test_exceptional_shared_minimum_keeps_the_common_destination():
    result = minimum_outgoing_mask(np.array([[1., 1.], [2., 2.], [5., 5.]]), 2)
    assert result.observed == ()
    assert result.shared_destination == 0


def test_relative_masks_treat_reusable_boundary_and_measured_sites_differently():
    costs = np.array([[1, 4], [4, 1], [4, 4]])
    forced = minimum_outgoing_mask(costs, 3, (2, 2))
    assert forced.observed == (0, 1)
    assert minimum_outgoing_mask(costs, 4, (2, 2)) is None
    assert minimum_outgoing_mask(costs, 1, (math.inf, math.inf)).observed == ()


def test_weighted_wrapper_rejects_nonshortest_candidate():
    graph = Graph(3, np.array([[0, 1], [0, 2], [2, 1]]), np.zeros((0, 3), dtype=bool))
    metric = CompletionMetric.build(graph, np.array([5, 2, 2]))
    with pytest.raises(ValueError, match="shortest path"):
        optimize_observations(metric, 0, 4)
