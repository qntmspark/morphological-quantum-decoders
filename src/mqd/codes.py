"""Graphlike decoding problems in a common physical-qubit ordering."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

Bits = NDArray[np.bool_]
Ints = NDArray[np.intp]


@dataclass(frozen=True)
class Graph:
    """Each edge flips its measured endpoints and carries a logical mask.

    Endpoint -1 denotes an unmeasured spatial boundary. On non-closed chains,
    observable_parities returns cut parities, which need not be logical classes.
    """

    nodes: int
    edges: Ints
    observables: Bits

    def __post_init__(self) -> None:
        self.edges.setflags(write=False)
        self.observables.setflags(write=False)

    def syndrome(self, chains: Bits) -> Bits:
        result = np.zeros((*chains.shape[:-1], self.nodes), dtype=bool)
        for endpoints in self.edges.T:
            measured = endpoints >= 0
            np.logical_xor.at(result, (..., endpoints[measured]), chains[..., measured])
        return result

    def observable_parities(self, chains: Bits) -> Bits:
        return np.stack(
            [np.logical_xor.reduce(chains[..., cut], axis=-1) for cut in self.observables],
            axis=-1,
        )


@dataclass(frozen=True)
class CSSCode:
    geometry: str
    distance: int
    x: Graph
    z: Graph
    # Canonical grid edge index -> shared physical qubit index, per sector.
    toric_edge_orders: tuple[Ints, Ints] | None = None

    @property
    def qubits(self) -> int:
        return len(self.x.edges)


def _order_graph(edges: Ints, cuts: Bits, order: Ints, nodes: int) -> Graph:
    physical_edges = np.empty_like(edges)
    physical_edges[order] = edges
    physical_cuts = np.empty_like(cuts)
    physical_cuts[:, order] = cuts
    return Graph(nodes, physical_edges, physical_cuts)


def toric_code(d: int) -> CSSCode:
    if d < 3:
        raise ValueError("toric distance must be at least 3")
    grid = np.arange(d * d).reshape(d, d)
    edges = np.column_stack((
        np.tile(grid.ravel(), 2),
        np.concatenate((np.roll(grid, -1, axis=1).ravel(), np.roll(grid, -1, axis=0).ravel())),
    ))
    cuts = np.zeros((2, 2 * d * d), dtype=bool)
    cuts[0, grid[:, -1]] = True
    cuts[1, d * d + grid[-1, :]] = True
    primal = np.arange(2 * d * d)
    # A dual horizontal edge crosses a primal vertical edge, and vice versa.
    dual = np.concatenate((
        d * d + np.roll(grid, -1, axis=1).ravel(),
        np.roll(grid, -1, axis=0).ravel(),
    ))
    primal.setflags(write=False)
    dual.setflags(write=False)
    return CSSCode(
        "toric", d, _order_graph(edges, cuts, primal, grid.size),
        _order_graph(edges, cuts, dual, grid.size), (primal, dual),
    )


def planar_code(d: int) -> CSSCode:
    """Unrotated planar patch with d² + (d-1)² physical qubits."""
    if d < 3:
        raise ValueError("planar distance must be at least 3")
    grid = np.arange(d * (d - 1)).reshape(d, d - 1)
    padded = np.pad(grid, ((0, 0), (1, 1)), constant_values=-1)
    horizontal = np.column_stack((padded[:, :-1].ravel(), padded[:, 1:].ravel()))
    vertical = np.column_stack((grid[:-1].ravel(), grid[1:].ravel()))
    edges = np.concatenate((horizontal, vertical))
    cuts = np.zeros((1, len(edges)), dtype=bool)
    cuts[0, np.arange(0, d * d, d)] = True
    dual = np.concatenate((
        np.arange(d * d).reshape(d, d).T.ravel(),
        d * d + np.arange((d - 1) ** 2).reshape(d - 1, d - 1).T.ravel(),
    ))
    return CSSCode(
        "planar", d, Graph(grid.size, edges, cuts), _order_graph(edges, cuts, dual, grid.size),
    )


def spacetime_graph(graph: Graph, rounds: int) -> Graph:
    """R data/noisy readout rounds followed by a perfect terminal readout.

    Edge order is R spatial layers followed by R temporal layers. There is
    no new data error during the final readout.
    """
    if rounds < 1:
        raise ValueError("rounds must be positive")
    spatial = [
        np.where(graph.edges >= 0, graph.edges + time * graph.nodes, -1)
        for time in range(rounds)
    ]
    before = np.arange(rounds * graph.nodes)
    temporal = np.column_stack((before, before + graph.nodes))
    logical = np.pad(np.tile(graph.observables, (1, rounds)), ((0, 0), (0, len(before))))
    return Graph((rounds + 1) * graph.nodes, np.concatenate((*spatial, temporal)), logical)
