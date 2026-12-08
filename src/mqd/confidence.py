"""Exact local risk and matched syndrome-conditioned confidence features."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit

from .codes import Bits, Graph
from .correlated import ParityNoise


def projected_generators(graph: Graph, model: ParityNoise, edge: int):
    """Return the measured patch and projected detector/query parity signatures."""
    u, v = graph.edges[edge]
    if u < 0 or v < 0:
        raise ValueError("patch calibration currently requires two measured endpoints")
    sites = np.unique(graph.edges[np.isin(graph.edges, [u, v]).any(axis=1)])
    sites = sites[sites >= 0]
    if len(sites) > 12:
        raise ValueError("patch table is capped at 12 detector bits")
    query_bit = 1 << len(sites)
    position = {int(node): 1 << i for i, node in enumerate(sites)}
    incidence = np.array([position.get(int(a), 0) ^ position.get(int(b), 0) for a, b in graph.edges])
    incidence[edge] ^= query_bit
    mechanisms = []
    for generator in model.generators:
        signature = int(np.bitwise_xor.reduce(incidence[list(generator.edges)]))
        if signature:
            mechanisms.append((signature, generator.probability))
    return sites, mechanisms


@dataclass(frozen=True)
class PatchPosterior:
    """Posterior of one error bit given selected syndrome bits only."""

    sites: np.ndarray
    probability: np.ndarray

    @classmethod
    def build(cls, graph: Graph, model: ParityNoise, edge: int) -> "PatchPosterior":
        sites, mechanisms = projected_generators(graph, model, edge)
        output = 1 << len(sites)
        states = np.arange(2*output)
        mass = np.zeros(2*output)
        mass[0] = 1
        for signature, p in mechanisms:
            mass = (1-p)*mass + p*mass[states ^ signature]
        joint = mass[output:]
        total = mass[:output] + joint
        probabilities = np.divide(joint, total, out=np.full(output, np.nan), where=total > 0)
        return cls(sites, probabilities)

    def infer(self, observations: Bits) -> np.ndarray:
        encoded = observations[:, self.sites] @ (1 << np.arange(len(self.sites)))
        return self.probability[encoded]


def patch_belief_propagation(graph: Graph, model: ParityNoise, edge: int, observations: Bits,
                             *, steps: int = 12) -> np.ndarray:
    """Bounded sum-product on the exact comparator's projected XOR factor graph."""
    if steps < 1:
        raise ValueError("need at least one message-passing step")
    sites, mechanisms = projected_generators(graph, model, edge)
    signatures = np.array([signature for signature, _ in mechanisms], dtype=int)
    p = np.array([probability for _, probability in mechanisms])
    prior = -logit(np.clip(p, 1e-12, 1-1e-12))
    bits = 1 << np.arange(len(sites))
    detectors, variables = np.nonzero((bits[:, None] & signatures[None, :]) != 0)
    outgoing = [np.flatnonzero(detectors == k) for k in range(len(sites))]
    incoming = [np.flatnonzero(variables == j) for j in range(len(signatures))]
    parity = 1 - 2*observations[:, sites].astype(np.int8)
    message = np.broadcast_to(prior[variables], (len(observations), len(variables))).copy()
    response = np.zeros_like(message)
    belief = np.broadcast_to(prior, (len(observations), len(prior))).copy()
    for _ in range(steps):
        magnetization = np.tanh(message/2)
        for k, indices in enumerate(outgoing):
            for j in indices:
                others = indices[indices != j]
                product = parity[:, k] * np.prod(magnetization[:, others], axis=1)
                response[:, j] = 2*np.arctanh(np.clip(product, -1+1e-12, 1-1e-12))
        for j, indices in enumerate(incoming):
            belief[:, j] = prior[j] + response[:, indices].sum(axis=1)
        message = .5*message + .5*(belief[:, variables] - response)
    queried = (signatures & (1 << len(sites))) != 0
    return (1 - np.prod(np.tanh(belief[:, queried]/2), axis=1))/2


def isolated_edge_candidates(graph: Graph, sources: Bits) -> tuple[np.ndarray, np.ndarray]:
    """Candidate pairs whose measured vertices each have active degree one."""
    u, v = graph.edges.T
    if (graph.edges < 0).any():
        raise ValueError("this candidate selector uses a closed graph")
    active = sources[:, u] & sources[:, v]
    degree = np.zeros(sources.shape, dtype=np.uint16)
    np.add.at(degree, (..., u), active)
    np.add.at(degree, (..., v), active)
    return np.nonzero(active & (degree[:, u] == 1) & (degree[:, v] == 1))


def patches(d: int, sources: Bits, rows: np.ndarray, edges: np.ndarray) -> Bits:
    """Directed seven-by-seven patch. The center and its east neighbor are the tags."""
    y, x = np.meshgrid(np.arange(-3, 4), np.arange(-3, 4), indexing="ij")
    vertex = edges % (d*d)
    start_y, start_x = np.divmod(vertex, d)
    vertical = (edges >= d*d)[:, None, None]
    ys = (start_y[:, None, None] + np.where(vertical, x, y)) % d
    xs = (start_x[:, None, None] + np.where(vertical, y, x)) % d
    return sources[rows[:, None, None], ys*d + xs]


def geometric_features(sample: Bits, orientation: np.ndarray, marginal: np.ndarray) -> np.ndarray:
    y, x = np.meshgrid(np.arange(-3, 4), np.arange(-3, 4), indexing="ij")
    distance = np.abs(y) + np.minimum(np.abs(x), np.abs(x-1))
    return np.column_stack([
        orientation, marginal, sample.sum(axis=(1,2)),
        *[sample[:,distance == r].sum(axis=1) for r in (2,3,4)],
        sample[:, :3].sum(axis=(1,2)) - sample[:, 4:].sum(axis=(1,2)),
        sample[:, :, :3].sum(axis=(1,2)) - sample[:, :, 5:].sum(axis=(1,2)),
    ])


def _laplacian(a: np.ndarray) -> np.ndarray:
    padded = np.pad(a, ((0,0),(0,0),(1,1),(1,1)))
    return padded[...,1:-1,:-2] + padded[...,1:-1,2:] + padded[...,:-2,1:-1] + padded[...,2:,1:-1] - 4*a


def pathway_fields(
    sample: Bits, *, nonlinear: bool, steps: int = 12, dt: float = .20, initial: np.ndarray | None = None,
) -> np.ndarray:
    """Two source-specific activators and one exterior-syndrome inhibitor."""
    if type(steps) is not int or not 1 <= steps <= 64 or not 0 < dt <= .25:
        raise ValueError("integration outside supported settings")
    source = np.zeros((len(sample), 3, 7, 7))
    source[:, 0, 3, 3] = .72
    source[:, 1, 3, 4] = .72
    source[:, 2] = .48 * sample
    source[:, 2, 3, 3:5] = 0
    state = np.zeros_like(source) if initial is None else np.array(initial,dtype=float,copy=True)
    if state.shape != source.shape or not np.all((state>=0)&(state<=1)):
        raise ValueError("initial concentrations must match the source batch in [0,1]")
    diffusion = np.array([.28,.28,.42])[None,:,None,None]
    for _ in range(steps):
        a,b,h = state.transpose(1,0,2,3)
        reaction = np.zeros_like(state)
        if nonlinear:
            # Source-specific fronts reinforce activation above a local threshold.
            # Each competing front and the exterior field inhibit the other front.
            reaction[:, 0] = 2.4*a*(1-a)*(a-.28) - 1.70*a*b - 1.4*a*h
            reaction[:, 1] = 2.4*b*(1-b)*(b-.28) - 1.70*b*a - 1.4*b*h
            reaction[:, 2] = .7*h*(1-h)*(h-.28)
        state = np.clip(state + dt*(source + diffusion*_laplacian(state) - .55*state + reaction), 0, 1)
    return state


def field_features(sample: Bits, *, nonlinear: bool, steps: int = 12, dt: float = .20) -> np.ndarray:
    groups = []
    for start in range(0,len(sample),256):
        state = pathway_fields(sample[start:start+256],nonlinear=nonlinear,steps=steps,dt=dt)
        a,b,h = state.transpose(1,0,2,3)
        overlap = a*b
        # Both treatments use these same statistics and have the same state size.
        variation = np.mean(np.abs(np.diff(overlap,axis=-1)),axis=(1,2))
        groups.append(np.column_stack([
            overlap[:,3,3:5].sum(axis=1), overlap.sum(axis=(1,2)),
            h[:,3,3:5].sum(axis=1), h.sum(axis=(1,2)), variation,
            a[:,3,4] - b[:,3,3],
        ]))
    return np.concatenate(groups,axis=0) if groups else np.empty((0,6))


@dataclass(frozen=True)
class BinaryScore:
    center: np.ndarray
    scale: np.ndarray
    weights: np.ndarray

    @classmethod
    def train(cls, values: np.ndarray, labels: Bits) -> "BinaryScore":
        if len(values)<10 or not len(np.unique(labels))==2 or not np.isfinite(values).all():
            raise ValueError("fitting requires finite inputs and both labels")
        center,scale = values.mean(axis=0),values.std(axis=0)
        scale = np.where(scale > 1e-9, scale, 1)
        design = np.column_stack([np.ones(len(values)), (values-center)/scale])
        penalty = np.full(design.shape[1], .008)
        penalty[0] = 0.
        def objective(weights):
            z = design @ weights
            value = np.mean(np.logaddexp(0,z)-labels*z) + .5*np.dot(penalty,weights**2)
            derivative = design.T @ (expit(z)-labels) / len(values) + penalty*weights
            return value,derivative
        answer = minimize(objective,np.zeros(design.shape[1]),jac=True,method="L-BFGS-B")
        if not answer.success:
            raise RuntimeError(answer.message)
        return cls(center,scale,answer.x)

    def predict(self, values: np.ndarray) -> np.ndarray:
        return expit(self.weights[0] + ((values-self.center)/self.scale) @ self.weights[1:])


def calibration_feature(p: np.ndarray) -> np.ndarray:
    return logit(np.clip(p,1e-6,1-1e-6))[:,None]


def commit_edges(graph: Graph, row: np.ndarray, edge: np.ndarray, keep: Bits, shots: int) -> Bits:
    result = np.zeros((shots,len(graph.edges)),dtype=bool)
    result[row[keep],edge[keep]] = True
    return result
