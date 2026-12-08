import numpy as np
import pytest

from mqd.codes import toric_code
from mqd.decoders import DiffusionRule, LocalToricDecoder, MatchingDecoder
from mqd.dynamics import ExcitableWave, GrayScott, ScreenedDiffusion, laplacian
from mqd.online import SyndromeMemory
from mqd.recovery import FieldToricDecoder, SoftFieldMatching, trace_local


@pytest.mark.parametrize("model", [ScreenedDiffusion(), GrayScott(), ExcitableWave()])
def test_periodic_signal_respects_its_stencil_light_cone(model):
    d = 25
    source = np.zeros((d, d))
    source[0, 0] = 1
    a = model.potential(source)
    shifted = model.potential(np.roll(source, (3, 4), (-2, -1)))
    np.testing.assert_allclose(shifted, np.roll(a, (3, 4), (-2, -1)), atol=1e-13)
    distances = np.minimum(np.arange(d), d - np.arange(d))
    assert not a[distances[:, None] + distances > model.steps].any()
    assert np.isfinite(a).all() and (a >= 0).all()


def test_linear_screening_conservation_with_no_decay_and_axis_control():
    src = np.zeros((27, 27))
    src[10, 10] = 1
    rule = ScreenedDiffusion(steps=8, horizontal=.35, vertical=.05, decay=0)
    field = rule.potential(src)
    assert field.sum() == pytest.approx(8)
    assert field[10, 11] > field[11, 10]
    with pytest.raises(ValueError):
        ScreenedDiffusion(horizontal=.5, vertical=.5)


def test_periodic_laplacian_spatial_convergence():
    errors = []
    for n in (20, 40, 80):
        x = np.arange(n) * (2*np.pi/n)
        wave = np.tile(np.sin(x), (n, 1))
        errors.append(np.max(np.abs(laplacian(wave) / (2*np.pi/n)**2 + wave)))
    assert errors[0]/errors[1] > 3.9 and errors[1]/errors[2] > 3.9


def test_gray_scott_first_order_time_convergence():
    def integrate(dt):
        rng = np.random.default_rng(907)
        u = rng.uniform(.58, .64, (9,9))
        v = rng.uniform(.18, .26, (9,9))
        rule = GrayScott(dt=dt)
        for _ in range(round(2/dt)):
            u, v = rule.step(u, v)
        return v
    fine = integrate(.00390625)
    coarse_error = np.linalg.norm(integrate(.5)-fine)
    medium_error = np.linalg.norm(integrate(.25)-fine)
    assert coarse_error / medium_error > 1.8
    with pytest.raises(ValueError):
        GrayScott(du=.5)


@pytest.mark.parametrize("model", [GrayScott(steps=4), ExcitableWave(steps=4)])
def test_recovery_trace_is_parity_consistent(model):
    code = toric_code(5)
    error = np.zeros((1,code.qubits),dtype=bool)
    error[0,[1,3]] = True
    syndrome = code.x.syndrome(error)[0]
    decoder = FieldToricDecoder(5, code.toric_edge_orders[0], model, DiffusionRule())
    frames = trace_local(decoder,syndrome)
    for frame in frames:
        np.testing.assert_array_equal(frame.syndrome, syndrome ^ code.x.syndrome(frame.correction))
    np.testing.assert_array_equal(frames[-1].correction, decoder.decode(syndrome[None,:]).corrections[0])


def test_soft_matching_preserves_parity_and_reference_ablation():
    code = toric_code(5)
    graph = code.x
    faults = np.random.default_rng(174).random((40, code.qubits)) < .07
    source = graph.syndrome(faults)
    matching = MatchingDecoder(graph,np.full(code.qubits,.07))
    ablated = SoftFieldMatching(graph,5,.07,GrayScott(),0)
    weighted = SoftFieldMatching(graph,5,.07,GrayScott(),.35)
    np.testing.assert_array_equal(ablated.decode(source).corrections, matching.decode(source).corrections)
    np.testing.assert_array_equal(graph.syndrome(weighted.decode(source).corrections),source)


def test_online_memory_only_uses_revealed_prefix():
    code = toric_code(5)
    graph = code.x
    local = LocalToricDecoder(5, code.toric_edge_orders[0])
    upstream = np.random.default_rng(321)
    observations = upstream.random((4,1,graph.nodes)) < .07
    altered = observations.copy()
    altered[3] ^= True
    first = SyndromeMemory(graph,local,1,.65)
    second = SyndromeMemory(graph,local,1,.65)
    a = [first.advance(row) for row in observations]
    b = [second.advance(row) for row in altered]
    np.testing.assert_array_equal(a[:3],b[:3])
