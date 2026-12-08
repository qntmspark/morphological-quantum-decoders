import numpy as np
import pytest

from mqd.detectors import DetectorWavePredecoder


def test_graphlike_wave_keeps_detector_and_observable_parity():
    stim = pytest.importorskip("stim")
    pymatching = pytest.importorskip("pymatching")
    circuit=stim.Circuit.generated(
        "surface_code:rotated_memory_z",distance=5,rounds=5,
        after_clifford_depolarization=.004,before_measure_flip_probability=.004,
    )
    dem=circuit.detector_error_model(decompose_errors=True)
    base=pymatching.Matching.from_detector_error_model(dem)
    wave=DetectorWavePredecoder(base,dem.num_detectors,dem.num_observables)
    syndrome,_=circuit.compile_detector_sampler(seed=264).sample(384,separate_observables=True)
    recovered=wave.decode(syndrome)
    wave.verify(syndrome,recovered)
    assert recovered.partial.any() and recovered.remaining.any()
    assert np.count_nonzero(recovered.remaining) < np.count_nonzero(syndrome)
    assert not recovered.partial[:,(wave.graph.edges < 0).any(axis=1)].any()
    guard=DetectorWavePredecoder(base,dem.num_detectors,dem.num_observables,boundary_guard=1)
    expanded=guard.decode(syndrome)
    guard.verify(syndrome,expanded)
    assert not np.any(expanded.partial & ~recovered.partial)
