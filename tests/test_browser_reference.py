import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

from mqd.codes import planar_code, toric_code
from mqd.decoders import DiffusionRule, LocalToricDecoder, MatchingDecoder
from mqd.dynamics import GrayScott
from mqd.excitation import Excitation
from mqd.recovery import FieldToricDecoder, trace_local
from mqd.wave import TaggedDecoder

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(shutil.which("node") is None, reason="Node is needed for cross-language validation")
def test_browser_and_python_agree_on_local_chains_and_matching_weight():
    rng = np.random.default_rng(759)
    examples = []
    expected = []
    opts = {"steps": 4, "cycles": 3, "diffusion": .8, "retention": .85, "feed": .035, "kill": .060}
    for code in (toric_code(5), toric_code(6), planar_code(5)):
        graph = code.x
        faults = rng.random((20,len(graph.edges))) < .06
        samples = graph.syndrome(faults)
        methods = {"mwpm":MatchingDecoder(graph, np.full(len(graph.edges),.06))}
        if code.toric_edge_orders is not None:
            order = code.toric_edge_orders[0]
            methods["diffusion"] = LocalToricDecoder(code.distance,order,DiffusionRule())
            methods["gray"] = FieldToricDecoder(code.distance,order,GrayScott(steps=4),DiffusionRule())
        for syndrome in samples[samples.sum(axis=1)<=16]:
            for name, decoder in methods.items():
                examples.append({"geometry":code.geometry,"distance":code.distance,
                                 "source":syndrome.astype(int).tolist(),"opts":{"method":name,**opts}})
                field = None if name=="mwpm" else next(
                    frame.field for frame in trace_local(decoder, syndrome) if frame.field is not None
                )
                expected.append((graph, syndrome, name, decoder.decode(syndrome[None,:]).corrections[0], field))
    result = subprocess.run(["node","web/validate.mjs"], cwd=ROOT, input=json.dumps(examples),
                            text=True,capture_output=True,check=True)
    actual = json.loads(result.stdout)
    assert len(actual)==len(expected)
    for entry,(graph,syndrome,method,reference,reference_field) in zip(actual,expected,strict=True):
        chain = np.array(entry["correction"], dtype=bool)
        if method == "mwpm":
            assert chain.sum() == reference.sum()
            np.testing.assert_array_equal(graph.syndrome(chain),syndrome)
        else:
            np.testing.assert_array_equal(chain,reference)
            np.testing.assert_allclose(entry["firstCycleField"],reference_field,atol=1e-11,rtol=1e-11)


@pytest.mark.skipif(shutil.which("node") is None, reason="Node is needed for cross-language validation")
def test_tagged_browser_matches_certificates_and_excitable_gates():
    options = {"waveRadius":2,"waveSteps":12,"waveSource":.8,"waveMargin":.004}
    examples,expected=[],[]
    rng=np.random.default_rng(44137)
    for d in (5,9):
        graph=toric_code(d).x
        errors=rng.random((52,len(graph.edges)))<.075
        errors[0]=False
        errors[0,[1,3]]=True
        sources=graph.syndrome(errors)
        local=TaggedDecoder(graph,margin=.004)
        for method,model in (("tagged",None),("tagged-linear",Excitation("linear")),
                             ("tagged-nonlinear",Excitation("nonlinear"))):
            fields=model.potential(sources,d) if model else None
            corrections=local.decode(sources,fields).corrections
            for i,source in enumerate(sources):
                examples.append({"geometry":"toric","distance":d,"source":source.astype(int).tolist(),
                                 "opts":{"method":method,**options}})
                expected.append((corrections[i],fields[i] if fields is not None else None))
    result=subprocess.run(["node","web/validate.mjs"],cwd=ROOT,input=json.dumps(examples),text=True,
                          capture_output=True,check=True)
    for browser,(chain,field) in zip(json.loads(result.stdout),expected,strict=True):
        np.testing.assert_array_equal(browser["correction"],chain)
        if field is not None:
            np.testing.assert_allclose(browser["firstCycleField"],field,rtol=1e-11,atol=1e-11)
