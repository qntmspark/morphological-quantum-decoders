"""Apply the frozen feature models to the explicit four-defect guard witness."""

import argparse
from pathlib import Path
import tomllib

import numpy as np

from mqd.codes import toric_code
from mqd.commitment import guard_witness, logical_counterfactual
from mqd.correlated import GeneratorMatching
from v04_confidence import table
from v05_risk import fit_scores, inputs, model_for, probabilities, sample, selected_at


def run(cfg):
    methods = ("geometry","linear","nonlinear")
    train = [sample(cell,cfg,cfg["training_seed"],cfg["training_per_cell"],methods) for cell in cfg["cells"]]
    cal = [sample(cell,cfg,cfg["calibration_seed"],cfg["calibration_per_cell"],methods) for cell in cfg["cells"]]
    fit = fit_scores(train,cal)
    d = cfg["distance"]
    code = toric_code(d)
    graph = code.x
    cell = next(x for x in cfg["cells"] if x["name"]=="independent")
    model = model_for(cell,code)
    solver = GeneratorMatching(graph,model)
    witness = guard_witness(d)
    fault = np.stack([np.arange(code.qubits)==0,np.isin(np.arange(code.qubits),witness["fault"])])
    source = graph.syndrome(fault)
    truth = graph.observable_parities(fault)
    direct = solver.predict(source)
    burned = source^source[0]
    committed = solver.predict(burned)^graph.observables.T[0]
    outcomes = logical_counterfactual(truth,direct,committed)
    assert outcomes.tolist() == [0,1]
    features = inputs(code,source,np.array([0,1]),np.zeros(2,dtype=int),model,cell["p"],cfg,methods)
    result = []
    for name in methods:
        np.testing.assert_array_equal(features[name][0],features[name][1])
        p = probabilities(fit,name,features[name])
        np.testing.assert_array_equal(p[0],p[1])
        for cutoff in cfg["score_cutoffs"]:
            selected = selected_at(p,cutoff)
            result.append({"distance":d,"method":name,"cutoff":cutoff,"forecast_harm":p[0,1],
                           "forecast_benefit":p[0,2],"accepted":int(selected.sum()),
                           "harmful":int((selected & (outcomes==1)).sum())})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config",type=Path)
    parser.add_argument("result",type=Path)
    args = parser.parse_args()
    args.result.parent.mkdir(parents=True,exist_ok=True)
    if args.result.exists():
        raise FileExistsError(args.result)
    table(args.result,run(tomllib.loads(args.config.read_text(encoding="utf-8"))))


if __name__ == "__main__":
    main()
