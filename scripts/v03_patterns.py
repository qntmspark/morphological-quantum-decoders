"""Structured periodic failure family beyond distance five."""

import argparse
import csv
from pathlib import Path

import numpy as np

from mqd.codes import toric_code
from mqd.decoders import DiffusionRule,LocalToricDecoder,MatchingDecoder,ResidualMatching
from mqd.wave import TaggedDecoder


def evaluate():
    for d in (5,7,9,13,17,25):
        code=toric_code(d)
        graph=code.x
        order=code.toric_edge_orders[0]
        support=np.arange(1,d-1,2)
        faults=np.zeros((2,code.qubits),dtype=bool)
        faults[0,support]=True
        faults[1,d*d+support*d]=True
        syndrome=graph.syndrome(faults)
        mwpm=MatchingDecoder(graph,np.full(code.qubits,.04))
        original=LocalToricDecoder(d,order)
        diffusive=LocalToricDecoder(d,order,DiffusionRule())
        protected=TaggedDecoder(graph)
        for key,decoder in (("mwpm",mwpm),("adjacent_hybrid",ResidualMatching(graph,original,mwpm)),
                            ("diffusion_hybrid",ResidualMatching(graph,diffusive,mwpm)),
                            ("certified_hybrid",ResidualMatching(graph,protected,mwpm))):
            result=decoder.decode(syndrome)
            residual=faults^result.corrections
            assert not graph.syndrome(residual).any()
            for ax in (0,1):
                yield {"distance":d,"weight":len(support),"axis":("horizontal","vertical")[ax],
                       "decoder":key,"recovery_weight":int(result.corrections[ax].sum()),
                       "residual_weight":int(residual[ax].sum()),
                       "logical_failure":int(graph.observable_parities(residual[ax]).any())}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    data=list(evaluate())
    with args.output.open("x",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


if __name__=="__main__":
    main()
