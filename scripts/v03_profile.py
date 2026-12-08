"""Measure matched CPU paths and profile legacy diffusion on isolated CPU runs."""

import argparse
import cProfile
import csv
from collections import Counter
import json
from pathlib import Path
import platform
import pstats
from time import perf_counter_ns
import tracemalloc

import numpy as np

from mqd.codes import toric_code
from mqd.decoders import DiffusionRule,LocalToricDecoder,MatchingDecoder,ResidualMatching
from mqd.fast_wave import FastToricTagged
from mqd.wave import TaggedDecoder


def measure(d,p):
    code=toric_code(d)
    graph=code.x
    batch=128
    source=graph.syndrome(np.random.default_rng([971471,d,round(p*1000)]).random((2048,code.qubits))<p)
    base=MatchingDecoder(graph,np.full(code.qubits,p))
    old=LocalToricDecoder(d,code.toric_edge_orders[0],DiffusionRule())
    cached,live=TaggedDecoder(graph),TaggedDecoder(graph,cache=False)
    fast=FastToricTagged(code)
    expected=cached.decode(source).corrections
    np.testing.assert_array_equal(expected,live.decode(source).corrections)
    np.testing.assert_array_equal(expected,fast.decode(source).corrections)
    variants={"mwpm":base,"v02_local":old,"v02_hybrid":ResidualMatching(graph,old,base),
              "tagged_cached":ResidualMatching(graph,cached,base),"tagged_live":ResidualMatching(graph,live,base),
              "tagged_vectorized":ResidualMatching(graph,fast,base)}
    elapsed={key:[] for key in variants}
    divider=np.random.default_rng([1454,d])
    for _ in range(5):
        for name in divider.permutation(list(variants)):
            for start in range(0,len(source),batch):
                begin=perf_counter_ns()
                variants[name].decode(source[start:start+batch])
                elapsed[name].append((perf_counter_ns()-begin)/1000)
    profile=cProfile.Profile()
    profile.enable()
    variants["v02_hybrid"].decode(source[:512])
    profile.disable()
    top=sorted(pstats.Stats(profile).stats.items(),key=lambda item:-item[1][3])[:12]
    functions=[
        {"function":key[2],"file":Path(key[0]).name,"line":key[1],"calls":stat[1],
         "self_seconds":stat[2],"cumulative_seconds":stat[3]} for key,stat in top
    ]
    output=[]
    for name,decoder in variants.items():
        tracemalloc.start()
        decoder.decode(source[:batch])
        _,peak=tracemalloc.get_traced_memory()
        tracemalloc.stop()
        values=np.array(elapsed[name])
        output.append({"distance":d,"data_p":p,"decoder":name,"batch_size":batch,
                       "recorded_batches":len(values),"median_us_per_batch":float(np.median(values)),
                       "p95_us_per_batch":float(np.quantile(values,.95)),"max_us_per_batch":float(values.max()),
                       "shots_per_second":float(1e6*batch/values.mean()),"tracked_peak_bytes":peak})
    largest=messages=0
    for bits in source[:batch]:
        _,fronts=cached.decisions(bits)
        traffic=Counter(v for hits in fronts.values() for v in hits)
        messages+=sum(traffic.values())
        largest=max(largest,max(traffic.values(),default=0))
    return output,{"distance":d,"data_p":p,"peak_tags_at_one_site":largest,
                   "state_arrivals_128_shots":messages,
                   "cache_entries":sum(len(v) for v in cached.wave._cached.values()),
                   "v02_cprofile":functions}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    rows,profiles=[],[]
    for d,p in ((9,.04),(13,.005),(13,.04),(13,.07)):
        stats,profile=measure(d,p)
        rows.extend(stats)
        profiles.append(profile)
    with (args.output/"results.csv").open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (args.output/"details.json").write_text(json.dumps({"platform":platform.platform(),"profiles":profiles},
                                                       indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
