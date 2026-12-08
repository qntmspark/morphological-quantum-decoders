"""Seed, initialization and resolution sensitivity of syndrome-conditioned paths."""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np

from mqd.codes import toric_code
from mqd.confidence import isolated_edge_candidates,patches,pathway_fields
from mqd.correlated import controlled_strings


def entropy(image):
    values=image-image.mean(axis=(1,2),keepdims=True)
    power=np.abs(np.fft.fft2(values))**2
    total=power.sum(axis=(1,2),keepdims=True)
    weights=np.divide(power,total,out=np.zeros_like(power),where=total>0)
    return -np.sum(weights*np.log(np.maximum(weights,1e-300)),axis=(1,2))/np.log(48)


def diagnostics(data,start,end,pulse_radius):
    a,b,h=end.transpose(1,0,2,3)
    overlap=a*b
    activation=a>=.075
    before=start[:,0]>=.075
    radius=np.max(np.where(activation,pulse_radius,0),axis=(1,2))
    earlier=np.max(np.where(before,pulse_radius,0),axis=(1,2))
    persistence=(activation&before).sum(axis=(1,2))/np.maximum(1,(activation|before).sum(axis=(1,2)))
    return (float(np.mean(entropy(overlap))),float(np.mean((radius-earlier)/1.2)),float(persistence.mean()),
            float(((a>.075)&(b>.075)).sum(axis=(1,2)).mean()),float(h.sum(axis=(1,2)).mean()),
            int(np.sum(data.sum(axis=(1,2))>=5)))


def run():
    d=9
    code=toric_code(d)
    y,x=np.meshgrid(np.arange(-3,4),np.arange(-3,4),indexing="ij")
    pulse_radius=np.sqrt(x*x+y*y)
    for seed,length in product((449101,449117,449131),(1,2,3)):
        random=np.random.default_rng([seed,length])
        source=code.x.syndrome(controlled_strings(code,.055,length=length).sample(random,160))
        row,edge=isolated_edge_candidates(code.x,source)
        patch=patches(d,source,row,edge)
        for name,initial in (("rest",None),("seeded_perturbation",random.uniform(0,.02,(len(row),3,7,7)))):
            for dt in (.20,.10):
                for mode in ("linear","nonlinear"):
                    common={"nonlinear":mode=="nonlinear","dt":dt,"initial":initial}
                    a=pathway_fields(patch,steps=round(1.2/dt),**common)
                    b=pathway_fields(patch,steps=round(2.4/dt),**common)
                    energy,velocity,persistence,collision,inhibition,dense=diagnostics(patch,a,b,pulse_radius)
                    yield {"seed":seed,"string_length":length,"initial":name,"dt":dt,"mode":mode,
                           "candidates":len(row),"patches_with_at_least_five_defects":dense,"overlap_entropy":energy,
                           "threshold_front_velocity":velocity,"temporal_jaccard":persistence,
                           "mean_collision_sites":collision,"mean_inhibition":inhibition}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    rows=list(run())
    args.destination.parent.mkdir(parents=True,exist_ok=True)
    with args.destination.open("x",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
