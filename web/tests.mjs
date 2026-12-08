import {deepEqual,equal,notEqual} from "node:assert/strict";
import {test} from "node:test";
import {boundary,decode,lattice,noise,score} from "./engine.mjs";
import {observationCheck} from "./research-v07.mjs";

test("detector conflicts require distinct destinations and respect periodic translation",()=>{
  const complete=observationCheck(5,2,[0,1,2,6,21],4,4,true);
  equal(complete.u,24);
  equal(complete.v,4);
  equal(complete.uncovered,0);
  const missing=observationCheck(5,2,[0,1,6,21],4,4,true);
  equal(missing.conflicts,complete.conflicts);
  equal(missing.uncovered>0,true);
  equal(missing.example.cost,2);
  notEqual(missing.example.a,missing.example.b);
});

const opts={steps:4,cycles:3,diffusion:.8,retention:.85,feed:.035,kill:.06};

test("exact witness closes the syndrome and changes the logical class",()=>{
  const graph=lattice("toric",5);
  const error=graph.edges.map((_,i)=>Number(i===1 || i===3));
  const synd=boundary(graph,error);
  const local=decode(graph,synd,{...opts,method:"diffusion-hybrid"});
  const exact=decode(graph,synd,{...opts,method:"mwpm"});
  deepEqual(boundary(graph,local.correction),synd);
  equal(score(graph,error,local.correction),"Logical failure");
  equal(score(graph,error,exact.correction),"Success");
  notEqual(local.frames.length,exact.frames.length);
});

test("planar boundary edges, exact matching cap, deterministic seed",()=>{
  const graph=lattice("planar",5);
  const error=graph.edges.map((_,i)=>Number(i===0));
  const run=decode(graph,boundary(graph,error),{...opts,method:"mwpm"});
  deepEqual(run.correction,error);
  equal(decode(graph,Array(graph.n).fill(1),{...opts,method:"mwpm"}).status,"Matching budget exceeded");
  deepEqual(noise(graph,.1,42),noise(graph,.1,42));
});

test("tagged witness waits for full component pairing and reports source arrivals",()=>{
  const graph=lattice("toric",5);
  const error=graph.edges.map((_,i)=>Number(i===1 || i===3));
  const syndrome=boundary(graph,error);
  const trial=decode(graph,syndrome,{...opts,method:"tagged"});
  deepEqual(trial.correction,error);
  const tick=trial.frames.find(frame=>frame.wave?.tick===1);
  equal(tick.wave.tags[2].some(arrival=>arrival.origin===1 && arrival.tick===1),true);
  const pairing=trial.frames.at(-1);
  deepEqual(pairing.wave.decisions[0].selected,[1,3]);
});
