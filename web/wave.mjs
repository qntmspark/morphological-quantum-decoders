/** Browser reference for the finite-radius wave and certificate. */

function integerOrder(a,b) {
  for (let i=0;i<Math.min(a.length,b.length);i++)
    if (a[i]!==b[i]) return a[i]-b[i];
  return a.length-b.length;
}

function frontsFrom(graph,source,radius) {
  const visited=new Map([[source,{origin:source,tick:0,predecessors:[]}]]), queue=[source];
  for (let q=0;q<queue.length;q++) {
    const node=queue[q],tick=visited.get(node).tick+1;
    if (tick>radius) continue;
    for (const [next,edge] of graph.neighbors[node]) {
      if (next<0) continue;
      if (!visited.has(next)) {
        visited.set(next,{origin:source,tick,predecessors:[]});
        queue.push(next);
      }
      const arrival=visited.get(next);
      if (arrival.tick===tick) arrival.predecessors.push([node,edge]);
    }
  }
  return visited;
}

function paths(front,target) {
  const arrival=front.get(target);
  return arrival.tick===0 ? [[]] :
    arrival.predecessors.flatMap(([parent,edge])=>paths(front,parent).map(path=>[...path,edge]));
}

function trivial(graph,alternatives) {
  const adjacency=new Map();
  const edges=new Set(alternatives.flat());
  function add(u,v,label) {
    if (!adjacency.has(u)) adjacency.set(u,[]);
    adjacency.get(u).push([v,label]);
  }
  for (const e of edges) {
    const [u,v]=graph.edges[e],label=graph.cuts[e];
    if (u<0 || v<0) return false;
    add(u,v,label);add(v,u,label);
  }
  const gauge=new Map();
  for (const root of adjacency.keys()) {
    if (gauge.has(root)) continue;
    gauge.set(root,0);
    const queue=[root];
    for (let q=0;q<queue.length;q++) {
      const u=queue[q];
      for (const [v,label] of adjacency.get(u)) {
        const bit=gauge.get(u)^label;
        if (gauge.has(v)) {
          if (gauge.get(v)!==bit) return false;
        } else {gauge.set(v,bit);queue.push(v);}
      }
    }
  }
  return true;
}

function pairings(group,adjacent,fronts) {
  if (group.length===0) return [[]];
  const [u,...others]=group;
  return others.filter(v=>adjacent.get(u).includes(v)).flatMap(v=>
    paths(fronts.get(u),v).flatMap(path=>pairings(others.filter(w=>w!==v),adjacent,fronts)
      .map(rest=>[...path,...rest])));
}

function choose(graph,sources,chains,field,margin,certificate) {
  const held = new Map(chains.map(chain=>{
    const sorted=chain.toSorted((a,b)=>a-b);
    return [sorted.join(","),sorted];
  }));
  const alternatives=[...held.values()].sort(integerOrder);
  const fail=reason=>({sources,alternatives,selected:[],reason,margin:null});
  if (!alternatives.length) return fail("no perfect pairing");
  if (certificate && !trivial(graph,alternatives)) return fail("nontrivial cycle in route union");
  let selected=alternatives[0],gap=null;
  if (field && alternatives.length>1) {
    const measure=path=>path.reduce((sum,edge)=>{
      const [u,v]=graph.edges[edge], a=field[u], b=field[v];
      return sum+(a+b)/2-Math.abs(a-b);
    },0);
    const scored=alternatives.map(path=>[measure(path),path]).sort((a,b)=>
      (b[0]-a[0])||integerOrder(a[1],b[1]));
    gap=scored[0][0]-scored[1][0];
    if (gap<margin) return {...fail("low field margin"),margin:gap};
    selected=scored[0][1];
  }
  return {sources,alternatives,selected,reason:"accepted",margin:gap};
}

export function excitation(syndrome,d,opts,nonlinear,emit=()=>{}) {
  let a=syndrome.map(()=>0),b=a.slice();
  const rest=-1.199408035244783;
  for (let step=0;step<opts.waveSteps;step++) {
    const nextA=[],nextB=[];
    for (let i=0;i<a.length;i++) {
      const x=i%d,y=Math.floor(i/d),u=a[i],v=b[i];
      const lap=a[y*d+(x+1)%d]+a[y*d+(x+d-1)%d]+a[((y+1)%d)*d+x]
        +a[((y+d-1)%d)*d+x]-4*u;
      const cubic=nonlinear ? rest*u*u+u*u*u/3 : 0;
      nextA.push(u+0.18*(0.20*lap+(1-rest*rest)*u-cubic-v+opts.waveSource*syndrome[i]));
      nextB.push(v+0.18*0.08*(u-0.8*v));
    }
    a=nextA;b=nextB;
    if ((step+1)%3===0 || step===opts.waveSteps-1) emit(a.map(u=>u/(1+Math.abs(u))));
  }
  return a.map(u=>u/(1+Math.abs(u)));
}

export function tagged(graph,syndrome,opts,{waveFrame=()=>{},fieldFrame=()=>{}}={}) {
  const defects=syndrome.flatMap((bit,i)=>bit?[i]:[]);
  const radius=opts.waveRadius??2, buffer=opts.waveBuffer??0, margin=opts.waveMargin??0.004;
  const method=opts.method, mode=method.includes("nonlinear") ? "nonlinear" :
    method.includes("linear") ? "linear" : null;
  const fronts=new Map(defects.map(u=>[u,frontsFrom(graph,u,radius)]));
  if (defects.length) {
    for (let t=0;t<=radius;t++) {
      const tags=Array.from({length:graph.n},()=>[]);
      for (const front of fronts.values())
        for (const [site,arrival] of front)
          if (arrival.tick<=t) tags[site].push(arrival);
      waveFrame(t,tags);
    }
  }
  const field=mode ? excitation(syndrome,graph.d,opts,mode==="nonlinear",fieldFrame) : null;
  const adjacent=new Map(defects.map(u=>[u,defects.filter(v=>fronts.get(u).get(v)?.tick===1)]));
  const decisions=[], available=new Set(defects);
  const query=(sources,alternatives,certificate=true)=>choose(graph,sources,alternatives,field,margin,certificate);
  if (method.includes("greedy")) {
    const options=[];
    for (const u of defects)
      for (const [v,arrival] of fronts.get(u))
        if (u<v && available.has(v)) options.push([arrival.tick,u,v]);
    options.sort(integerOrder);
    for (const [,u,v] of options) {
      if (available.has(u)&&available.has(v)) {
        const result=query([u,v],paths(fronts.get(u),v),false);
        decisions.push(result);
        if (result.selected.length) {available.delete(u);available.delete(v);}
      }
    }
  } else {
    const visited=new Set(), singleton=[];
    const blocked = sources=>buffer && sources.some(u=>defects.some(v=>
      !sources.includes(v) && fronts.get(u).get(v)?.tick<=buffer));
    const defer=(sources,reason)=>({sources,alternatives:[],selected:[],reason,margin:null});
    for (const root of defects) {
      if (visited.has(root)) continue;
      const group=[root];visited.add(root);
      for (let i=0;i<group.length;i++) {
        for (const v of adjacent.get(group[i])) {
          if (!visited.has(v)) {visited.add(v);group.push(v);}
        }
      }
      group.sort((a,b)=>a-b);
      if (group.length===1) singleton.push(root);
      else if (group.length%2 || group.length>4) decisions.push(defer(group,"component parity or cap"));
      else if (blocked(group)) decisions.push(defer(group,"isolation buffer"));
      else decisions.push(query(group,pairings(group,adjacent,fronts)));
    }
    const nearest=new Map(singleton.map(u=>{
      const hits=defects.filter(v=>fronts.get(u).get(v)?.tick===2);
      return [u,hits.length===1?hits[0]:null];
    }));
    for (const u of singleton) {
      const v=nearest.get(u);
      if (v===null) decisions.push(defer([u],"no unique second-hop partner"));
      else if (v>u && nearest.get(v)===u) {
        const group=[u,v];
        decisions.push(blocked(group)?defer(group,"isolation buffer"):query(group,paths(fronts.get(u),v)));
      } else if (nearest.get(v)!==u) decisions.push(defer([u],"nonreciprocal partner"));
    }
  }
  const correction=graph.edges.map(()=>0);
  for (const entry of decisions)
    for (const edge of entry.selected) correction[edge]^=1;
  return {decisions,correction,field};
}
