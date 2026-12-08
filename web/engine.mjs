import {tagged} from "./wave.mjs";

/** Code-capacity X sector. The browser exact matcher is limited to 16 defects. */
export const MATCH_CAP = 16;

export function lattice(geometry, d) {
  if (!Number.isInteger(d) || d < 3 || d > 25 || !["toric", "planar"].includes(geometry))
    throw new RangeError("Choose a distance from 3 to 25 and a supported geometry.");
  const toric = geometry === "toric";
  const w = toric ? d : d - 1;
  const n = d * w;
  const edges = [], cuts = [], points = [];
  const node = (r, c) => r * w + c;
  for (let r = 0; r < d; r++)
    for (let c = 0; c < w; c++) points.push([c, r]);
  const edge = (u, v, cut) => { edges.push([u, v]); cuts.push(cut); };
  for (let r = 0; r < d; r++) {
    for (let c = 0; c < d; c++) {
      if (toric) edge(node(r, c), node(r, (c + 1) % d), c === d - 1 ? 1 : 0);
      else edge(c === 0 ? -1 : node(r, c - 1), c === d - 1 ? -1 : node(r, c), c === 0 ? 1 : 0);
    }
  }
  for (let r = 0; r < (toric ? d : d - 1); r++)
    for (let c = 0; c < w; c++)
      edge(node(r, c), node((r + 1) % d, c), r === d - 1 ? 2 : 0);
  const neighbors = Array.from({length:n}, () => []);
  edges.forEach(([u, v], i) => {
    if (u >= 0) neighbors[u].push([v, i]);
    if (v >= 0) neighbors[v].push([u, i]);
  });
  return {geometry, d, w, n, points, edges, cuts, neighbors};
}

export function bitIndices(bits) {
  return Array.from(bits, (value, i) => value ? i : -1).filter(i => i >= 0);
}

export function boundary(graph, chain) {
  const syndrome = Array(graph.n).fill(0);
  for (const i of bitIndices(chain))
    for (const endpoint of graph.edges[i])
      if (endpoint >= 0) syndrome[endpoint] ^= 1;
  return syndrome;
}

export function score(graph, error, correction) {
  const residual = error.map((bit, i) => bit ^ correction[i]);
  if (boundary(graph, residual).some(Boolean)) return "Uncleared syndrome";
  const winding = bitIndices(residual).reduce((mask, i) => mask ^ graph.cuts[i], 0);
  return winding ? "Logical failure" : "Success";
}

export function noise(graph, p, seed) {
  let state = seed >>> 0;
  return graph.edges.map(() => {
    state = (Math.imul(1664525, state) + 1013904223) >>> 0;
    return Number(state / 4294967296 < p);
  });
}

function paths(graph, source) {
  const distance = Array(graph.n).fill(Infinity), from = [], via = [];
  const queue = [source];
  let boundaryNode = -1, boundaryEdge = -1;
  distance[source] = 0;
  for (let q = 0; q < queue.length; q++) {
    const u = queue[q];
    for (const [v, edge] of graph.neighbors[u]) {
      if (v === -1 && boundaryNode === -1) {
        boundaryNode = u;
        boundaryEdge = edge;
      } else if (v >= 0 && distance[v] === Infinity) {
        distance[v] = distance[u] + 1;
        from[v] = u;
        via[v] = edge;
        queue.push(v);
      }
    }
  }
  return target => {
    let node = target === -1 ? boundaryNode : target;
    if (node === -1) return null;
    const edges = target === -1 ? [boundaryEdge] : [];
    while (node !== source) {
      edges.push(via[node]);
      node = from[node];
    }
    return edges;
  };
}

function exact(graph, syndrome) {
  const defects = bitIndices(syndrome);
  if (defects.length > MATCH_CAP || (graph.geometry === "toric" && defects.length % 2 !== 0))
    return null;
  const available = defects.map(source => {
    const to = paths(graph, source);
    return {pairs: defects.map(to), boundary: to(-1)};
  });
  const memo = new Map([[0, [0, 0, []]]]);
  function best(mask) {
    if (memo.has(mask)) return memo.get(mask);
    const i = 31 - Math.clz32(mask & -mask);
    const remaining = mask ^ (1 << i);
    let result = [Infinity, 0, []];
    function candidate(rest, path) {
      if (!path) return;
      const value = best(rest)[0] + path.length;
      if (value < result[0]) result = [value, rest, path];
    }
    for (let j = i + 1; j < defects.length; j++)
      if (remaining & (1 << j)) candidate(remaining ^ (1 << j), available[i].pairs[j]);
    candidate(remaining, available[i].boundary);
    memo.set(mask, result);
    return result;
  }
  const correction = graph.edges.map(() => 0);
  let mask = (1 << defects.length) - 1;
  while (mask) {
    const [cost, next, path] = best(mask);
    if (!Number.isFinite(cost)) return null;
    for (const i of path) correction[i] ^= 1;
    mask = next;
  }
  return correction;
}

function toricStencil(graph) {
  const {d, n, points} = graph;
  const id = (x, y) => ((y + d) % d) * d + (x + d) % d;
  const directions = points.map(([x, y], i) => {
    const west = id(x-1,y), north = id(x,y-1);
    return [[id(x+1,y),i], [west,west], [id(x,y+1),n+i], [north,n+north]];
  });
  const colors = d % 2 ? 3 : 2;
  const phases = Array.from({length: colors*2}, () => []);
  points.forEach(([x,y], i) => {
    const color = position => colors === 3 && position === d-1 ? 2 : position % 2;
    phases[color(x)].push([i, ...directions[i][0]]);
    phases[colors+color(y)].push([i, ...directions[i][2]]);
  });
  return {directions, phases};
}

function fieldSteps(directions, source, opts, nonlinear, emit) {
  let field = source.map(() => 0);
  let substrate = source.map(() => 1);
  for (let step = 0; step < opts.steps; step++) {
    const next = [];
    const nextSubstrate = [];
    for (let i = 0; i < source.length; i++) {
      const [e,w,s,n] = directions[i].map(([j]) => j);
      const gathered = (field[e] + field[w]) + (field[s] + field[n]);
      const v = field[i], u = substrate[i];
      if (nonlinear) {
        const lapU = substrate[e] + substrate[w] + substrate[s] + substrate[n] - 4*u;
        const reaction = u*v*v;
        next[i] = v + 0.08*(gathered-4*v) + reaction - (opts.feed+opts.kill)*v + 0.1*source[i]*(1-v);
        nextSubstrate[i] = u + 0.16*lapU - reaction + opts.feed*(1-u);
      } else {
        next[i] = source[i] + opts.retention*((1-opts.diffusion)*v + opts.diffusion*gathered*0.25);
      }
    }
    field = next;
    if (nonlinear) substrate = nextSubstrate;
    emit(field);
  }
  return field;
}

export function decode(graph, syndrome, opts) {
  const start = performance.now();
  const occupancy = syndrome.slice(), correction = graph.edges.map(() => 0), frames = [];
  const capture = (label, field = null, wave = null) => {
    frames.push({label, syndrome:occupancy.slice(), correction:correction.slice(), field, wave});
  };
  capture("Input syndrome");
  const method = opts.method;
  if (method.startsWith("tagged")) {
    if (graph.geometry !== "toric") throw new RangeError("Tagged laboratory rules currently use a toric grid.");
    const trial=tagged(graph,syndrome,opts,{
      waveFrame:(tick,tags)=>capture("Tagged wave · tick "+tick,null,{tick,tags}),
      fieldFrame:field=>capture("Syndrome-conditioned excitation",field),
    });
    trial.correction.forEach((bit,i)=>{correction[i]=bit;});
    const localBoundary=boundary(graph,correction);
    occupancy.forEach((bit,i)=>{occupancy[i]=bit^localBoundary[i];});
    capture("Inspect pairing and parity",trial.field,{decisions:trial.decisions});
  } else if (method !== "mwpm") {
    if (graph.geometry !== "toric") throw new RangeError("Local rules currently use a toric grid.");
    const {directions, phases} = toricStencil(graph);
    function annihilate() {
      for (const phase of phases)
        for (const [u,v,edge] of phase)
          if (occupancy[u] && occupancy[v]) { occupancy[u] ^= 1; occupancy[v] ^= 1; correction[edge] ^= 1; }
      capture("Adjacent annihilation");
    }
    annihilate();
    if (method !== "adjacent") {
      for (let cycle = 0; cycle < opts.cycles; cycle++) {
        const field = fieldSteps(directions, occupancy, opts, method.startsWith("gray"),
          values => capture("Field update", values));
        const preferred = directions.map(neighbors => {
          let best = -Infinity, second = -Infinity, choice = -1;
          neighbors.forEach(([target], j) => {
            const value = occupancy[target] ? -Infinity : field[target];
            if (value > best) { second = best; best = value; choice = j; }
            else if (value > second) second = value;
          });
          return best > second + 1e-12 ? choice : -1;
        }).map((direction,i) => occupancy[i] ? direction : -1);
        for (let k = 0; k < 4; k++) {
          preferred.forEach((direction,i) => {
            const [target, edge] = directions[i][k];
            if (direction === k && !occupancy[target]) {
              occupancy[i] ^= 1; occupancy[target] ^= 1; correction[edge] ^= 1;
            }
          });
        }
        capture("Resolve local hops", field);
        annihilate();
      }
    }
  }
  let status = occupancy.some(Boolean) ? "Local budget exhausted" : "Syndrome cleared";
  if (method === "mwpm" || method.endsWith("hybrid")) {
    if (occupancy.some(Boolean)) {
      const extra = exact(graph, occupancy);
      if (extra) {
        for (let i = 0; i < correction.length; i++) correction[i] ^= extra[i];
        const residual = boundary(graph, correction).map((bit, i) => bit ^ syndrome[i]);
        if (residual.some(Boolean)) throw new Error("Exact matching returned inconsistent parity.");
        occupancy.fill(0);
        status = "Syndrome cleared";
        capture("Exact matching");
      } else {
        status = "Matching budget exceeded";
      }
    }
  }
  return {method, frames, correction, status, elapsedMs:performance.now()-start};
}
