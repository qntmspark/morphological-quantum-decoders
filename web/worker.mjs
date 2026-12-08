import {decode,lattice} from "./engine.mjs";

self.onmessage = ({data:{id,geometry,distance,syndrome,methods,options}}) => {
  try {
    const graph = lattice(geometry, distance);
    if (syndrome.length !== graph.n || syndrome.some(bit => bit !== 0 && bit !== 1))
      throw new RangeError("Invalid syndrome.");
    self.postMessage({id,runs:methods.map(method => decode(graph,syndrome,{...options,method}))});
  } catch (error) {
    self.postMessage({id,error:error.message});
  }
};
