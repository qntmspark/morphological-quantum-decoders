import {readFileSync} from "node:fs";
import {decode,lattice} from "./engine.mjs";

const tests=JSON.parse(readFileSync(0,"utf8"));
const results=tests.map(({geometry,distance,source,opts})=>{
  const run=decode(lattice(geometry,distance),source,opts);
  const firstCycleField=run.frames.filter(frame=>frame.field)[opts.steps-1]?.field;
  return {correction:run.correction,firstCycleField};
});
process.stdout.write(JSON.stringify(results));
