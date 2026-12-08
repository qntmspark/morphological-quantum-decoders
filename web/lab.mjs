import {bitIndices, boundary, lattice, noise, score} from "./engine.mjs";
import {drawTagVolume, tagColor} from "./research-v03.mjs";

export const methodNames = {
  mwpm:"Exact matching", adjacent:"Adjacent CA", diffusion:"Bounded diffusion",
  "diffusion-hybrid":"Diffusion + matching", gray:"Gray–Scott field", "gray-hybrid":"Gray–Scott + matching",
  "tagged":"Certified tagged wave", "tagged-hybrid":"Certified wave + matching",
  "tagged-greedy":"Greedy tagged wave", "tagged-linear-hybrid":"Linear tagged + matching",
  "tagged-nonlinear-hybrid":"Nonlinear tagged + matching"
};
const counts = values => bitIndices(values).length;
const download = (filename, data) => {
  const url = URL.createObjectURL(new Blob([JSON.stringify(data, null, 2)], {type:"application/json"}));
  const a = document.createElement("a");
  a.href = url; a.download = filename; a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
};

function draw(canvas, graph, frame, shadow) {
  const ctx = canvas.getContext("2d");
  const {width,height} = canvas;
  ctx.fillStyle = "#130f1d"; ctx.fillRect(0,0,width,height);
  if (!frame) return;
  const {geometry,d,w,points,edges} = graph;
  const gap = Math.min(width/(w+1), height/(d+1));
  const x0 = (width-gap*(w-1))/2, y0 = (height-gap*(d-1))/2;
  const positions = points.map(([x,y]) => [x0+x*gap,y0+y*gap]);
  const max = frame.field ? Math.max(...frame.field) : 0;
  if (max > 0) {
    frame.field.forEach((value,i) => {
      const [x,y] = positions[i], level = value/max;
      ctx.fillStyle = `rgba(150,83,214,${Math.min(0.84,level*0.86)})`;
      ctx.fillRect(x-gap/2,y-gap/2,gap,gap);
    });
  }
  function segment(u,v,kind) {
    let [x,y] = u >= 0 ? positions[u] : [positions[v][0]-gap,positions[v][1]];
    let [a,b] = v >= 0 ? positions[v] : [positions[u][0]+gap,positions[u][1]];
    ctx.strokeStyle = kind === "correction" ? "#82ddd5" : kind === "hidden" ? "#f37f94" : "#4a3d58";
    ctx.lineWidth = kind === "grid" ? 1.1 : Math.max(2.8,gap*.065);
    function line(x1,y1,x2,y2) {
      ctx.beginPath(); ctx.moveTo(x1,y1); ctx.lineTo(x2,y2); ctx.stroke();
    }
    if (geometry === "toric" && (Math.abs(x-a)>gap*1.5 || Math.abs(y-b)>gap*1.5)) {
      const dx = y===b ? gap*.45 : 0, dy = x===a ? gap*.45 : 0;
      ctx.setLineDash([3,3]);
      line(x,y,x+dx,y+dy); line(a-dx,b-dy,a,b);
      ctx.setLineDash([]);
    } else line(x,y,a,b);
  }
  edges.forEach(([u,v]) => segment(u,v,"grid"));
  if (shadow) edges.forEach(([u,v],i) => { if (shadow[i]) segment(u,v,"hidden"); });
  edges.forEach(([u,v],i) => { if (frame.correction[i]) segment(u,v,"correction"); });
  positions.forEach(([x,y],i) => {
    const tags = frame.wave?.tags?.[i] ?? [];
    ctx.beginPath();
    ctx.fillStyle = tags.length>1 ? "#fff2e1" : tags.length ? tagColor(tags[0].origin) :
      frame.syndrome[i] ? "#fec77b" : "#61516e";
    ctx.arc(x,y,frame.syndrome[i] || tags.length ? Math.max(4.2,gap*.13) : Math.max(1.7,gap*.038),0,Math.PI*2);
    if (frame.syndrome[i] && tags.length) {
      ctx.strokeStyle = "#fec77b"; ctx.lineWidth = 2; ctx.stroke();
    }
    ctx.fill();
  });
}

export function mountLab(root) {
  root.innerHTML = `
    <section class="page-head"><h1>Decoder laboratory</h1><p>Run an X-sector code-capacity trial. Replay the local field, inspect recovery edges and compare decoders on the same syndrome.</p></section>
    <div class="lab">
      <aside class="panel">
        <h2>Experiment</h2>
        <div class="fields"><form id="experiment">
          <label>Geometry<select id="geometry"><option value="toric">Toric code</option><option value="planar">Planar surface code</option></select></label>
          <label>Decoder<select id="decoder">${Object.entries(methodNames).map(([id,name]) => `<option value="${id}" ${id==="tagged-hybrid"?"selected":""}>${name}</option>`).join("")}</select></label>
          <div class="two"><label>Distance<input id="distance" type="number" min="3" max="25" step="1" value="9" required></label>
          <label>Seed<input id="seed" type="number" min="0" max="4294967295" step="1" value="8123" required></label></div>
          <label>Data error (%)<input id="probability" type="number" min="0" max="49" step="0.25" value="4" required></label>
          <details><summary>Field parameters</summary><div>
            <label>Cycles<input id="cycles" type="number" min="1" max="10" value="3" required></label>
            <label>Field steps<input id="steps" type="number" min="1" max="32" value="4" required></label>
            <label>Diffusion (linear)<input id="diffusion" type="number" min="0" max="1" step="0.01" value="0.8" required></label>
            <label>Retention (linear)<input id="retention" type="number" min="0" max="1" step="0.01" value="0.85" required></label>
            <label>Feed (Gray–Scott)<input id="feed" type="number" min="0" max="0.1" step="0.001" value="0.035" required></label>
            <label>Kill (Gray–Scott)<input id="kill" type="number" min="0" max="0.1" step="0.001" value="0.06" required></label>
          </div></details>
          <details><summary>Tagged wave controls</summary><div>
            <label>Wave radius<input id="wave-radius" type="number" min="1" max="4" value="2" required></label>
            <label>Isolation buffer<input id="wave-buffer" type="number" min="0" max="2" value="0" required></label>
            <label>Excitation steps<input id="wave-steps" type="number" min="1" max="48" value="12" required></label>
            <label>Source amplitude<input id="wave-source" type="number" min="0" max="2" step="0.05" value="0.8" required></label>
            <label>Route margin<input id="wave-margin" type="number" min="0" max="1" step="0.001" value="0.004" required></label>
          </div></details>
          <label class="check wide"><input id="compare" type="checkbox" checked> Run a paired comparison</label>
          <label>Compare against<select id="compare-with"><option value="mwpm">Exact matching</option><option value="tagged-hybrid">Certified wave</option><option value="tagged-linear-hybrid">Linear tagged</option><option value="diffusion-hybrid">Original diffusion</option></select></label>
          <button class="primary wide" type="submit">Generate &amp; decode <span aria-hidden="true">→</span></button>
          <button class="wide" type="button" id="witness">Load two-fault witness</button>
        </form></div>
      </aside>
      <section class="panel stage" aria-labelledby="stage-title">
        <div class="stage-context"><h2 id="stage-title">Syndrome lattice</h2><span id="stage-label">Computing trial…</span></div>
        <canvas id="lattice" width="700" height="648" role="img" aria-label="Syndrome lattice with defects and correction edges"></canvas>
        <div class="timeline">
          <div class="actions"><button type="button" id="play">Play</button><button type="button" id="step">Step</button><button type="button" id="reset">Reset</button>
          <label for="speed">Speed <select id="speed"><option value="700">0.5×</option><option value="350" selected>1×</option><option value="120">3×</option></select></label></div>
          <label for="timeline">Step <input id="timeline" type="range" min="0" value="0" max="0"><span id="frame-number">0 / 0</span></label>
          <div class="wave-tools" id="wave-tools" hidden>
            <label>View<select id="wave-view"><option value="lattice">Lattice</option><option value="spacetime">3D spacetime</option></select></label>
            <label>Rotate view<input id="wave-angle" type="number" min="0" max="360" value="35"></label>
            <label>Inspect site<input id="wave-site" type="number" min="0" value="0"></label>
          </div>
          <label id="replay-method-label" hidden>Replay<select id="replay-method"></select></label>
          <div class="legend"><span><i class="active"></i>Defect</span><span><i class="edge"></i>Correction</span><span><i class="hidden-error"></i>Hidden fault layer</span></div>
        </div>
      </section>
      <aside class="panel inspector">
        <h2>Shot diagnostics</h2>
        <div id="diagnostics"></div>
        <p id="comparisons" role="status">Computing trial…</p>
        <div id="wave-inspection" class="wave-inspection" aria-live="polite"></div>
        <button id="toggle-hidden" type="button" aria-pressed="false">Show educational faults</button>
        <button id="export" type="button" disabled>Export trial JSON</button>
      </aside>
    </div>
    <p class="page-bottom">The worker receives syndrome bits only. The main thread scores the outcome and optionally displays hidden faults. Browser matching is exact up to 16 defects; larger matching inputs return a budget status. <a href="#failures">Explore the archived winding failures</a>.</p>`;
  const $ = id => root.querySelector("#"+id);
  const worker = new Worker(new URL("./worker.mjs",import.meta.url),{type:"module"});
  let id = 0, graph, errors, source, runs = [], index = 0, timer, settings, showHidden = false;
  let currentCase = "seeded";
  let replay = 0;
  let disconnected = false;
  const stop = () => { clearInterval(timer); timer = undefined; $("play").textContent = "Play"; };
  const render = () => {
    const run = runs[replay];
    if (!run) return;
    const frame = run.frames[index], maximum = run.frames.length-1;
    $("stage-label").textContent = frame.label;
    $("timeline").max = maximum; $("timeline").value = index;
    $("frame-number").textContent = index + " / " + maximum;
    $("step").disabled = index === maximum;
    const waves = run.frames.filter(item => item.wave?.tags);
    $("wave-tools").hidden = !waves.length;
    const shownWave = waves.filter(item => run.frames.indexOf(item)<=index).at(-1);
    const spacetime = shownWave && $("wave-view").value==="spacetime";
    $("stage-title").textContent=spacetime?"Tagged spacetime":"Syndrome lattice";
    if (spacetime) {
      drawTagVolume($("lattice"),graph,waves,read("wave-angle"),shownWave.wave.tick);
    } else draw($("lattice"),graph,frame,showHidden ? errors : null);
    $("lattice").setAttribute("aria-label", `${frame.label}, ${counts(frame.syndrome)} defects, ${counts(frame.correction)} recovery edges`);
    const metrics = [["Residual defects", counts(frame.syndrome)],["Recovery edges",counts(frame.correction)],
      ["Trial", currentCase === "witness" ? "Two-fault witness" : "Seed " + settings.seed],
      ["Outcome",index === maximum ? (run.status === "Matching budget exceeded" ? run.status : score(graph,errors,run.correction)) : "Replay in progress"]];
    $("diagnostics").innerHTML = metrics.map(([label,value]) => `<div class="metric"><span>${label}</span><b>${value}</b></div>`).join("");
    $("wave-site").max=graph.n-1;
    const tags=shownWave?.wave.tags[read("wave-site")]??[];
    const decisions=frame.wave?.decisions??[];
    if (decisions.length) {
      const rows=decisions.map(entry=>{
        const choice=entry.selected.length ? "edges "+entry.selected.join(", ") : entry.reason;
        return `<li>${entry.sources.join(", ")} · ${choice} · ${entry.alternatives.length} routes${entry.margin===null?"":" · gap "+entry.margin.toFixed(4)}</li>`;
      });
      $("wave-inspection").innerHTML=`<strong>Pairing and parity</strong><ul>${rows.join("")}</ul>`;
    } else {
      $("wave-inspection").textContent=shownWave
        ? "Site "+read("wave-site")+" arrivals · "+(tags.map(tag=>tag.origin+" at "+tag.tick).join(", ")||"none")
        : "";
    }
  };
  const advance = () => {
    if (index >= runs[replay].frames.length-1) { stop(); return; }
    index++;
    render();
    if (index === runs[replay].frames.length-1) stop();
  };
  const read = input => Number($(input).value);
  function launch(witness=false, archived=null) {
    stop();
    currentCase = witness ? "witness" : "seeded";
    graph = lattice($("geometry").value,read("distance"));
    settings = {geometry:graph.geometry,distance:graph.d,seed:read("seed"),p:read("probability")/100,
      method:$("decoder").value,cycles:read("cycles"),steps:read("steps"),diffusion:read("diffusion"),
      retention:read("retention"),feed:read("feed"),kill:read("kill"),compare:$("compare").checked,
      compareWith:$("compare-with").value,waveRadius:read("wave-radius"),
      waveBuffer:Math.min(read("wave-buffer"),read("wave-radius")),waveSteps:read("wave-steps"),
      waveMargin:read("wave-margin"),waveSource:read("wave-source")};
    errors = witness ? graph.edges.map((_,i) => Number((archived??[1,3]).includes(i))) : noise(graph,settings.p,settings.seed);
    source = boundary(graph,errors);
    $("comparisons").textContent = "Computing trial…";
    $("stage-label").textContent = "Computing trial…";
    $("diagnostics").replaceChildren();
    draw($("lattice"),graph,{syndrome:source,correction:graph.edges.map(()=>0)},showHidden ? errors : null);
    runs = []; $("export").disabled = true; index = 0; replay=0;
    const methods = settings.compare ? [...new Set([settings.method,settings.compareWith])] : [settings.method];
    const {cycles,steps,diffusion,retention,feed,kill,waveRadius,waveBuffer,waveSteps,waveMargin,waveSource} = settings;
    worker.postMessage({id:++id,geometry:graph.geometry,distance:graph.d,syndrome:source,methods,
      options:{cycles,steps,diffusion,retention,feed,kill,waveRadius,waveBuffer,waveSteps,waveMargin,waveSource}});
  }
  worker.onmessage = ({data}) => {
    if (data.id !== id) return;
    if (data.error) { $("comparisons").textContent=data.error; return; }
    runs = data.runs;
    $("replay-method-label").hidden = runs.length<2;
    $("replay-method").innerHTML = runs.map((trial,i)=>`<option value="${i}">${methodNames[trial.method]}</option>`).join("");
    $("comparisons").textContent = runs.map(run => `${methodNames[run.method]} — ${run.status === "Matching budget exceeded" ?
      run.status : score(graph,errors,run.correction)}`).join(" · ");
    $("export").disabled = false;
    render();
  };
  worker.onerror = () => { $("comparisons").textContent = "The simulation worker could not start."; };
  const restrict = () => {
    const planar = $("geometry").value === "planar";
    Array.from($("decoder").options).forEach(option => option.disabled = planar && option.value !== "mwpm");
    Array.from($("compare-with").options).forEach(option => option.disabled = planar && option.value !== "mwpm");
    if (planar) { $("decoder").value = "mwpm"; $("compare-with").value = "mwpm"; }
  };
  $("geometry").addEventListener("change",restrict);
  $("experiment").addEventListener("submit",e => { e.preventDefault(); launch(); });
  $("play").addEventListener("click",() => {
    if (!runs.length) return;
    if (timer) {stop(); return;}
    if (index === runs[replay].frames.length-1) {index=0; render();}
    $("play").textContent="Pause";
    timer=setInterval(advance,read("speed"));
  });
  $("speed").addEventListener("change",() => {
    if (timer) { clearInterval(timer); timer = setInterval(advance,read("speed")); }
  });
  $("step").addEventListener("click",() => { if (runs.length) { stop(); advance(); } });
  $("reset").addEventListener("click",() => { stop(); index=0; render(); });
  $("timeline").addEventListener("input",() => { stop(); index=read("timeline"); render(); });
  $("replay-method").addEventListener("change",() => {stop();replay=read("replay-method");index=0;render();});
  for (const control of ["wave-view","wave-angle","wave-site"]) $(control).addEventListener("input",render);
  $("toggle-hidden").addEventListener("click",() => {
    showHidden = !showHidden;
    $("toggle-hidden").setAttribute("aria-pressed",String(showHidden));
    $("toggle-hidden").textContent=showHidden ? "Hide educational faults" : "Show educational faults";
    render();
  });
  $("export").addEventListener("click",() => {
    download("mqd-trial.json",{case:currentCase,settings,syndrome:source,
      ...(showHidden ? {educationalErrorLayer:errors} : {}),runs});
  });
  $("witness").addEventListener("click",() => {
    const defaults = {geometry:"toric",distance:5,decoder:"diffusion-hybrid",steps:4,cycles:3,diffusion:0.8,
      retention:0.85,probability:6};
    Object.entries(defaults).forEach(([key,value]) => $(key).value=value);
    $("compare").checked=true;
    $("compare-with").value="mwpm";
    restrict(); launch(true);
  });
  const urlParams=new URLSearchParams(location.search);
  if (urlParams.has("witness")) $("witness").click();
  else if (urlParams.has("failure")) {
    fetch("./data/v03_exact/cases.json").then(response=>response.json()).then(data=>{
      if (disconnected) return;
      const failure=data.failures[Number(urlParams.get("failure"))]??data.failures[0];
      $("distance").value=5;$("probability").value=6;$("decoder").value="tagged";
      $("compare-with").value="diffusion-hybrid";launch(true,failure.error);
    }).catch(()=>{if (!disconnected) launch();});
  } else launch();
  return () => { if (!disconnected) {disconnected=true; stop(); worker.terminate();} };
}
