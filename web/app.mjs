import {mountLab,methodNames} from "./lab.mjs";

const main = document.querySelector("main");
const repository = "https://github.com/qntmspark/morphological-quantum-decoders";
const asset = name => "./data/" + name;
async function read(name,json=false) {
  const response = await fetch(asset(name));
  if (!response.ok) throw new Error("Could not load " + name);
  return json ? response.json() : response.text();
}
const pct = value => (100 * Number(value)).toFixed(2) + "%";
const page = (head,sub) => `<section class="page-head"><h1>${head}</h1><p>${sub}</p></section>`;
const atlasData = () => read("morphology/atlas.json",true);
const csv = source => {
  const [header,...rows] = source.trim().split(/\r?\n/).map(line=>line.split(","));
  return rows.map(row=>Object.fromEntries(header.map((key,i)=>[key,row[i]])));
};
const palette = [[17,13,36],[53,27,102],[140,52,125],[228,105,83],[252,188,99],[255,240,177]];
function color(value) {
  const t = Math.min(254,Math.max(0,value))/255*(palette.length-1);
  const k = Math.floor(t), part = t-k;
  return palette[k].map((v,i)=>Math.round(v+(palette[k+1][i]-v)*part));
}
function home(root) {
  root.innerHTML = `
    <section class="hero">
      <div>
        <p class="kicker">Open computational research</p>
        <h1>Morphological<br>Quantum <span>Decoders</span></h1>
        <p class="lede">Can a field that only sees its neighbors help a quantum memory recover? Run an experiment, follow the recovery chain, and see where local rules succeed or fail.</p>
        <div class="actions"><a class="button primary" href="#laboratory">Launch laboratory <span aria-hidden="true">→</span></a><a class="secondary-link" href="#benchmarks">Read the benchmarks</a></div>
      </div>
      <div>
        <div class="mosaic" aria-label="Four numerical morphology samples">
          ${[["f2-k2","Autocatalytic network"],["f1-k2","Localized concentrations"],["excitable","Curling excitable front"],["f3-k3","Coupled filaments"]].map(([image,title]) => `
            <figure><img src="./data/morphology/${image}.png" alt="${title} in a numerical field"><canvas width="54" height="54" aria-hidden="true"></canvas><figcaption>${title}</figcaption></figure>`).join("")}
        </div>
        <div class="figure-note"><span>Numerical fields · periodic grids</span><button type="button" id="animate">Animate fields</button></div>
      </div>
    </section>
    <section class="band" aria-label="Research result">
      <b>Pilot result</b><p>Diffusion reduced fallback calls, while logical failure increased. In a separate warmed CPU test, the hybrid also ran slower than matching.</p><a href="#notes">Read the failure analysis <span aria-hidden="true">↗</span></a>
    </section>
    <section class="index-section">
      <div class="section-head"><h2>Explore the research</h2></div>
      <div class="index-grid">
        <a class="index-item" href="#laboratory"><svg class="preview" viewBox="0 0 360 129" aria-hidden="true">
          <defs><pattern id="checkgrid" width="27" height="27" patternUnits="userSpaceOnUse"><path d="M27 0H0v27" fill="none" stroke="#544463"/><circle cx="0" cy="0" r="2" fill="#7d678c"/></pattern></defs>
          <path fill="url(#checkgrid)" d="M0 0h360v129H0z"/><path d="M81 81h54V54h54V27h54" stroke="#8bddd5" stroke-width="3" fill="none"/>
          <circle cx="81" cy="81" r="5" fill="#fec77b"/><circle cx="243" cy="27" r="5" fill="#fec77b"/><circle cx="297" cy="81" r="5" fill="#fec77b"/></svg>
          <h3>Decoder laboratory <span class="link-arrow" aria-hidden="true">↗</span></h3><p>Replay defects, fields and recovery edges.</p></a>
        <a class="index-item" href="#atlas"><img src="./data/morphology/f2-k3.png" alt=""><h3>Morphology atlas <span class="link-arrow" aria-hidden="true">↗</span></h3><p>Scan feed and kill rates, then inspect a field surface.</p></a>
        <a class="index-item" href="#benchmarks"><div class="preview"><img src="./data/pilot/toric_comparison.png" alt=""></div><h3>Benchmarks <span class="link-arrow" aria-hidden="true">↗</span></h3><p>Compare paired failure counts, uncertainty and runtime.</p></a>
      </div>
    </section>`;
  let running, disconnected = false;
  const button = root.querySelector("#animate");
  const canvases = Array.from(root.querySelectorAll(".mosaic canvas"));
  const clear = () => {clearInterval(running); running=undefined;};
  button.onclick = async () => {
    if (running) {clear();button.textContent="Animate fields";return;}
    button.disabled=true;
    try {
      const data = await atlasData();
      if (disconnected) return;
      const ordered = ["f2-k2.png","f1-k2.png","excitable.png","f3-k3.png"].map(name=>data.hero.find(field=>field.image===name));
      let step = 0;
      function frame() {
        canvases.forEach((canvas,i) => {
          const values = ordered[i]?.frames;
          if (!values?.length) return;
          const g=canvas.getContext("2d");
          const image=g.createImageData(data.side,data.side);
          values[step%values.length].forEach((value,j)=>image.data.set([...color(value),255],4*j));
          g.putImageData(image,0,0);
          canvas.dataset.ready="";
        });
        step++;
      }
      frame(); running=setInterval(frame,340); button.textContent="Pause fields";
    } catch {button.textContent="Animation unavailable";}
    finally {button.disabled=false;}
  };
  return () => {disconnected=true; clear();};
}

function drawSurface(canvas, values, side, angle) {
  const g=canvas.getContext("2d");
  const {width,height}=canvas;
  g.fillStyle="#120e1b"; g.fillRect(0,0,width,height);
  const point=(x,y) => {
    const a=x/(side-1)-.5, b=y/(side-1)-.5;
    const u=a*Math.cos(angle)-b*Math.sin(angle), v=a*Math.sin(angle)+b*Math.cos(angle);
    return [width*.5+u*width*.68,height*.61+v*height*.39-(values[y*side+x]/255)*height*.38,v];
  };
  const polygons=[];
  for (let y=0;y<side-3;y+=3) {
    for (let x=0;x<side-3;x+=3) {
      const corners=[point(x,y),point(x+3,y),point(x+3,y+3),point(x,y+3)];
      polygons.push([corners,corners.reduce((a,p)=>a+p[2],0),values[y*side+x]]);
    }
  }
  polygons.sort((a,b)=>a[1]-b[1]);
  for (const [points, ,value] of polygons) {
    g.beginPath(); g.moveTo(...points[0].slice(0,2));
    points.slice(1).forEach(p=>g.lineTo(...p.slice(0,2))); g.closePath();
    g.fillStyle=`rgb(${color(value).join(",")})`;g.fill();
    g.strokeStyle="#73608e60";g.lineWidth=.55;g.stroke();
  }
}

function atlas(root) {
  root.innerHTML=page("Morphology atlas","Explore the same Gray–Scott parameter grid under autonomous evolution and paired toric decoding.")+`
    <div class="section-actions"><button id="patterns" aria-pressed="true">Concentration fields</button>
      <button id="rates" aria-pressed="false">Logical failure</button><a class="button" href="./data/morphology/atlas.csv" download>Download CSV</a></div>
    <div class="atlas-layout"><section class="panel" aria-labelledby="atlas-grid-head"><h2 id="atlas-grid-head">Feed rate F × removal rate k</h2><div id="atlas-grid" class="atlas-grid" role="group" aria-label="Feed and kill parameter combinations">Loading numerical fields…</div></section>
    <section class="panel atlas-detail"><h2 id="atlas-selection">Selected field</h2><canvas id="surface" width="520" height="385" role="img" aria-label="Rotatable three-dimensional concentration surface"></canvas>
    <label class="control-label" for="rotation">Rotate surface<input type="range" id="rotation" min="0" max="360" value="37"></label><div id="atlas-properties"></div></section></div>
    <p class="page-bottom">Pattern labels describe field snapshots. Decoder runs use syndrome-seeded fields and a residual matching stage. Each cell uses the same 384 distance-9 toric trials at 6% bit-flip noise.</p>`;
  const view=root.querySelector("#atlas-grid");
  let active = true;
  atlasData().then(data=>{
    if (!active) return;
    let selected=data.records.findIndex(row=>row.image==="f3-k3.png");
    const side=data.side, props=root.querySelector("#atlas-properties"), rotation=root.querySelector("#rotation");
    view.style.gridTemplateColumns=`minmax(2.25rem,.57fr) repeat(${data.config.kills.length},1fr)`;
    const tile=(record,i)=>`<button class="atlas-tile" data-index="${i}" aria-label="Feed ${record.feed}, kill ${record.kill}" aria-pressed="false" style="--rate:${100*record.logical_failures/record.shots}%"><img src="./data/morphology/${record.image}" alt=""><abbr>${pct(record.logical_failures/record.shots)}</abbr></button>`;
    view.innerHTML="<span></span>"+data.config.kills.map(k=>`<span class="atlas-col">${k.toFixed(3)}</span>`).join("")+
      data.config.feeds.map(f=>`<span class="atlas-row">${f.toFixed(3)}</span>`+
        data.records.map((record,i)=>record.feed === f ? tile(record,i) : "").join("")).join("");
    function show() {
      const c=data.records[selected];
      root.querySelector("#atlas-selection").textContent=`F ${c.feed.toFixed(3)} · k ${c.kill.toFixed(3)}`;
      view.querySelectorAll("[data-index]").forEach(element=>element.setAttribute("aria-pressed",String(Number(element.dataset.index)===selected)));
      const list=[["Snapshot",c.regime],["Spectral entropy",c.spectral_entropy.toFixed(3)],
        ["Characteristic wavelength",c.wavelength ? c.wavelength.toFixed(1)+" cells":"—"],
        ["Frame-to-frame RMS",c.temporal_rms_64.toExponential(2)],["Logical failures",`${c.logical_failures} / ${c.shots}`],
        ["Matching alone",`${c.mwpm_logical_failures} / ${c.shots}`],["Fallback",pct(c.fallback/c.shots)]];
      props.innerHTML=list.map(([key,value])=>`<div class="metric"><span>${key}</span><b>${value}</b></div>`).join("");
      drawSurface(root.querySelector("#surface"),c.samples,side,Number(rotation.value)*Math.PI/180);
    }
    view.onclick=event=>{
      const target=event.target.closest("[data-index]");
      if (target) {selected=Number(target.dataset.index); show();}
    };
    rotation.oninput=show;
    const setRates=enabled=>{
      root.querySelector("#patterns").setAttribute("aria-pressed",String(!enabled));
      root.querySelector("#rates").setAttribute("aria-pressed",String(enabled));
      view.querySelectorAll(".atlas-tile").forEach(element=>element.classList.toggle("rate",enabled));
    };
    root.querySelector("#patterns").onclick=()=>setRates(false);
    root.querySelector("#rates").onclick=()=>setRates(true);
    show();
  }).catch(error=>{if(active)view.textContent=error.message;});
  return ()=>{active=false;};
}

const benchmarkInfo = {
  pilot:{name:"Reproduced v0.1 pilot",file:"pilot/results.csv",p:"data_p",mode:"failure"},
  holdout:{name:"Held-out field comparison",file:"holdout/results.csv",p:"data_p",mode:"failure"},
  clustering:{name:"Union–find growth reference",file:"clustering/results.csv",p:"data_p",mode:"failure"},
  runtime:{name:"End-to-end CPU timings",file:"runtime/results.csv",p:"data_p",mode:"runtime"},
  stim:{name:"Stim circuit-level check",file:"stim_rotated/results.csv",p:"p_per_enabled_location",mode:"circuit"}
};
function benchmarks(root) {
  root.innerHTML=page("Benchmarks","Paired logical outcomes, residual syndromes and measured decoder costs from the archived experiments.")+`
    <section class="panel"><div class="fields benchmark-tools">
      <label>Study<select id="study">${Object.entries(benchmarkInfo).map(([key,value])=>`<option value="${key}">${value.name}</option>`).join("")}</select></label>
      <label>Distance<select id="bench-distance"></select></label><label>Fault probability<select id="bench-p"></select></label>
    </div><div id="bench-contents" aria-live="polite">Loading benchmark…</div><a class="button" id="bench-download" href="./data/pilot/results.csv" download>Download study CSV</a></section>
    <p class="page-bottom"><a href="#notes">Evaluation methods and negative results</a>. Timing and logical rates use different protocols; the study selector names the source.</p>`;
  const query=id=>root.querySelector("#"+id);
  const study=query("study"), dField=query("bench-distance"), pField=query("bench-p"), output=query("bench-contents");
  let active=true, loader=0;
  const label = key => ({mwpm:"MWPM",adjacent:"Adjacent CA",diffusion:"Diffusion",
    adjacent_mwpm:"Adjacent + MWPM",diffusion_mwpm:"Diffusion + MWPM"})[key] ||
    methodNames[key] || (key ? key.replaceAll("_"," ") : "MWPM");
  const select=(field,values,formatter)=>field.innerHTML=values.map(value=>`<option value="${value}">${formatter(value)}</option>`).join("");
  async function refresh() {
    const id=++loader;
    try {
      const group=benchmarkInfo[study.value], rows=csv(await read(group.file));
      if (!active || id!==loader) return;
      const unique=key=>Array.from(new Set(rows.map(row=>row[key])));
      select(dField,unique("distance"),value=>value);
      select(pField,unique(group.p),pct);
      query("bench-download").href=asset(group.file);
      if (study.value === "pilot" || study.value === "runtime") {
        dField.value="13"; pField.value="0.06";
      }
      function render() {
        const chosen=rows.filter(row=>row.distance===dField.value && row[group.p]===pField.value);
        const metric=row=>group.mode==="runtime" ? Number(row.cpu_us_per_shot) :
          Number(row.failure_rate ?? row.total_failure ?? row.logical_failures/row.shots);
        const fmt=group.mode==="runtime" ? n=>`${n.toFixed(1)} µs` : pct;
        const max=Math.max(...chosen.map(metric),1e-7);
        const head=group.mode==="runtime" ? ["Decoder","µs/shot","Paired slowdown","Fallback"] :
          ["Decoder","Shots","Uncleared","Logical failures","95% interval"];
        const rowCells=row=>group.mode==="runtime" ?
          [label(row.decoder),fmt(metric(row)),Number(row.paired_slowdown).toFixed(2)+"×",row.fallback_shots] :
          [label(row.decoder),row.shots,row.syndrome_failures ?? row.budget_exhausted ?? "—",row.logical_failures,
            pct(row.failure_ci_low ?? row.wilson_low)+"–"+pct(row.failure_ci_high ?? row.wilson_high)];
        output.innerHTML=`<div class="benchmark-plot" aria-label="Selected rates">${chosen.map(row=>`
          <div class="bar-row"><span>${label(row.decoder)}</span><div class="bar"><i style="width:${metric(row)/max*100}%"></i></div><span>${fmt(metric(row))}</span></div>`).join("")}</div>
          <div class="table-wrap"><table><thead><tr>${head.map(col=>`<th scope="col">${col}</th>`).join("")}</tr></thead><tbody>
          ${chosen.map(row=>`<tr>${rowCells(row).map((value,i)=>`<td class="${i?"num":""}">${value}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
      }
      render(); dField.onchange=render; pField.onchange=render;
    } catch(error) {if(active&&id===loader)output.textContent=error.message;}
  }
  study.onchange=refresh;
  refresh();
  return ()=>{active=false;};
}

const content = {
  library:["Decoder library","Recovery policies and the information each decoder can use.",`
    <h2>Minimum-weight matching</h2><p>Pair defects by shortest weighted paths, allowing a path to a spatial boundary on the planar graph. The Python reference uses PyMatching. The browser demonstrator minimizes chain weight by exhaustive subset dynamic programming, with a sixteen-defect cap.</p>
    <h2>Adjacent-pair automaton</h2><p>Each edge-color phase flips an edge if both endpoints are occupied. Edge flips are XORed into the accumulated recovery.</p>
    <h2>Damped diffusion</h2><p><code>u′ = s + r[(1 − D)u + D·mean(neighbors)]</code>. A defect can hop toward the strongest unoccupied neighbor when the score breaks a tie. Fixed direction priority arbitrates collisions.</p>
    <h2>Gray–Scott field</h2><p>Two concentrations evolve using the autocatalytic term <code>u v²</code>. A measured defect injects <code>λ·s·(1 − v)</code> into the second field. Direct recovery follows the resulting scalar potential.</p>
    <h2>Soft matching</h2><p>Python experiments discount edge costs according to the two endpoint concentrations before solving matching. The correction comes from one global solve. The field scores are heuristic and have no calibrated likelihood interpretation.</p>
    <p><a href="${repository}/blob/main/docs/design.md">Geometry, chain algebra and update schedule ↗</a></p>`],
  notes:["Research notes","Exact counterexamples, reproduced results and open questions.",`
    <h2>A two-fault counterexample</h2><p>Two horizontal faults on a distance-five torus produce four defects. The adjacent rule chooses the edge between the two inner defects. Diffusion closes the remaining route across the periodic seam, creating a recovery that differs from MWPM by a winding loop.</p>
    <p><a href="?witness=1#laboratory">Replay the exact witness in the lab →</a> · <a href="./data/holdout/witness.json" download>Download witness JSON</a></p>
    <h2>Fallback is a workload measure</h2><p>Local updates reduced the number of defect endpoints reaching matching. Timed batches include the local work, syndrome bookkeeping, and any matching call. These measurements showed increased CPU cost for diffusion.</p>
    <h2>Field morphology and logical accuracy</h2><p>The atlas links autonomous pattern descriptors to a separate paired decoder experiment. It is an exploratory look at a small parameter grid. Correlation here does not establish a phase transition or a causal decoding mechanism.</p>
    <p><a href="${repository}/blob/main/docs/research-report.md">Full research report ↗</a> · <a href="${repository}/blob/main/docs/literature.md">Primary-source literature review ↗</a></p>`],
  docs:["Documentation","Installation, reproduction commands and the Python API.",`
    <h2>Install from a checkout</h2><pre><code>python -m pip install -e ".[research,test]"
mqd run configs/toric_pilot.toml runs/toric_pilot
mqd atlas configs/atlas.toml runs/atlas
mqd lab dist/lab --serve</code></pre>
    <h2>Python API</h2><p>Construct a decoding graph with <code>mqd.codes.toric_code</code> or <code>planar_code</code>. Use <code>Graph.syndrome</code> on a binary edge chain and <code>Decoder.decode</code> on a batch of syndrome rows. Score the residual with the graph’s syndrome and observable maps.</p>
    <h2>Reproducibility</h2><p>The original pilot has archived TOML and result manifests. The held-out experiment and atlas have separate seeds. Browser matching is an educational, bounded-size exact solver.</p>
    <p><a href="${repository}/blob/main/README.md">Repository quick start ↗</a> · <a href="${repository}/blob/main/CONTRIBUTING.md">Contributing ↗</a></p>`]
};

let cleanup=()=>{};
function route() {
  const path=location.hash.slice(1)||"home";
  if (path==="main") return;
  cleanup();
  document.querySelectorAll("nav a").forEach(a=>{
    if (a.getAttribute("href")==="#"+path) a.setAttribute("aria-current","page");
    else a.removeAttribute("aria-current");
  });
  let title;
  if (path in content) {
    const [head,sub,body]=content[path];
    main.innerHTML=page(head,sub)+`<article class="prose">${body}</article>`;
    title=head;cleanup=()=>{};
  } else {
    const views={home:[home,""],laboratory:[mountLab,"Laboratory"],atlas:[atlas,"Atlas"],benchmarks:[benchmarks,"Benchmarks"]};
    const [view,name]=views[path]||views.home;
    title=name;cleanup=view(main)||(()=>{});
  }
  document.title=(title?title+" · ":"")+"Morphological Quantum Decoders";
  window.scrollTo(0,0);
}
window.addEventListener("hashchange",route);
route();
