import {torus,planar,spacetime,riskChart,methodColors} from "./ambiguity-figures.mjs";

const labels={geometry:"Geometry + path margin",linear:"Linear field",nonlinear:"Nonlinear field",belief:"Local belief propagation"};
const cells={independent:"Independent",pairs:"Pairs",strings:"Straight strings",bursts:"Compact bursts",drifting_hotspot:"Drifting hotspot"};
const probability=n=>(100*n).toFixed(2)+"%";
const number=n=>Number(n).toLocaleString("en-US");
const metric=(label,value)=>`<div class="metric"><span>${label}</span><b>${value}</b></div>`;
const select=(name,options)=>Object.entries(options).map(([key,text])=>
  `<option value="${key}"${String(key)===String(name)?" selected":""}>${text}</option>`).join("");
async function read(path,json=false){
  const result=await fetch("./data/"+path);
  if(!result.ok)throw new Error("This research archive could not be loaded.");
  if(json)return result.json();
  const [heads,...lines]=(await result.text()).trim().split(/\r?\n/).map(x=>x.split(","));
  return lines.map(row=>Object.fromEntries(heads.map((key,i)=>[key,row[i]])));
}
const sum=(rows,key)=>rows.reduce((n,row)=>n+Number(row[key]),0);

export function ambiguityView(root){
  root.innerHTML=`<section class="page-head"><h1>Logical ambiguity</h1>
    <p>Change what the decoder sees, then compare the recoveries compatible with that information.</p></section>
    <section class="v05-section" aria-labelledby="witness-title">
      <div class="section-head"><h2 id="witness-title">The same local observation</h2>
      <a href="./data/v05_oracle/witnesses.json" download>Download witness data</a></div>
      <div class="v05-toolbar" id="amb-controls">
        <label class="control-label">Geometry<select id="amb-mode" disabled><option value="torus">Torus</option>
          <option value="guard">Torus · adjacent guard</option><option value="planar">Relative boundary</option>
          <option value="spacetime">Causal spacetime</option></select></label>
        <label class="control-label" id="amb-d-label">Distance<select id="amb-d" disabled></select></label>
        <label class="control-label" id="amb-r-label">Observation radius<select id="amb-r" disabled></select></label>
        <label class="control-label" id="amb-side-label">Fault realization<select id="amb-side" disabled>
          <option value="0">East</option><option value="1">West</option></select></label>
        <label class="control-label" id="amb-support-label" hidden>Allowed support<select id="amb-support">
          <option value="0">Amber region</option><option value="1">Coral region</option><option value="both">Support union</option></select></label>
      </div>
      <div class="v05-scene panel"><div class="v05-model">
        <canvas id="amb-geometry" role="img" aria-label="Recovery geometry and measured detectors" width="720" height="438"></canvas>
        <div class="v05-toolbar compact">
          <label class="control-label" id="amb-angle-label">Rotate torus<input id="amb-angle" type="range" min="0" max="360" value="145"></label>
          <label class="control-label" id="amb-time-label" hidden>Arrived detector slice<input id="amb-time" type="range" min="0" max="3" value="3"></label>
          <label id="amb-reveal-label" class="v05-checkbox"><input id="amb-reveal" type="checkbox" disabled> Reveal exterior and paths</label>
        </div></div>
        <div class="v05-side"><h3>What the decoder can see</h3><div id="amb-status" aria-live="polite">Loading the witness…</div></div>
      </div>
    </section>
    <div class="two-pane v05-section">
      <section class="panel"><h2>Logical class probabilities</h2>
        <label class="control-label">Posterior example<select id="amb-posterior" disabled></select></label>
        <div id="amb-posterior-data" aria-live="polite">Loading exact probabilities…</div>
        <p class="page-bottom"><a href="./data/v05_oracle/posterior.json" download>Download exact posterior data</a></p></section>
      <section class="panel"><h2>First failing fault order</h2>
        <label class="control-label">Toric distance<select id="amb-order" disabled></select></label>
        <div id="amb-order-data" aria-live="polite">Loading the enumerator…</div>
        <p class="page-bottom"><a href="./data/v05_exact/orbits.csv" download>Download failure symmetry classes</a></p></section>
    </div>
    <section class="v05-section" aria-labelledby="risk-title">
      <div class="section-head"><h2 id="risk-title">Commitment risk and coverage</h2>
        <a href="./data/v05_risk/risk.csv" download>Download the paired comparison</a></div>
      <div class="panel v05-risk"><div>
        <div class="v05-toolbar compact">
          <label class="control-label">Noise model<select id="amb-noise" disabled>${select("strings",cells)}</select></label>
          <label class="control-label">Policy threshold<select id="amb-threshold" disabled></select></label>
        </div><div id="amb-risk-plot"></div>
        <div class="v04-legend">${Object.entries(labels).map(([key,label])=>
          `<span><i style="background:${methodColors[key]}"></i>${label}</span>`).join("")}</div>
      </div><div id="amb-risk-table" aria-live="polite">Loading the held-out trials…</div></div>
    </section>
    <details class="panel v04-method"><summary>How to compute expected logical harm</summary>
      <p>Condition on the full syndrome <i>s</i>. Let <i>q</i> be the probability of each logical cut signature, <i>F</i> the deferral prediction and <i>g</i> the prediction after applying a local chain.</p>
      <math aria-label="Excess logical risk is q sub s of F minus q sub s of g">
        <mi>Δ</mi><mo>=</mo><msub><mi>q</mi><mi>s</mi></msub><mo>(</mo><mi>F</mi><mo>)</mo><mo>−</mo>
        <msub><mi>q</mi><mi>s</mi></msub><mo>(</mo><mi>g</mi><mo>)</mo>
      </math>
      <p>For a local observation, average this difference over all compatible full syndromes. <a href="https://github.com/qntmspark/morphological-quantum-decoders/blob/main/research/v05/theory.md">Read the derivation</a>.</p>
    </details>
    <p class="page-bottom"><a href="./data/v05_figures/ambiguity.svg" download>Download the ambiguity figure</a> ·
    <a href="./data/v05_figures/evidence.svg" download>Download the fault-order and risk figure</a></p>`;
  const q=s=>root.querySelector(s);
  let active=true;
  function error(target){return problem=>{if(active)q(target).textContent=problem.message;};}
  Promise.all([read("v05_oracle/witnesses.json",true),read("v05_oracle/guard-witnesses.json",true)]).then(([witnesses,guards])=>{
    if(!active)return;
    const canvas=q("#amb-geometry"), geometry=q("#amb-mode"),d=q("#amb-d"),r=q("#amb-r"),side=q("#amb-side");
    const list=[...new Set(witnesses.toric.map(x=>x.distance))];
    d.innerHTML=select(7,Object.fromEntries(list.map(x=>[x,x])));
    function updateRadius(){
      const choices=witnesses.toric.filter(x=>x.distance===Number(d.value)).map(x=>x.radius);
      r.innerHTML=select(choices.at(-1),Object.fromEntries(choices.map(x=>[x,x])));
    }
    updateRadius();
    function paint(){
      const mode=geometry.value, index=Number(side.value),show=q("#amb-reveal").checked;
      for(const id of ["d","angle"])q("#amb-"+id+"-label").hidden=mode!=="torus"&&mode!=="guard";
      q("#amb-r-label").hidden=mode!=="torus";
      q("#amb-time-label").hidden=mode!=="spacetime";
      q("#amb-support-label").hidden=mode!=="planar";
      for(const id of ["side","reveal"])q("#amb-"+id+"-label").hidden=mode==="planar";
      side.options[0].textContent=mode==="guard"?"Isolated pair":"East";
      side.options[1].textContent=mode==="guard"?"Exterior pair":"West";
      let details="";
      if(mode==="torus"){
        const witness=witnesses.toric.find(x=>x.distance===Number(d.value)&&x.radius===Number(r.value));
        torus(canvas,witness,index,show,Number(q("#amb-angle").value));
        const sample=witness.cases[index], logical=sample.forced_logicals.some(Boolean);
        details=metric("Visible defects",sample.observed.length)+metric("Fault weight",sample.fault.length);
        details+=show ? metric("Optimal marked edge",sample.best_uses_mark?"Use":"Leave clear")+
          metric("Cheapest wrong-bit completion",logical?"Logical winding":"Same logical class")+
          "<p>Coral traces the fault. Violet traces the constrained completion. Amber marks the frozen edge.</p>":
          "<p>East and west faults give the same local observation. Reveal the exterior to compare their best edge decisions.</p>";
      } else if(mode==="guard"){
        const example=guards.find(x=>x.distance===Number(d.value));
        const cases=[{fault:[0],forced:[0],syndrome:[0,1],observed:[0,1]},
          {fault:example.fault,forced:example.forced,syndrome:example.defects,observed:example.visible_defects}];
        torus(canvas,{...example,marked_edge:0,cases},index,show,Number(q("#amb-angle").value));
        details=metric("Guard radius",example.radius)+metric("Visible defects",2)+
          metric("Certified radius",example.radius+1)+(show?metric("Direct matching cost",index?example.direct_cost:1)+
          metric("Commit then match cost",index?example.forced_cost:1)+metric("Logical outcome",index?"Logical winding":"Correct"):"")+
          "<p>The exterior pair sits just beyond the guard. Committing the visible pair can change the logical class after matching.</p>";
      } else if(mode==="planar"){
        const current=q("#amb-support").value;
        planar(canvas,witnesses.planar,current);
        details=metric("Relative cycle certificate",current==="both"?"Fails":"Passes")+
          "<p>Each support passes alone. Their union can join the two unmeasured boundaries and flip a logical bit.</p>";
      } else {
        const t=Number(q("#amb-time").value);
        spacetime(canvas,witnesses.spacetime,index,show,t);
        details=metric("Latest arrived slice",t)+metric("Visible defects",witnesses.spacetime.cases[index].observed.length)+
          "<p>Both faults yield the same recorded sequence inside the spatial observation cylinder.</p>";
      }
      q("#amb-status").innerHTML=details;
    }
    d.onchange=()=>{updateRadius();paint();};
    for(const item of [geometry,r,side,q("#amb-angle"),q("#amb-reveal"),q("#amb-support"),q("#amb-time")])item.oninput=paint;
    for(const item of [geometry,d,r,side,q("#amb-reveal")])item.disabled=false;
    paint();
  }).catch(error("#amb-status"));

  read("v05_oracle/posterior.json",true).then(examples=>{
    if(!active)return;
    const input=q("#amb-posterior");
    input.innerHTML=select("toric_correlated_local",Object.fromEntries(examples.map(x=>
      [x.name,`${x.geometry==="toric"?"Toric":"Planar"} · ${x.noise} · ${x.footprint}`])));
    function paint(){
      const chosen=examples.find(x=>x.name===input.value);
      const bits=chosen.class_mass.length===4?["00","10","01","11"]:["0","1"];
      q("#amb-posterior-data").innerHTML=`<p class="v05-detail">Classes relative to the marked reference path.</p>`+
        chosen.class_mass.map((p,i)=>`<div class="v05-prob"><span>${bits[i]}</span><div><i style="width:${100*p}%"></i></div><b>${probability(p)}</b></div>`).join("")+
        metric("Commit excess risk",probability(chosen.commit.excess))+
        metric("Alternate excess risk",probability(chosen.alternative_commit.excess));
    }
    input.onchange=paint;input.disabled=false;paint();
  }).catch(error("#amb-posterior-data"));

  Promise.all([read("v05_exact/leading_mwpm.csv"),read("v05_exact/physical.csv")]).then(([order,observed])=>{
    if(!active)return;
    const input=q("#amb-order");
    input.innerHTML=select(7,Object.fromEntries(order.map(x=>[x.distance,x.distance])));
    function paint(){
      const choice=order.find(x=>x.distance===input.value);
      const lit=observed.filter(row=>row.distance===input.value&&row.policy==="tagged");
      const verified=lit.find(row=>Number(row.failures)>0);
      q("#amb-order-data").innerHTML=metric("Uniform MWPM minimum order",choice.minimum_failing_order)+
        metric("Leading coefficient",number(choice.leading_coefficient))+
        (lit.length?metric("Tagged hybrid",verified?"First fails at "+verified.order:"Checked through order "+lit.at(-1).order):"")+
        `<p class="v05-detail">The MWPM count follows from the straight winding theorem for independent noise, one CSS sector and an odd torus.</p>`;
    }
    input.onchange=paint;input.disabled=false;paint();
  }).catch(error("#amb-order-data"));

  read("v05_risk/risk.csv").then(rows=>{
    if(!active)return;
    const noise=q("#amb-noise"), gate=q("#amb-threshold");
    const grid=[...new Set(rows.filter(r=>r.kind==="grid").map(r=>r.cutoff))];
    gate.innerHTML='<option value="budget">Calibrated risk budget</option>'+grid.map(x=>
      `<option>${x}</option>`).join("");
    function paint(){
      const filtered=rows.filter(r=>r.cell===noise.value);
      const traces={};
      for(const method of Object.keys(labels)){
        traces[method]=grid.map(cutoff=>{
          const subset=filtered.filter(r=>r.kind==="grid"&&r.method===method&&r.cutoff===cutoff);
          return {x:sum(subset,"accepted")/sum(subset,"proposals"),y:(sum(subset,"harmful")-sum(subset,"beneficial"))/sum(subset,"shots")};
        });
      }
      q("#amb-risk-plot").innerHTML=riskChart(traces);
      const baseline=filtered.filter(r=>r.method==="direct"&&r.kind==="baseline");
      const lines=Object.entries(labels).map(([method,label])=>{
        const list=filtered.filter(r=>r.method===method&&(gate.value==="budget"?r.kind==="fixed_budget":r.kind==="grid"&&r.cutoff===gate.value));
        return `<tr><th scope="row">${label}</th><td>${number(sum(list,"accepted"))}</td><td>${number(sum(list,"harmful"))}</td>
          <td>${number(sum(list,"beneficial"))}</td><td>${number(sum(list,"failures"))}</td></tr>`;
      }).join("");
      q("#amb-risk-table").innerHTML=`<p>${number(sum(baseline,"shots"))} paired trials · ${number(sum(baseline,"failures"))} direct matching failures</p>
        <div class="table-wrap"><table><thead><tr><th>Local score</th><th>Accepted</th><th>Harmful</th><th>Beneficial</th>
          <th>Final failures</th></tr></thead><tbody>${lines}</tbody></table></div>`;
    }
    noise.onchange=gate.onchange=paint;noise.disabled=gate.disabled=false;paint();
  }).catch(error("#amb-risk-table"));
  return ()=>{active=false;};
}
