import {torus} from "./ambiguity-figures.mjs";

const names={one:"One commitment",two:"Up to two commitments",uncapped:"Uncapped commitments",
  direct:"Direct matching failure",bent:"Bent coefficient witness",two_bent:"Bent two-commit witness"};
const caps={one:"1",two:"2",uncapped:"all",direct:"0",bent:"1",two_bent:"2"};
const item=(name,value)=>`<div class="metric"><span>${name}</span><b>${value}</b></div>`;
const size=(row,r)=>`${r} ${r===1?"hop":"hops"} · ${row.guards[r].sites.length} sites`;
const choices=(keys,current,names={})=>keys.map(x=>`<option value="${x}"${x===current?" selected":""}>${names[x]??x}</option>`).join("");
async function load(file,json=false){
  const response=await fetch("./data/v06_locality/"+file);
  if(!response.ok)throw new Error("Unable to load the locality archive.");
  if(json)return response.json();
  const [head,...rows]=(await response.text()).trim().split(/\r?\n/).map(x=>x.split(","));
  return rows.map(row=>Object.fromEntries(head.map((key,i)=>[key,row[i]])));
}

export function localityView(root){
  root.innerHTML=`<section class="page-head"><h1>Locality bounds</h1>
    <p>Move the observation boundary to see when predecoding preserves correction, the leading failure count, or the full matching optimum.</p></section>
    <section class="v05-section" aria-labelledby="locality-cases">
      <div class="section-head"><h2 id="locality-cases">Guard the commitment</h2><a href="./data/v06_locality/atlas.json" download>Download winding witnesses</a></div>
      <div class="v05-toolbar">
        <label class="control-label">Toric distance<select id="local-d" aria-label="Toric distance" disabled></select></label>
        <label class="control-label">Winding witness<select id="local-case" aria-label="Winding witness" disabled></select></label>
        <label class="control-label">Guard radius<select id="local-r" aria-label="Guard radius" disabled></select></label>
        <label class="control-label">Commitment schedule<select id="local-mode" aria-label="Commitment schedule" disabled>
          <option value="simultaneous">Simultaneous</option><option value="sequential">Sequential</option></select></label>
      </div>
      <div class="v06-presets" aria-label="Guard radii">
        <button type="button" id="local-use-correct" disabled>Correction guard</button>
        <button type="button" id="local-use-coefficient" disabled>Coefficient guard</button>
        <button type="button" id="local-use-cost" disabled>Cost guard</button>
      </div>
      <div class="panel v05-scene">
        <div class="v05-model"><canvas id="local-drawing" role="img" aria-label="Torus with guard sites, physical faults and recovery edges" width="720" height="438"></canvas>
          <div class="v05-toolbar compact"><label class="control-label">Rotate torus<input type="range" id="local-rotation" min="0" max="360" value="151"></label>
          <button type="button" id="local-next" disabled>Advance replay</button></div>
          <div class="v04-legend"><span><i style="background:#ff9177"></i>Physical fault</span>
          <span><i style="background:#ffd192"></i>Committed edge</span><span><i style="background:#c2a2ee"></i>Matching completion</span></div></div>
        <div class="v05-side"><h3>Replay result</h3><div id="local-status" aria-live="polite">Loading the locality archive…</div></div>
      </div>
    </section>
    <section class="two-pane v05-section">
      <div class="panel"><h2>Three guarantees</h2><div id="local-guarantees"></div>
      <p class="v05-detail">Site counts include the endpoints. The asymmetric check uses the same low-weight cost budget and can read fewer sites.</p>
      <a href="./data/v06_locality/observation.csv" download>Download observation costs</a></div>
      <div class="panel"><h2>First failing order</h2><div id="local-order"></div>
      <p class="v05-detail">The first failing order is the fewest physical edges that can fail under the selected commitment cap.</p>
      <a href="./data/v06_locality/one_coefficients.csv" download>Download exact leading coefficients</a></div>
    </section>
    <details class="panel v04-method"><summary>Why the correction guard works</summary>
      <p>If the minimum matching splits the marked pair, it has to pay for two paths leaving the guard. An error of weight at most <i>m</i> already gives a feasible chain.</p>
      <math aria-label="twice r plus one greater than m"><mn>2</mn><mo>(</mo><mi>r</mi><mo>+</mo><mn>1</mn><mo>)</mo><mo>&gt;</mo><mi>m</mi></math>
      <p>When that inequality holds, the two exterior paths would exceed the budget. Each certified commitment then lowers the remaining optimum by one.</p>
      <a href="https://github.com/qntmspark/morphological-quantum-decoders/blob/main/research/v06/theory.md">Read the proofs</a>
    </details>
    <p class="page-bottom"><a href="./data/v06_locality/census.csv" download>Download the exhaustive census</a> ·
      <a href="./data/v06_locality/leading_d7.csv" download>Download the distance-seven coefficient check</a> ·
      <a href="#ambiguity">Explore logical ambiguity</a></p>`;
  let active=true;
  const q=key=>root.querySelector("#local-"+key);
  Promise.all([load("atlas.json",true),load("orders.csv"),load("one_coefficients.csv")]).then(([atlas,orders,coefficients])=>{
    if(!active)return;
    const distance=q("d"),candidate=q("case"),radius=q("r"),mode=q("mode"),rotation=q("rotation"),next=q("next");
    let stage=Number.POSITIVE_INFINITY;
    distance.innerHTML=choices(atlas.distances.map(row=>row.distance),7);
    const selected=()=>atlas.distances.find(row=>row.distance===Number(distance.value));
    const example=()=>selected().witnesses.find(row=>row.kind===candidate.value);
    function setDistance(){
      candidate.innerHTML=choices(selected().witnesses.map(row=>row.kind),selected().witnesses.some(row=>row.kind==="bent")?"bent":"one",names);
      radius.innerHTML=choices(selected().guards.map(row=>row.radius),example().witness_radius);
      stage=mode.value==="simultaneous"?Number.POSITIVE_INFINITY:0;
      paint();
    }
    function paint(){
      const row=selected(), witness=example(), proof=witness.variants[Number(radius.value)];
      const sequential=mode.value==="sequential";
      const rounds=(sequential?proof.commits.length:Number(!!proof.commits.length))+1;
      const step=Math.min(stage,rounds),complete=step===rounds;
      const accepted=sequential?proof.commits.slice(0,step):step?proof.commits:[];
      const residual=accepted.length?proof.steps[accepted.length-1].syndrome:witness.syndrome;
      const fallback=complete?proof.fallback:[];
      torus(q("drawing"),{distance:row.distance,marked_edges:accepted,visible:proof.guard_sites,
        cases:[{fault:witness.physical,forced:fallback,syndrome:residual}]},0,true,Number(rotation.value));
      q("status").innerHTML=item("Physical fault weight",witness.weight)+
        item("Sites in the first guard",proof.guard_sites.length)+item("Committed edges",accepted.length+" / "+proof.commits.length)+
        item("Detected defects left for matching",residual.length)+
        item("Replay stage",complete?"MWPM completed":step?"Predecoding":"Before predecoding")+
        item("Logical outcome",complete?(proof.winding.length?"Logical winding "+proof.winding.map(i=>i===0?"x":"y").join(", "):"Corrected"):"Pending")+
        `<p>${proof.commits.length<witness.proposed.length?"The rejected marks remain for matching.":
          sequential?"Each step checks the remaining syndrome.":"The selected pairs have disjoint endpoints."}</p>`;
      next.textContent=complete?"Restart replay":"Advance replay";
      q("guarantees").innerHTML=item("Guaranteed low-weight correction",size(row,row.correction_radius))+
        item("Preserve leading coefficient",size(row,row.coefficient_radius))+
        item("Preserve matching cost on all syndromes",size(row,row.cost_radius))+
        item("Asymmetric low-weight check",row.partial_sites.length+" sites");
      const order=orders.find(x=>x.distance===distance.value&&x.radius===radius.value&&x.cap===caps[witness.kind]);
      const coef=coefficients.find(x=>x.distance===distance.value&&x.radius===radius.value)||
        coefficients.filter(x=>x.distance===distance.value).at(-1);
      q("order").innerHTML=item("MWPM order",row.low_weight+1)+item("Order at this radius and cap",order.worst_fault_order)+
        item("Ascending one-commit coefficient",Number(coef.edge_lex_coefficient).toLocaleString("en-US")+" at weight "+coef.fault_order);
    }
    function reset(){
      stage=mode.value==="simultaneous"?Number.POSITIVE_INFINITY:0;
      paint();
    }
    distance.onchange=setDistance;
    candidate.onchange=()=>{radius.value=example().witness_radius;reset();};
    radius.onchange=mode.onchange=reset;
    rotation.oninput=paint;
    next.onclick=()=>{
      const proof=example().variants[Number(radius.value)];
      const rounds=(mode.value==="sequential"?proof.commits.length:Number(!!proof.commits.length))+1;
      stage=stage>=rounds?0:stage+1;
      paint();
    };
    for(const [key,property] of [["correct","correction_radius"],["coefficient","coefficient_radius"],["cost","cost_radius"]]){
      const button=q("use-"+key);
      button.onclick=()=>{radius.value=selected()[property];reset();};
      button.disabled=false;
    }
    for(const control of [distance,candidate,radius,mode,next])control.disabled=false;
    setDistance();
  }).catch(error=>{if(active)q("status").textContent=error.message;});
  return ()=>{active=false;};
}
