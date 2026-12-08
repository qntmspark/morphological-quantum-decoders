const names={symmetric:"Symmetric",asymmetric:"One ball",optimized:"Optimized"};
const coords=(site,d)=>[site%d,Math.floor(site/d)];
const circular=(coordinate,d)=>Math.min(Math.abs(coordinate),d-Math.abs(coordinate));
const dist=(p,q,d)=>circular(p[0]-q[0],d)+circular(p[1]-q[1],d);
const mod=(x,d)=>(x+d)%d;

export function observationCheck(d,budget,sites,shiftX=0,shiftY=0,vertical=false){
  const transform=site=>{
    let [x,y]=coords(site,d);
    if(vertical)[x,y]=[y,x];
    return mod(x+shiftX,d)+d*mod(y+shiftY,d);
  };
  const u=transform(0),v=transform(1);
  const observed=new Set(sites.map(transform));
  const points=Array.from({length:d*d},(_,i)=>i).filter(i=>i!==u&&i!==v);
  const fromU=points.map(i=>dist(coords(u,d),coords(i,d),d));
  const fromV=points.map(i=>dist(coords(v,d),coords(i,d),d));
  let conflicts=0,uncovered=0,example=null,bad=null,critical=null;
  for(let i=0;i<points.length;i++){
    for(let j=i+1;j<points.length;j++){
      const cost=Math.min(fromU[i]+fromV[j],fromV[i]+fromU[j]);
      if(cost>budget)continue;
      conflicts++;
      const a=points[i],b=points[j];
      const hasA=observed.has(a),hasB=observed.has(b);
      const pair={a,b,cost};
      example??=pair;
      if(!hasA&&!hasB){uncovered++;bad??=pair;}
      if(hasA!==hasB)critical??={pair,site:hasA?a:b};
    }
  }
  return {u,v,observed,conflicts,uncovered,example:bad??critical?.pair??example,critical};
}

function draw(canvas,d,scene){
  const ctx=canvas.getContext("2d");
  const w=canvas.width,h=canvas.height;
  const pad=30,gap=(w-2*pad)/d,rad=Math.min(8,.25*gap);
  function point(site){
    const [x,y]=coords(site,d);
    const [ox,oy]=coords(scene.u,d);
    return [pad+(mod(x-ox+Math.floor(d/2),d)+.5)*gap,pad+(mod(y-oy+Math.floor(d/2),d)+.5)*gap];
  }
  const dot=(site,r,color,fill=true)=>{
    ctx.beginPath();ctx.arc(...point(site),r,0,Math.PI*2);
    if(fill){ctx.fillStyle=color;ctx.fill();}
    else{ctx.strokeStyle=color;ctx.lineWidth=3;ctx.stroke();}
  };
  ctx.fillStyle="#15111e";ctx.fillRect(0,0,w,h);
  ctx.strokeStyle="#2a2337";ctx.lineWidth=1;
  for(let i=0;i<d;i++){
    const p=pad+(i+.5)*gap;
    ctx.beginPath();ctx.moveTo(p,pad+gap/2);ctx.lineTo(p,h-pad-gap/2);ctx.stroke();
    ctx.beginPath();ctx.moveTo(pad+gap/2,p);ctx.lineTo(w-pad-gap/2,p);ctx.stroke();
  }
  for(let site=0;site<d*d;site++)dot(site,rad,scene.observed.has(site)?"#ae95df":"#453b52");
  ctx.strokeStyle="#ffd093";ctx.lineWidth=Math.max(2,rad*.66);
  ctx.beginPath();ctx.moveTo(...point(scene.u));ctx.lineTo(...point(scene.v));ctx.stroke();
  for(const site of [scene.u,scene.v])dot(site,rad*1.27,"#ffd093");
  if(scene.example){
    for(const site of [scene.example.a,scene.example.b])dot(site,rad*1.7+1,scene.uncovered?"#ff967d":"#72d1c2",false);
  }
}

export function observationView(root){
  root.innerHTML=`<section class="page-head"><h1>Partial observations</h1>
    <p>Verify how many detector sites must be read to certify one adjacent pair under a known cost budget.</p></section>
    <section class="v05-section" aria-labelledby="obs-title">
      <div class="section-head"><h2 id="obs-title">Compare observation masks</h2><a href="./data/v07_validation/observation.csv" download>Download validation table</a></div>
      <div class="v05-toolbar">
        <label class="control-label">Toric distance<select id="obs-d" aria-label="Toric distance" disabled></select></label>
        <label class="control-label">Cost budget<select id="obs-b" aria-label="Cost budget" disabled></select></label>
        <label class="control-label">Pair column<select id="obs-x" aria-label="Pair column" disabled></select></label>
        <label class="control-label">Pair row<select id="obs-y" aria-label="Pair row" disabled></select></label>
        <label class="control-label">Pair direction<select id="obs-v" aria-label="Pair direction" disabled><option value="horizontal">Horizontal</option><option value="vertical">Vertical</option></select></label>
      </div>
      <div class="panel v05-scene v07-scene">
        <div class="v05-model">
          <canvas id="obs-grid" width="580" height="580" role="img" aria-label="Periodic detector grid with observations, candidate, and a conflict"></canvas>
          <div class="v04-legend"><span><i style="background:#ffd093"></i>Candidate</span>
          <span><i style="background:#ae95df"></i>Observed</span><span><i id="obs-key" style="background:#72d1c2"></i>Example conflict</span></div>
        </div>
        <div class="v05-side">
          <div class="v06-presets" aria-label="Observation masks">${Object.entries(names).map(([id,name])=>`<button id="obs-${id}" type="button" aria-pressed="false" disabled>${name}</button>`).join("")}</div>
          <div id="obs-status" aria-live="polite">Loading the validated masks…</div>
          <button id="obs-edit" type="button" disabled>Remove one observation</button>
        </div>
      </div>
    </section>
    <details class="panel v04-method"><summary>What the mask certifies</summary>
      <p>If the endpoints are paired with other defects, the two destinations must be distinct. An observation covers a conflict when either destination is verified empty.</p>
      <math aria-label="minimum observed sites is the ceiling of budget plus one squared divided by two">
        <mi>N</mi><mo>(</mo><mi>B</mi><mo>)</mo><mo>=</mo><mo>⌈</mo><mfrac><msup><mrow><mo>(</mo><mi>B</mi><mo>+</mo><mn>1</mn><mo>)</mo></mrow><mn>2</mn></msup><mn>2</mn></mfrac><mo>⌉</mo>
      </math>
      <p>The formula applies to positive budgets below the code distance. At the all-syndrome exchange budget, one fewer site is needed because the row through the endpoints already wraps.</p>
      <a href="https://github.com/qntmspark/morphological-quantum-decoders/blob/main/research/v07/manuscript.tex">Read the manuscript source</a>
    </details>
    <p class="page-bottom"><a href="#locality">Replay winding witnesses</a></p>`;
  let active=true,mask="optimized",removed=null;
  const get=key=>root.querySelector("#obs-"+key);
  fetch("./data/v07_validation/masks.json").then(response=>{
    if(!response.ok)throw new Error("Could not load the verified masks.");
    return response.json();
  }).then(atlas=>{
    if(!active)return;
    const [distance,budget,x,y,vertical,edit]=["d","b","x","y","v","edit"].map(get);
    const options=(entries,selected)=>entries.map(([value,label])=>`<option value="${value}"${String(selected)===String(value)?" selected":""}>${label}</option>`).join("");
    distance.innerHTML=options(Object.keys(atlas).map(d=>[d,d]),13);
    function setDistance(){
      const d=Number(distance.value);
      const positions=Array.from({length:d},(_,i)=>[i,i]);
      x.innerHTML=y.innerHTML=options(positions,0);
      budget.innerHTML=options(Object.keys(atlas[d]).map(b=>[b,Number(b)===d?`${b} · all-syndrome exchange`:b]),(d-1)/2);
      reset();
    }
    function paint(){
      const d=Number(distance.value),b=Number(budget.value);
      const masks=atlas[d][b],all=masks[mask];
      const scene=observationCheck(d,b,all.filter(site=>site!==removed),Number(x.value),Number(y.value),vertical.value==="vertical");
      draw(get("grid"),d,scene);
      get("key").style.background=scene.uncovered?"#ff967d":"#72d1c2";
      const describe=site=>`(${coords(site,d).join(", ")})`;
      const pair=scene.example;
      get("status").innerHTML=`<p class="v07-verdict ${scene.uncovered?"uncovered":""}">${scene.uncovered?"Certificate fails":"Certificate verified"}</p>
        <dl class="v07-metrics"><div><dt>Observed sites</dt><dd>${scene.observed.size}</dd></div>
        <div><dt>Conflicts covered</dt><dd>${(scene.conflicts-scene.uncovered).toLocaleString("en-US")} / ${scene.conflicts.toLocaleString("en-US")}</dd></div>
        <div><dt>Candidate</dt><dd>${describe(scene.u)} → ${describe(scene.v)}</dd></div>
        <div><dt>Example conflict</dt><dd>${pair?`${describe(pair.a)}, ${describe(pair.b)} · cost ${pair.cost}`:"None at this budget"}</dd></div></dl>
        <p class="v05-detail">Mask sizes · ${Object.entries(names).map(([id,name])=>`${name} ${masks[id].length}`).join(" · ")}</p>`;
      for(const id of Object.keys(names))get(id).setAttribute("aria-pressed",String(id===mask));
      edit.textContent=removed===null?"Remove one observation":"Restore observation";
      edit.disabled=removed===null&&!scene.critical;
      edit.onclick=()=>{
        if(removed!==null)removed=null;
        else{
          const [xx,yy]=coords(scene.critical.site,d);
          const fromX=mod(xx-Number(x.value),d),fromY=mod(yy-Number(y.value),d);
          removed=vertical.value==="vertical"?fromY+d*fromX:fromX+d*fromY;
        }
        paint();
      };
    }
    function reset(){removed=null;paint();}
    distance.onchange=setDistance;
    for(const control of [budget,x,y,vertical])control.onchange=reset;
    for(const id of Object.keys(names)){
      const button=get(id);
      button.onclick=()=>{mask=id;reset();};
      button.disabled=false;
    }
    for(const control of [distance,budget,x,y,vertical])control.disabled=false;
    setDistance();
  }).catch(error=>{if(active)get("status").textContent=error.message;});
  return ()=>{active=false;};
}
