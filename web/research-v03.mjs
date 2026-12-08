const view= (head,sub) => `<section class="page-head"><h1>${head}</h1><p>${sub}</p></section>`;
const read=async path=>{
  const response=await fetch("./data/"+path);
  if (!response.ok) throw new Error("Could not load the archived experiment.");
  return response.json();
};
const palette=["#ffbf73","#aa80fa","#ff8a85","#8bddd5","#e6ccd6","#9a8bee"];
export const tagColor=source=>palette[source%palette.length];

export function drawTagVolume(canvas,graph,frames,angle,maxTick) {
  const ctx=canvas.getContext("2d"), {width,height}=canvas;
  ctx.fillStyle="#130f1d";ctx.fillRect(0,0,width,height);
  const angleRad=angle*Math.PI/180;
  const transform=(x,y,t)=>{
    const u=x/(graph.d-1)-0.5,v=y/(graph.d-1)-0.5;
    return [width*.5+(u*Math.cos(angleRad)-v*Math.sin(angleRad))*width*.52,
      height*.71+(u*Math.sin(angleRad)+v*Math.cos(angleRad))*height*.33-t*height*.145];
  };
  const box=[[0,0],[graph.d-1,0],[graph.d-1,graph.d-1],[0,graph.d-1]];
  for (let t=0;t<=maxTick;t++) {
    const trace=frames.find(frame=>frame.wave?.tick===t);
    ctx.beginPath();
    box.forEach(([x,y],i)=>{
      const [u,v]=transform(x,y,t);
      if (i) ctx.lineTo(u,v); else ctx.moveTo(u,v);
    });
    ctx.closePath();ctx.strokeStyle="#635071";ctx.stroke();
    if (!trace) continue;
    trace.wave.tags.forEach((tags,site)=>{
      const [x,y]=graph.points[site], [u,v]=transform(x,y,t);
      for (const tag of tags.filter(tag=>tag.tick===t)) {
        ctx.strokeStyle=tagColor(tag.origin)+"a8";ctx.lineWidth=1.4;
        for (const [from] of tag.predecessors) {
          const [a,b]=graph.points[from];
          if (Math.abs(a-x)>1 || Math.abs(b-y)>1) continue;
          const [j,k]=transform(a,b,t-1);
          ctx.beginPath();ctx.moveTo(j,k);ctx.lineTo(u,v);ctx.stroke();
        }
      }
      if (!tags.length) return;
      ctx.fillStyle=tags.length>1?"#fff0df":tagColor(tags[0].origin);
      ctx.beginPath();ctx.arc(u,v,tags.length>1?4.4:2.8,0,Math.PI*2);ctx.fill();
    });
  }
  ctx.fillStyle="#cabece";ctx.font="16px monospace";ctx.fillText("tick "+maxTick,20,32);
}

function torus(canvas,d,edges,angle) {
  const ctx=canvas.getContext("2d"),{width,height}=canvas;
  ctx.fillStyle="#130f1d";ctx.fillRect(0,0,width,height);
  const theta=angle*Math.PI/180;
  const project=(x,y)=>{
    const u=2*Math.PI*x/d+theta,v=2*Math.PI*y/d;
    const point=[(2+.73*Math.cos(v))*Math.cos(u),(2+.73*Math.cos(v))*Math.sin(u),.73*Math.sin(v)];
    return [width*.5+point[0]*width*.15,height*.5+(point[1]*.52-point[2]*.83)*height*.24,
      point[1]*.83+point[2]*.52];
  };
  const lines=[];
  const marked=new Set(edges);
  for (let axis=0;axis<2;axis++) {
    for (let y=0;y<d;y++) {
      for (let x=0;x<d;x++) {
        const edge=axis*d*d+y*d+x;
        for (let part=0;part<12;part++) {
          const dir=axis===0?[1,0]:[0,1];
          const a=project(x+dir[0]*part/12,y+dir[1]*part/12);
          const b=project(x+dir[0]*(part+1)/12,y+dir[1]*(part+1)/12);
          lines.push([a,b,marked.has(edge)]);
        }
      }
    }
  }
  lines.sort((a,b)=>a[0][2]-b[0][2]);
  for (const [a,b,active] of lines) {
    ctx.strokeStyle=active?"#ffc77c":"#7b608a85";
    ctx.lineWidth=active?4:1.25;
    ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();
  }
}

export function exactExplorer(root) {
  root.innerHTML=view("Exact failure explorer","All twenty distance-five failures of the original diffusion hybrid. Rotate the torus to follow the closed residual across the periodic seam.")+`
    <div class="two-pane"><section class="panel atlas-detail"><h2>Winding loop on the torus</h2>
      <canvas id="v03-torus" width="640" height="440" role="img" aria-label="Toric lattice and a highlighted closed residual"></canvas>
      <label class="control-label">Rotate torus<input id="v03-torus-rotate" type="range" min="0" max="360" value="28"></label></section>
    <section class="panel fields"><h2>Weight-two witness</h2><label>Archived case<select id="v03-case"></select></label>
      <div id="v03-case-metrics" aria-live="polite">Loading exact cases…</div>
      <a id="v03-replay" class="button primary" href="#laboratory">Replay certified recovery</a>
      <a class="button" href="./data/v03_exact/cases.json" download>Download all cases</a></section></div>`;
  let active=true;
  const query=selector=>root.querySelector(selector);
  read("v03_exact/cases.json").then(data=>{
    if (!active) return;
    const select=query("#v03-case"), angle=query("#v03-torus-rotate");
    select.innerHTML=data.failures.map((row,i)=>`<option value="${i}">Edges ${row.error.join(" and ")}</option>`).join("");
    function refresh() {
      const row=data.failures[Number(select.value)];
      const label=(key,value)=>`<div class="metric"><span>${key}</span><b>${value}</b></div>`;
      query("#v03-case-metrics").innerHTML=[
        ["Initial defects",row.syndrome.join(", ")],["First adjacent commitment",row.first_annihilation.join(", ")],
        ["Original recovery",row.v02.join(", ")],["Certified recovery",row.certified.join(", ")],
        ["Residual edge count",row.residual.length],["Odd winding",row.winding[0]===0?"Horizontal":"Vertical"],
      ].map(([k,v])=>label(k,v)).join("");
      query("#v03-replay").href="?failure="+select.value+"#laboratory";
      torus(query("#v03-torus"),data.distance,row.residual,Number(angle.value));
    }
    select.oninput=refresh;angle.oninput=refresh;refresh();
  }).catch(error=>{if(active)query("#v03-case-metrics").textContent=error.message;});
  return ()=>{active=false;};
}

function surface(canvas, values, marked, n, angle) {
  const ctx=canvas.getContext("2d"),{width,height}=canvas;
  ctx.fillStyle="#130f1d";ctx.fillRect(0,0,width,height);
  const coords=(x,y)=>{
    const u=x/(n-1)-.5,v=y/(n-1)-.5,theta=angle*Math.PI/180;
    const a=u*Math.cos(theta)-v*Math.sin(theta),b=u*Math.sin(theta)+v*Math.cos(theta);
    return [width*.5+a*width*.68,height*.60+b*height*.47-values[y*n+x]*height*.70,b];
  };
  const cells=[];
  for (let y=0;y<n-1;y++)
    for (let x=0;x<n-1;x++) {
      const corners=[coords(x,y),coords(x+1,y),coords(x+1,y+1),coords(x,y+1)];
      cells.push([corners,corners.reduce((v,p)=>v+p[2],0),values[y*n+x]]);
    }
  cells.sort((a,b)=>a[1]-b[1]);
  for (const [corners,,value] of cells) {
    ctx.beginPath();corners.forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));ctx.closePath();
    ctx.fillStyle=`hsl(${276-155*Math.max(0,value)} 55% ${23+89*Math.max(0,value)}%)`;
    ctx.strokeStyle="#130e21";ctx.lineWidth=.6;ctx.fill();ctx.stroke();
  }
  for (const site of marked) {
    const [x,y]=coords(site%n,Math.floor(site/n));
    ctx.beginPath();ctx.arc(x,y,3.8,0,Math.PI*2);ctx.fillStyle="#ffdf9d";ctx.fill();
  }
}

export function conditionalAtlas(root) {
  root.innerHTML=view("Syndrome-conditioned atlas","Compare two fields driven by the same initial detector defects. Both use the same stencil, recovery policy, and field budget.")+`
    <div class="section-actions"><label class="control-label">Matched settings<select id="v03-atlas-choice"></select></label>
      <label class="control-label">Rotate both surfaces<input id="v03-angle" type="range" min="0" max="360" value="27"></label>
      <a class="button" href="./data/v03_atlas/results.csv" download>Download paired metrics</a></div>
    <div class="two-pane"><section class="panel atlas-detail"><h2>Linear response</h2><canvas id="v03-linear" width="560" height="350" role="img" aria-label="Linear excitation surface"></canvas></section>
    <section class="panel atlas-detail"><h2>Nonlinear excitation</h2><canvas id="v03-nonlinear" width="560" height="350" role="img" aria-label="Nonlinear excitation surface"></canvas></section></div>
    <div class="panel example-summary" id="v03-atlas-data" aria-live="polite">Loading numerical fields…</div>
    <p class="page-bottom">Amber points are measured source defects. A route change can preserve the logical class when both candidates stay within the certified support.</p>`;
  let active=true;
  const query=selector=>root.querySelector(selector);
  read("v03_atlas/fields.json").then(data=>{
    if (!active) return;
    const select=query("#v03-atlas-choice"), rotation=query("#v03-angle");
    select.innerHTML=data.examples.map((c,i)=>`<option value="${i}">Source ${c.source.toFixed(2)} · ${c.steps} steps</option>`).join("");
    select.value="4";
    function paint() {
      const row=data.examples[Number(select.value)];
      for (const mode of ["linear","nonlinear"])
        surface(query("#v03-"+mode),row[mode],row.syndrome,data.distance,Number(rotation.value));
      query("#v03-atlas-data").textContent=`Exploratory trial ${row.shot_index+1} · ${row.syndrome.length} sources · linear commits ${row.linear_correction.length} edges · nonlinear commits ${row.nonlinear_correction.length} edges`;
    }
    select.oninput=paint;rotation.oninput=paint;paint();
  }).catch(error=>{if(active)query("#v03-atlas-data").textContent=error.message;});
  return ()=>{active=false;};
}

export function detectorExplorer(root) {
  root.innerHTML=view("Detector spacetime","A recorded Stim rotated-memory trajectory. The graph shown is the offline, graphlike decomposition used by the validated comparison.")+`
    <div class="two-pane"><section class="panel atlas-detail"><h2>Rotated surface-code memory</h2>
      <canvas id="dem-view" width="640" height="440" role="img" aria-label="Three-dimensional detector graph with local recovery and fallback edges"></canvas>
      <label class="control-label">Rotate spacetime<input id="dem-angle" type="range" min="0" max="360" value="24" disabled></label></section>
    <section class="panel fields"><h2>Detector events</h2><div id="dem-data" aria-live="polite">Loading the circuit case…</div>
      <button type="button" id="dem-fallback" aria-pressed="true" disabled>Fallback edges shown</button>
      <a class="button" href="./data/v03_detectors/circuit_case.json" download>Download the circuit case</a></section></div>
    <p class="page-bottom">Higher layers represent later recorded detector times. Boundary endpoints are drawn as short ticks.</p>`;
  let active=true;
  const query=selector=>root.querySelector(selector);
  read("v03_detectors/circuit_case.json").then(data=>{
    if (!active) return;
    const canvas=query("#dem-view"), ctx=canvas.getContext("2d"), {width,height}=canvas;
    const input=new Set(data.source), remaining=new Set(data.after_local);
    let fallback=true;
    function draw() {
      ctx.fillStyle="#130f1d";ctx.fillRect(0,0,width,height);
      const theta=Number(query("#dem-angle").value)*Math.PI/180;
      function map(i) {
        const [x,y,t]=data.detectors[i],u=x-5,v=y-5;
        return [width*.5+(u*Math.cos(theta)-v*Math.sin(theta))*width*.056,
          height*.73+(u*Math.sin(theta)+v*Math.cos(theta))*height*.025-t*height*.092];
      }
      function links(edges,color) {
        ctx.strokeStyle=color;ctx.lineWidth=2.5;
        for (const [u,v] of edges) {
          const a=map(u<0?v:u), b=u<0||v<0?[a[0]-15,a[1]-12]:map(v);
          ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b);ctx.stroke();
        }
      }
      for (const key of Object.keys(data.detectors)) {
        const i=Number(key),point=map(i);
        ctx.beginPath();ctx.arc(...point,input.has(i)?4.6:1.6,0,Math.PI*2);
        ctx.fillStyle=remaining.has(i)?"#ffc77c":input.has(i)?"#f99c92":"#6a5977";ctx.fill();
      }
      links(data.local_edges,"#83ded1");
      if (fallback) links(data.fallback_edges,"#bf96ff");
    }
    query("#dem-data").textContent=`Distance ${data.distance} · ${data.rounds} readout rounds · ${input.size} detectors · ${remaining.size} sent to matching`;
    query("#dem-angle").oninput=draw;
    query("#dem-fallback").onclick=()=>{
      fallback=!fallback;query("#dem-fallback").setAttribute("aria-pressed",String(fallback));
      query("#dem-fallback").textContent=fallback?"Fallback edges shown":"Fallback edges hidden";draw();
    };
    draw();
    query("#dem-angle").disabled=false;
    query("#dem-fallback").disabled=false;
  }).catch(error=>{if(active)query("#dem-data").textContent=error.message;});
  return ()=>{active=false;};
}
