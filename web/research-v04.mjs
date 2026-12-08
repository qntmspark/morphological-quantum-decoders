/** Scientific views for the archived v0.4 experiments. */

const base="./data/";
const names={geometry:"Geometry",linear:"Linear field",nonlinear:"Nonlinear field",patch_posterior:"Exact patch posterior",
  generator_mwpm:"Generator MWPM",marginal_mwpm:"Marginal MWPM",uniform_mwpm:"Uniform MWPM"};
const palette={geometry:"#8bddd5",linear:"#c19af0",nonlinear:"#ffbd71",patch_posterior:"#fd879e"};
const cases={independent:"Independent X",pairs:"Paired faults",strings:"Three-edge strings",
  hotspot:"Spatial hotspot",stress:"High-noise strings"};
const percent=value=>(100*Number(value)).toFixed(1)+"%";
const axis=value=>value.toFixed(2);
const frame=(head,caption)=>`<section class="page-head"><h1>${head}</h1><p>${caption}</p></section>`;
async function asset(path,json=false) {
  const result=await fetch(base+path);
  if (!result.ok) throw new Error("Could not load the archived measurement.");
  return json?result.json():result.text();
}
function parseCSV(file) {
  const [keys,...rows]=file.trim().split(/\r?\n/).map(line=>line.split(","));
  return rows.map(row=>Object.fromEntries(keys.map((key,index)=>[key,row[index]])));
}
function total(rows,key) {return rows.reduce((sum,row)=>sum+Number(row[key]),0);}

function chart(sets,name,xname,yname,reference) {
  const ymax=reference?1:Math.max(.12,Math.ceil(Math.max(0,...Object.values(sets).flat().map(p=>p[1]))*20)/20);
  const X=x=>52+408*x,Y=y=>212-184*y/ymax;
  const ticks=[0,.25,.5,.75,1];
  const guides=ticks.map(t=>`
    <path d="M52 ${Y(t*ymax)}H460 M${X(t)} 28V212" fill="none" stroke="#3e3447" stroke-width=".8"/>
    <text x="45" y="${Y(t*ymax)+4}" text-anchor="end">${axis(t*ymax)}</text>
    <text x="${X(t)}" y="230" text-anchor="middle">${axis(t)}</text>`).join("");
  const series=Object.entries(sets).map(([method,points])=>{
    points.sort((a,b)=>a[0]-b[0]);
    return `<polyline fill="none" stroke="${palette[method]}" stroke-width="2.5" points="${points.map(([x,y])=>X(x)+","+Y(y)).join(" ")}"/>
      ${points.map(([x,y])=>`<circle cx="${X(x)}" cy="${Y(y)}" r="3" fill="${palette[method]}">
        <title>${names[method]} · ${axis(x)}, ${axis(y)}</title></circle>`).join("")}`;
  }).join("");
  return `<svg class="confidence-chart" viewBox="0 0 486 264" role="img" aria-label="${name}">
    ${guides}${reference?`<path d="M52 212L460 28" stroke="#84788b" stroke-dasharray="3 4"/>`:""}${series}
    <text x="254" y="255" text-anchor="middle">${xname}</text><text transform="translate(14 120) rotate(-90)" text-anchor="middle">${yname}</text>
  </svg>`;
}

export function confidenceView(root) {
  root.innerHTML=frame("Recovery confidence","Compare predicted edge accuracy with observed faults, then see what the same gate sends to the matching decoder.")+`
    <div class="v04-toolbar">
      <label class="control-label">Noise model<select id="conf-cell">${Object.entries(cases).map(([key,label])=>
        `<option value="${key}" ${key==="strings"?"selected":""}>${label}</option>`).join("")}</select></label>
      <label class="control-label">Commit probability<select id="conf-gate">${[.55,.70,.85,.93,.97,.99].map(x=>
        `<option value="${x}" ${x===.85?"selected":""}>${percent(x)}</option>`).join("")}</select></label>
      <a class="button" href="./data/v04_confidence/coverage.csv" download>Download risk and workload</a>
    </div>
    <div class="two-pane"><section class="panel"><h2>Reliability</h2><div id="conf-reliability"></div></section>
      <section class="panel"><h2>Risk versus coverage</h2><div id="conf-risk"></div></section></div>
    <div class="v04-legend">${Object.entries(palette).map(([key,color])=>`<span><i style="background:${color}"></i>${names[key]}</span>`).join("")}</div>
    <section class="panel"><h2>Outcomes at the selected gate</h2><div id="conf-outcomes" aria-live="polite">Loading the paired holdout…</div></section>
    <p class="page-bottom">Confidence estimates whether a proposed physical edge flipped. Matching still completes every deferred recovery.
    <a href="#pathways">Inspect the fields</a> · <a href="#streaming">Inspect causal windows</a> ·
    <a href="./data/v04_figures/confidence-and-streaming.svg" download>Download the research figure</a> ·
    <a href="./data/v04_beliefs/results.csv" download>Download path-margin and belief controls</a></p>`;
  let active=true;
  const q=s=>root.querySelector(s);
  Promise.all(["reliability","coverage","results"].map(name=>asset("v04_confidence/"+name+".csv").then(parseCSV))).then(([rel,risk,results])=>{
    if(!active)return;
    function render(){
      const cell=q("#conf-cell").value, threshold=Number(q("#conf-gate").value);
      const calibration={},curves={};
      for (const method of Object.keys(palette)) {
        const bins=rel.filter(r=>r.cell===cell&&r.method===method);
        const intervals=[...new Set(bins.map(row=>row.bin_low))];
        calibration[method]=intervals.map(k=>{
          const group=bins.filter(r=>r.bin_low===k),n=total(group,"count");
          const average=key=>group.reduce((sum,row)=>sum+Number(row[key])*Number(row.count),0)/n;
          return [average("mean_probability"),average("edge_frequency")];
        });
        const source=risk.filter(row=>row.cell===cell&&row.method===method);
        curves[method]=[...new Set(source.map(row=>row.threshold))].flatMap(gate=>{
          const grouped=source.filter(row=>row.threshold===gate),accepted=total(grouped,"accepted");
          return accepted ? [[accepted/total(grouped,"candidates"),total(grouped,"accepted_wrong_edges")/accepted]] : [];
        });
      }
      q("#conf-reliability").innerHTML=chart(calibration,"Calibration of predicted physical edge probability",
        "Mean predicted probability","Observed edge frequency",true);
      q("#conf-risk").innerHTML=chart(curves,"Incorrect accepted edges versus candidate coverage",
        "Candidate coverage","Incorrect accepted edges",false);
      const summary=results.filter(row=>row.cell===cell&&row.decoder==="generator_mwpm");
      const shots=total(summary,"shots"), baseline=total(summary,"logical_failures"), detectors=total(summary,"input_detectors");
      const rows=Object.keys(palette).map(key=>{
        const selected=risk.filter(r=>r.cell===cell&&r.method===key&&Number(r.threshold)===threshold);
        const accepted=total(selected,"accepted"),wrong=total(selected,"accepted_wrong_edges");
        const fields=[names[key],accepted.toLocaleString(),accepted?percent(wrong/accepted):"—",
          total(selected,"logical_failures").toLocaleString(),total(selected,"fallback_detectors").toLocaleString()];
        return `<tr>${fields.map((x,i)=>`<td class="${i?"num":""}">${x}</td>`).join("")}</tr>`;
      });
      q("#conf-outcomes").innerHTML=`<p>${shots.toLocaleString()} paired physical trials. Generator MWPM logged
        <strong>${baseline.toLocaleString()}</strong> logical failures using ${detectors.toLocaleString()} input detectors.</p>
        <div class="table-wrap"><table><thead><tr>${["Gate","Edges accepted","Edge risk","Logical failures","Detectors sent"]
          .map(x=>`<th scope="col">${x}</th>`).join("")}</tr></thead><tbody>${rows.join("")}</tbody></table></div>`;
    }
    q("#conf-cell").onchange=render;q("#conf-gate").onchange=render;render();
  }).catch(error=>{if(active)q("#conf-outcomes").textContent=error.message;});
  return ()=>{active=false;};
}

function surface(canvas,values,angle,syndrome) {
  const g=canvas.getContext("2d"),{width:w,height:h}=canvas;
  g.fillStyle="#151020";g.fillRect(0,0,w,h);
  const angleRad=angle*Math.PI/180;
  const p=(x,y)=>{
    const a=x/6-.5,b=y/6-.5;
    const u=a*Math.cos(angleRad)-b*Math.sin(angleRad),v=a*Math.sin(angleRad)+b*Math.cos(angleRad);
    return [w*.50+u*w*.62,h*.61+v*h*.48-values[y][x]*h*.91,v];
  };
  const polys=[];
  for(let y=0;y<6;y++)for(let x=0;x<6;x++){
    const poly=[p(x,y),p(x+1,y),p(x+1,y+1),p(x,y+1)];
    polys.push([poly,poly.reduce((a,b)=>a+b[2],0),(values[y][x]+values[y+1][x+1])/2]);
  }
  polys.sort((a,b)=>a[1]-b[1]);
  for(const [poly,,value] of polys){
    g.beginPath();poly.forEach(([x,y],i)=>i?g.lineTo(x,y):g.moveTo(x,y));g.closePath();
    g.fillStyle=`hsl(${275-380*value} 66% ${23+123*value}%)`;
    g.strokeStyle="#1c1129";g.lineWidth=.7;g.fill();g.stroke();
  }
  syndrome.forEach((row,y)=>row.forEach((bit,x)=>{
    if(bit){const [u,v]=p(x,y);g.beginPath();g.arc(u,v,3.7,0,2*Math.PI);g.fillStyle="#ffd395";g.fill();}
  }));
}

export function pathwayView(root) {
  root.innerHTML=frame("Competing pathways","Replay two labeled excitations and an inhibitor on the same measured detector patch. These are held-separate calibration examples.")+`
    <div class="v04-toolbar wide-controls">
      <label class="control-label">Syndrome example<select id="path-example"></select></label>
      <label class="control-label">Field<select id="path-field"><option value="overlap">Source overlap</option><option value="first">First source</option>
        <option value="second">Second source</option><option value="inhibition">Inhibitor</option></select></label>
      <label class="control-label">Rotate surfaces<input id="path-rotate" type="range" min="0" max="360" value="27"></label>
    </div>
    <div class="two-pane"><section class="panel atlas-detail"><h2>Linear control</h2>
      <canvas id="path-linear" width="550" height="320" role="img" aria-label="Linear source field surface"></canvas></section>
      <section class="panel atlas-detail"><h2>Competitive nonlinear field</h2>
      <canvas id="path-nonlinear" width="550" height="320" role="img" aria-label="Nonlinear source field surface"></canvas></section></div>
    <div class="v04-toolbar snapshot-tools">
      <button id="path-play" type="button" disabled>Play fields</button>
      <label class="control-label">Simulation step<input id="path-time" type="range" min="0" value="4" max="4"></label>
      <span id="path-status" aria-live="polite"></span>
    </div>
    <details class="panel v04-method"><summary>Model equations and parameters</summary>
      <p>Both controls share a four-neighbor stencil and take 12 Euler steps of 0.20 in a seven-by-seven detector patch. Concentrations are clipped to [0, 1].</p>
      <p>The nonlinear reaction on the first activator is
      <math aria-label="2.4 a times 1 minus a times a minus 0.28, minus 1.70 a b, minus 1.4 a h">
        <mn>2.4</mn><mi>a</mi><mo>(</mo><mn>1</mn><mo>−</mo><mi>a</mi><mo>)</mo>
        <mo>(</mo><mi>a</mi><mo>−</mo><mn>0.28</mn><mo>)</mo><mo>−</mo><mn>1.70</mn><mi>a</mi><mi>b</mi>
        <mo>−</mo><mn>1.4</mn><mi>a</mi><mi>h</mi></math>.
      Here <i>b</i> is the second activator and <i>h</i> is the inhibitor driven by other observed defects.</p>
    </details>
    <p class="page-bottom">Amber points identify measured defects. <a href="./data/v04_atlas/results.csv" download>Download resolution and initialization checks</a> ·
    <a href="./data/v04_figures/tagged-overlap.svg" download>Download tagged overlap surfaces</a>.</p>`;
  let active=true,timer;
  const q=s=>root.querySelector(s);
  asset("v04_confidence/examples.json",true).then(({examples})=>{
    if(!active)return;
    q("#path-example").innerHTML=examples.map((x,i)=>`<option value="${i}">Patch ${i+1}</option>`).join("");
    const paint=()=>{
      const example=examples[Number(q("#path-example").value)],t=Number(q("#path-time").value);
      const field=q("#path-field").value;
      for(const name of ["linear","nonlinear"]){
        const [a,b,h]=example.fields[name][t];
        const chosen={first:a,second:b,inhibition:h,overlap:a.map((row,y)=>row.map((x,c)=>x*b[y][c]))};
        surface(q("#path-"+name),chosen[field],Number(q("#path-rotate").value),example.syndrome);
      }
      q("#path-status").textContent=`Step ${example.ticks[t]} · final linear score ${percent(example.scores.linear)} · final nonlinear score ${percent(example.scores.nonlinear)}`;
    };
    const button=q("#path-play");
    button.onclick=()=>{
      if(timer){clearInterval(timer);timer=undefined;button.textContent="Play fields";return;}
      button.textContent="Pause fields";
      timer=setInterval(()=>{const slide=q("#path-time");slide.value=(Number(slide.value)+1)%5;paint();},440);
    };
    for(const id of ["#path-example","#path-field","#path-rotate","#path-time"])q(id).oninput=paint;
    paint();
    button.disabled=false;
  }).catch(error=>{if(active)q("#path-status").textContent=error.message;});
  return ()=>{active=false;clearInterval(timer);};
}

function stack(canvas,d,events,rates,now,lag,angle,commit) {
  const g=canvas.getContext("2d"),{width:w,height:h}=canvas;
  g.fillStyle="#151020";g.fillRect(0,0,w,h);
  const first=Math.max(0,now-lag),theta=angle*Math.PI/180;
  const proj=(x,y,t)=>{
    const a=x/(d-1)-.5,b=y/(d-1)-.5;
    return [w*.5+(a*Math.cos(theta)-b*Math.sin(theta))*w*.58,
      h*.72+(a*Math.sin(theta)+b*Math.cos(theta))*h*.44-(t-first)*h*.15];
  };
  const point=(site,t)=>proj(site%d,Math.floor(site/d),t);
  for(let t=first;t<=now;t++){
    const edges=[[0,0],[d-1,0],[d-1,d-1],[0,d-1]];
    g.beginPath();edges.forEach(([x,y],i)=>i?g.lineTo(...proj(x,y,t)):g.moveTo(...proj(x,y,t)));g.closePath();
    g.strokeStyle=t===first?"#d49b6d":"#655176";g.lineWidth=1.2;g.stroke();
    const eventsAt=new Set(events[t]),rate=rates[t];
    for(let i=0;i<d*d;i++){
      const [x,y]=point(i,t),defect=eventsAt.has(i);
      g.fillStyle=defect?"#ffcd86":`rgba(149,105,201,${rate?Math.min(.83,.16+6*rate[i]):.18})`;
      g.beginPath();g.arc(x,y,defect?4.6:2.25,0,Math.PI*2);g.fill();
    }
  }
  if(commit){
    g.strokeStyle="#8bddd5";g.lineWidth=2.5;
    for(const edge of commit.spatial){
      const i=edge%(d*d),x=i%d,y=Math.floor(i/d);
      const horizontal=edge<d*d,t=commit.time;
      const segments=horizontal&&x===d-1?[[x,y,x+.32,y],[0,y,-.32,y]]:
        !horizontal&&y===d-1?[[x,y,x,y+.32],[x,0,x,-.32]]:
        [[x,y,x+Number(horizontal),y+Number(!horizontal)]];
      for(const [ax,ay,bx,by] of segments){
        g.beginPath();g.moveTo(...proj(ax,ay,t));g.lineTo(...proj(bx,by,t));g.stroke();
      }
    }
  }
}

export function streamingView(root){
  root.innerHTML=frame("Causal spacetime","Inspect detector slices as they arrive, and follow the commitments the rolling decoder made with that information.")+`
    <div class="v04-toolbar wide-controls"><label class="control-label">Decision delay<select id="stream-lag">
      <option value="1">One round</option><option value="3" selected>Three rounds</option></select></label>
      <label class="control-label">Acquisition step<input id="stream-time" type="range" min="0" max="16" value="6"></label>
      <label class="control-label">Rotate spacetime<input id="stream-angle" type="range" min="0" max="360" value="31"></label>
      <button type="button" id="stream-play" disabled>Play acquisition</button></div>
    <div class="two-pane stream-pane"><section class="panel atlas-detail"><h2>Observed detector window</h2>
      <canvas id="stream-canvas" width="650" height="365" role="img" aria-label="Rolling detector window with observed defects and committed edges"></canvas></section>
      <section class="panel"><h2>At this arrival</h2><div id="stream-status" aria-live="polite">Loading the stream…</div>
      <p class="page-bottom">Amber points mark observed defects. Teal lines show committed spatial edges. Faint violet dots encode the simulation’s marginal rates, which this online decoder does not receive.</p></section></div>
    <p class="page-bottom"><a href="./data/v04_stream/stream.json" download>Download the causal trace</a> ·
      <a href="./data/v04_stream/results.csv" download>Download the stream and circuit comparisons</a> ·
      <a href="./data/v04_figures/moving-hotspot.svg" download>Download the spacetime figure</a></p>`;
  let active=true,timer;
  const q=s=>root.querySelector(s);
  asset("v04_stream/stream.json",true).then(data=>{
    if(!active)return;
    const slider=q("#stream-time"),button=q("#stream-play");
    slider.max=data.rounds;
    function paint(){
      const now=Number(slider.value),lag=Number(q("#stream-lag").value);
      const record=data["lag"+lag],commit=record.commits.find(x=>x.arrival===now);
      stack(q("#stream-canvas"),data.distance,data.detectors,data.marginals,now,lag,Number(q("#stream-angle").value),commit);
      const metrics=[["Arrival",now===data.rounds?"Perfect terminal readout":String(now)],
        ["Visible window",Math.max(0,now-lag)+"–"+now],["Raw detector events",data.detectors[now].length],
        ["Committed row",commit?commit.time:"—"],["Committed spatial edges",commit?commit.spatial.length:"—"],
        ["Forward flips",commit?commit.forward.length:"—"]];
      if(now===data.rounds)metrics.push(["Final logical prediction",record.terminal_prediction.length?
        record.terminal_prediction.map(id=>"L"+id).join(", "):"Neither observable flips"]);
      q("#stream-status").innerHTML=metrics.map(([label,value])=>`<div class="metric"><span>${label}</span><b>${value}</b></div>`).join("");
    }
    button.onclick=()=>{
      if(timer){clearInterval(timer);timer=undefined;button.textContent="Play acquisition";return;}
      button.textContent="Pause acquisition";
      timer=setInterval(()=>{slider.value=(Number(slider.value)+1)%(data.rounds+1);paint();},570);
    };
    for(const id of ["#stream-lag","#stream-time","#stream-angle"])q(id).oninput=paint;
    paint();
    button.disabled=false;
  }).catch(error=>{if(active)q("#stream-status").textContent=error.message;});
  return ()=>{active=false;clearInterval(timer);};
}
