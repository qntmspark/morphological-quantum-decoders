/** Geometry shared by the ambiguity laboratory panels. */
const tau=2*Math.PI;
const amber="#ffd192", coral="#ff9177", violet="#c2a2ee", teal="#88ddd0";
function line(g, points,stroke,width=1) {
  g.strokeStyle=stroke;g.lineWidth=width;g.beginPath();
  points.forEach(([x,y],i)=>i?g.lineTo(x,y):g.moveTo(x,y));g.stroke();
}
function dot(g,x,y,color,radius) {
  g.fillStyle=color;g.beginPath();g.arc(x,y,radius,0,tau);g.fill();
}

export function torus(canvas,witness,index,show,rotation){
  const g=canvas.getContext("2d"),{width:w,height:h}=canvas;
  g.clearRect(0,0,w,h);g.fillStyle="#171222";g.fillRect(0,0,w,h);
  const d=witness.distance, turn=rotation*Math.PI/180, tilt=.85;
  function point(x,y) {
    const u=tau*x/d+turn, v=tau*y/d, r=2.05+.72*Math.cos(v);
    const planeX=r*Math.cos(u),planeY=r*Math.sin(u),alt=.72*Math.sin(v);
    return [w*.50+planeX*w*.140,h*.49+(planeY*Math.cos(tilt)-alt*Math.sin(tilt))*w*.140,
      planeY*Math.sin(tilt)+alt*Math.cos(tilt)];
  }
  const selected=witness.cases[index], mask=new Set(witness.visible);
  const marks=new Set(witness.marked_edges??[witness.marked_edge]);
  const fault=new Set(selected.fault), counter=new Set(selected.forced);
  const segments=[];
  for(let y=0;y<d;y++)for(let x=0;x<d;x++){
    const i=y*d+x;
    for(const axis of [0,1]){
      const points=Array.from({length:7},(_,t)=>point(x+(axis===0?t/6:0),y+(axis===1?t/6:0)));
      const edge=axis*d*d+i;
      const marked=marks.has(edge);
      const local=mask.has(i)&&mask.has(axis===0?y*d+(x+1)%d:((y+1)%d)*d+x);
      let stroke=local?"#725783":"#40324d", width=local?2:1;
      if(show&&counter.has(edge)){stroke=violet;width=3.1;}
      if(show&&fault.has(edge)){stroke=coral;width=4.5;}
      if(marked){stroke=amber;width=5.4;}
      segments.push({points,z:points[3][2],stroke,width,priority:marked?2:show&&fault.has(edge)?1:0});
    }
  }
  segments.sort((a,b)=>a.priority-b.priority||a.z-b.z).forEach(s=>line(g,s.points,s.stroke,s.width));
  for(let i=0;i<d*d;i++){
    if(!mask.has(i))continue;
    const [x,y]=point(i%d,Math.floor(i/d));dot(g,x,y,"#caa4db",1.65);
  }
  for(const i of (show?selected.syndrome:selected.observed)){
    const [x,y]=point(i%d,Math.floor(i/d));
    dot(g,x,y,"#211126",11);dot(g,x,y,mask.has(i)?amber:coral,7);
  }
}

export function planar(canvas,example,mode){
  const g=canvas.getContext("2d"),{width:w,height:h}=canvas,d=example.distance;
  g.clearRect(0,0,w,h);g.fillStyle="#171222";g.fillRect(0,0,w,h);
  const left=.11*w,right=.89*w,top=.22*h,bottom=.80*h;
  const vertex=i=>[left+(right-left)*(i%(d-1)+1)/d,top+(bottom-top)*Math.floor(i/(d-1))/(d-1)];
  line(g,[[left,top-28],[left,bottom+18]],"#a77b9b",3);
  line(g,[[right,top-28],[right,bottom+18]],"#a77b9b",3);
  const support=new Map();
  example.supports.forEach((part,k)=>{if(mode==="both"||String(k)===mode)part.forEach(i=>support.set(i,k));});
  example.edges.forEach(([a,b],edge)=>{
    const positions=[a,b].map((v,k)=>v>=0?vertex(v):[k===0?left:right,vertex(k===0?b:a)[1]]);
    line(g,positions,support.has(edge)?[amber,coral][support.get(edge)]:"#4c3d5b",support.has(edge)?6:1.5);
  });
  for(let i=0;i<d*(d-1);i++){
    const [x,y]=vertex(i);dot(g,x,y,"#ac8cc5",4);
  }
}

export function spacetime(canvas,trace,index,show,step){
  const g=canvas.getContext("2d"),{width:w,height:h}=canvas,d=trace.distance;
  g.fillStyle="#171222";g.fillRect(0,0,w,h);
  const point=(x,y,t)=>[w*.49+(x-y)*w*.050,h*.53+(x+y-6)*h*.025+(1.4-t)*h*.16];
  const seen=new Set(trace.visible), record=trace.cases[index];
  for(let t=0;t<=step;t++){
    line(g,[point(0,0,t),point(d-1,0,t),point(d-1,d-1,t),point(0,d-1,t),point(0,0,t)],"#62506e",1.8);
    for(let i=0;i<d*d;i++){
      const [x,y]=point(i%d,Math.floor(i/d),t);
      dot(g,x,y,seen.has(i)?"#9d7bb9":"#41344e",seen.has(i)?3:1.8);
    }
  }
  for(const event of (show?[...record.observed,...record.exterior]:record.observed)){
    const t=Math.floor(event/(d*d)),i=event%(d*d);
    if(t>step)continue;
    const [x,y]=point(i%d,Math.floor(i/d),t);dot(g,x,y,seen.has(i)?amber:coral,8);
  }
}

export const methodColors={geometry:teal,linear:violet,nonlinear:coral,belief:amber};

export function riskChart(curves){
  const points=Object.values(curves).flat();
  const ymax=Math.max(.01,...points.map(p=>p.y)), ymin=Math.min(-.004,...points.map(p=>p.y));
  const xx=x=>64+474*x,yy=y=>178-144*(y-ymin)/(ymax-ymin);
  const labels=[0,.25,.5,.75,1].map(x=>`<text x="${xx(x)}" y="198" text-anchor="middle">${x*100}%</text>`).join("");
  const guides=Array.from({length:5},(_,i)=>{
    const y=ymin+(ymax-ymin)*i/4;
    return `<path d="M64 ${yy(y)}H538" stroke="#4b3a54"/><text x="57" y="${yy(y)+4}" text-anchor="end">${(y*100).toFixed(1)}</text>`;
  }).join("");
  const paths=Object.entries(curves).map(([name,steps])=>{
    const dots=steps.map(({x,y})=>[xx(x),yy(y)]);
    return `<polyline fill="none" stroke="${methodColors[name]}" stroke-width="2.6" points="${dots.join(" ")}"/>`+
      dots.map(([x,y])=>`<circle cx="${x}" cy="${y}" r="3" fill="${methodColors[name]}"/>`).join("");
  }).join("");
  return `<svg class="v05-chart" role="img" aria-label="Candidate coverage and excess logical errors per shot" viewBox="0 0 565 230">
    ${guides}${labels}<path d="M64 ${yy(0)}H538" stroke="#aaa0b1" stroke-dasharray="4 5"/>${paths}
    <text x="306" y="223" text-anchor="middle">Candidate coverage</text>
    <text transform="translate(15 107) rotate(-90)" text-anchor="middle">Excess risk (pp)</text></svg>`;
}
