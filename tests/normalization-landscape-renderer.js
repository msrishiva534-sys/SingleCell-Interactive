// From the project root run node tests/normalization-landscape-renderer.js.
// The same functions used in the browser, without starting a Shiny session.
const fs = require("node:fs");
const vm = require("node:vm");
const fail = [];
const check = (ok, message) => { if (!ok) fail.push(message); };
const source = fs.readFileSync("www/normalization-landscape.js","utf8");
const cutoff = source.indexOf("  function mount(");
if (cutoff < 0) throw Error("No renderer");
const context = {window:{devicePixelRatio:1}};
vm.runInNewContext(source.slice(0,cutoff) + "\nObject.assign(window,{draw,surfaces,islands,assignedPercent});})();",context);
const {draw,surfaces,islands,assignedPercent} = context.window;
const definition = (z,move="mapMovement",fraction=.25) => {
  const orders={both:{cells:Array(8).fill(10),genes:Array(8).fill(20),
    raw:z,fit:{mapMovement:z,movement:z},values:{Terrain:z}}};
  return surfaces({b:8,orders},"both","Terrain",false,true,true,fraction,move);
};
check(assignedPercent(0,0)===null,"no fitted mass must give an undefined fraction");
check(assignedPercent(0,7)===0 && assignedPercent(7,7)===100,"empty or full assignment");
check(assignedPercent(3,8)===37.5 && assignedPercent(0.0025,0.01)===25,"wrong denominator for assigned counts");
check(assignedPercent(1+1e-15,1)===100,"roundoff turns into an impossible percentage");
const zero = Array(64).fill(0);
const pair = [...zero];
pair[0]=.2;
pair[63]=.1;
const silent = definition(zero)[0].level;
const two = definition(pair)[0].level;
check(silent.above===0 && silent.groups===0,"unchanged estimates counted as an island");
check(two.above===2 && two.groups===2,"zero movements made two peaks into one island");
check(definition(Array(64).fill(1e-15))[0].level.groups===0,"roundoff counted as an island");
check(definition(Array(64).fill(1e-16))[0].heights.every(v=>v===0),"roundoff enlarged into a surface");
check(islands(zero,8,.25).above===64,"raw count ties must stay tied");
check(islands(Array.from({length:25},(_,k)=>k),5,.28).above===7,"percent rounding changed a cutoff");
const tiles = Array.from({length:64},(_,k)=>Math.floor(k/8));
function renderer(settings) {
  let path = [];
  const arrows=[];
  const mock = new Proxy({
    beginPath(){ path=[]; },moveTo(x,y){path=[[x,y]];},lineTo(x,y){path.push([x,y]);},
    stroke(){if(this.lineWidth===1.35) arrows.push(path);}
  },{get:(target,k)=>target[k] ?? (()=>{})});
  const canvas={style:{},clientWidth:600,getContext:()=>mock};
  const hits=draw(canvas,definition(tiles),{b:8,pin:0,pair:false,lines:false,vectors:true,
             angle:0,linear:true,flat:false,slice:false,...settings});
  return {arrows,hits};
}
// The second cell row is one original unit higher, and projects above the first.
// An arrow on this ramp must point toward the higher row.
for(const angle of [0,.31,-.3]) for(const linear of [true,false]) {
  const {arrows,hits}=renderer({angle,linear});
  check(arrows.length>10,"no slope arrows on the ramp");
  const points=hits.slice().sort((a,b)=>a.k-b.k);
  for(const [a,b] of arrows){
    const mid=[(a[0]+b[0])/2,(a[1]+b[1])/2];
    const nearest=points.reduce((p,q)=>Math.hypot(mid[0]-p.p[0],mid[1]-p.p[1])<
                                      Math.hypot(mid[0]-q.p[0],mid[1]-q.p[1])?p:q);
    const k=nearest.k;
    if(k<8||k>=56||!linear)continue;
    const d=points[k+8].p.map((x,j)=>x-points[k].p[j]);
    const v=b.map((x,j)=>x-a[j]);
    if(v[0]*d[0]+v[1]*d[1]<=0 || Math.abs(v[0]*d[1]-v[1]*d[0])>1e-5){
      fail.push("3D arrow detached at angle "+angle+" directed "+v[1].toFixed(3)+" px vertically, higher row "+d[1].toFixed(3)+" px");break;
    }
  }
}
const flat=renderer({flat:true});
check(flat.arrows.length>0&&flat.arrows.every(([a,b])=>b[1]>a[1]),"top view uses the wrong row direction");
if(fail.length)throw Error(fail.join("\n"));
console.log("PASS count assignments, 3D and flat slopes, empty movement maps, threshold ties and separated peaks");
