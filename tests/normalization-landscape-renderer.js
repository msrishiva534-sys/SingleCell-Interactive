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
vm.runInNewContext(source.slice(0,cutoff) + "\nObject.assign(window,{draw,surfaces,islands,assignedPercent,countGaps});})();",context);
const {draw,surfaces,islands,assignedPercent,countGaps} = context.window;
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
// Two nearly identical count surfaces must be readable independently without
// inventing a biological change. Compare against an identical reference and
// against the projection of a zero plane using the same viewing window.
function compareShapes(fitted, width, angle, linear, stacked=true, raw=tiles,mode="Terrain") {
  const context = new Proxy({}, {get:(obj,k)=>obj[k] ?? (()=>{})});
  const canvas = {style:{},clientWidth:width,getContext:()=>context};
  const m={cells:Array(8).fill(12),genes:Array(8).fill(25),raw,
           values:{[mode]:fitted}};
  const layers=surfaces({b:8,orders:{both:m}},"both",mode,false,true,true,.25,"");
  const opts={b:8,angle,linear,stacked,lift:typeof stacked==="number" ? stacked : undefined,flat:false,pin:31,lines:true,slice:true,vectors:false,pair:false};
  const hits=draw(canvas,layers,opts);
  const pts=offset=>hits.slice(offset,offset+64).sort((p,q)=>p.k-q.k).map(v=>v.p);
  return {raw:pts(0),fit:pts(64),height:canvas.height,layers};
}
const tolerance=1e-7;
for(const [width,angle,linear] of [[318,-.91,true],[470,0,false],[720,.54,false],[930,.91,true]]) {
  const same=compareShapes(tiles,width,angle,linear);
  const overlay=compareShapes(tiles,width,angle,linear,false);
  const test=compareShapes(tiles.map(x=>x*.993),width,angle,linear);
  const base=compareShapes(zero,width,angle,linear);
  const sep=same.raw[0][1]-same.fit[0][1];
  check(sep>150 && Math.max(...same.fit.map(v=>v[1]))+24<Math.min(...same.raw.map(v=>v[1])),
        "raw hides the stencil at "+width+"px");
  // Moving apart is a display offset. Every matching raw and fitted height
  // must keep identical x and one common y offset even between the buttons.
  let last=0;
  for (const lift of [.01,.24,.50,.84,.99]) {
    const view=compareShapes(tiles,width,angle,linear,lift);
    const shift=view.raw[0][1]-view.fit[0][1];
    check(shift>last&&shift<sep,"separation slider moved backwards");
    check(view.height>=overlay.height&&view.height<=same.height,"separation height");
    check(view.raw.every((v,k)=>Math.abs(v[1]-view.fit[k][1]-shift)<tolerance &&
      Math.abs(v[0]-view.fit[k][0])<tolerance),"shape changed at partial separation");
    last=shift;
  }
  const f=x=>linear?x:Math.log1p(8*x);
  const close=(a,b)=>Math.abs(a-b)<tolerance;
  for(let k=0;k<64;k++) {
    const a=same.raw[k], b=same.fit[k], r=test.raw[k], t=test.fit[k];
    check(close(a[0],b[0])&&close(a[1]-b[1],sep),"identical manifolds changed shape");
    check(close(overlay.raw[k][0],overlay.fit[k][0])&&close(overlay.raw[k][1],overlay.fit[k][1]),"overlay moved identical peaks");
    check(close(a[1],r[1])&&close(a[0],r[0])&&close(t[0],r[0]),"horizontal registration or raw scale changed");
    const floor=base.fit[k][1], scale=(floor-b[1])/(f(tiles[k])||1);
    check(close(floor-t[1],scale*f(tiles[k]*.993)),"independently rescaled the fitted surface");
    check(Math.min(r[1],t[1])>=16 && Math.max(r[1],t[1])<=test.height-35,"clipped stack");
  }
  check(JSON.stringify(same.layers.map(v=>v.level))===JSON.stringify(overlay.layers.map(v=>v.level)),
        "surface layout changed a contour threshold");
}
// Use a signed local difference on the original count ruler.
const gapData={cells:[3,4,1],raw:[5,3,4,7,1,2,2,7,9],
  values:{Terrain:[5,4,1,6,1,3,1,6,10],GeneFit:[6,3,1,6,4,3,1,5,9]}};
check(JSON.stringify(countGaps(gapData,3,1,"Terrain"))==="[1,0,-1]","signed count differences");
check(JSON.stringify(countGaps(gapData,3,1,"GeneFit"))==="[0,3,-2]","gene-only count differences");
if(fail.length)throw Error(fail.join("\n"));
console.log("PASS count assignments, 3D and flat slopes, empty movement maps, threshold ties and separated peaks");
