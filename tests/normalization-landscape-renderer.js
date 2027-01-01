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
vm.runInNewContext(source.slice(0,cutoff) + "\nObject.assign(window,{draw,surfaces,islands,assignedPercent,countGaps,stencilLayers,stencilColor,stencilProjection,drawStencil,countArithmetic,blockRanges,asAverage});})();",context);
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
// Nonuniform group sizes require the full number of cell-gene pairs. Keep
// signed deviations on an independent, symmetric ruler even at mean zero.
const {stencilLayers,stencilColor}=context.window;
const blocks={genes:[1,3], cells:[1,2], raw:[0,1,2,5],
  values:{Log1k:[0,2,3,4],Pearson100:[-.2,0,-.05,.2]}};
const strip=stencilLayers({b:2,orders:{both:blocks}},"both",["Log1k","Pearson100"]);
const [raw,log,pearson]=strip.all;
const actual=stencilLayers({b:2,orders:{both:blocks}},"both",["Log1k","Pearson100"],true);
check(actual.all[0].heights===blocks.raw && actual.all[0].top===5 &&
  actual.all[1].top===4 && actual.all[1].mapMean===3,"actual average must preserve native units");
check(actual.all[2].heights.every((v,k)=>v===pearson.heights[k]) &&
  actual.limit===strip.limit,"averages changed Pearson residuals");
const {blockRanges,countArithmetic}=context.window;
check(blockRanges([1733,1733,1733,1733,1733,1733,1733,1732])[7]==="12,132–13,863",
  "last gene group slid into the preceding group");
check(blockRanges([2,1,2]).join("|")==="1–2|3|4–5","singleton group labeled incorrectly");
const testData={b:2,n:3,genes:4,measured:6,total:60};
const measured={...blocks,sums:{raw:[0,3,4,30],Log1k:[0,6,6,24],Pearson100:[-.2,0,-.1,1.2]},
  example:[0,1,2,5],cellPosition:[1,2],genePosition:[1,2,1,2],
  depth:[[10,10],[20,30]],detected:[0,3,2,6],single:[0,3,0,0],
  geneTotal:[6,31,6,31],above:[0,0,0,6],below:[1,0,2,0],
  positiveSum:{Pearson100:[0,0,0,1.2]},negativeSum:{Pearson100:[-.2,0,-.1,0]},
  zerosSum:{Pearson100:[-.2,0,0,0]},clipped:{Pearson100:[0,0,0,0]},
  onesSum:{Log1k:[0,6,0,0],Pearson100:[0,0,0,0]}};
const average=countArithmetic(testData,measured,3,"Log1k",true);
check(average.raw[0][1]==="30 counts ÷ 2 cells ≈ 15" && average.raw[1][1]==="15 ÷ 3 genes ≈ 5" &&
  average.sum==="0 + 0 + 30 = 30","counts per cell confused with average per gene");
check(average.example.includes("row 1, column 1") && average.example.includes("gene j = 2") &&
  average.steps[0][1]==="1,000 × 5 ÷ 20 ≈ 250","mixed displayed coordinates with local coordinates or used the wrong cell total");
const blank=countArithmetic(testData,measured,0,"Log1k");
check(blank.raw[3][1].endsWith("≈ 0×") && blank.steps[1][1]==="ln(1 + 0) ≈ 0" &&
  !/NaN|Infinity/.test(JSON.stringify(blank)),"empty tile arithmetic");
const residual=countArithmetic(testData,measured,0,"Pearson100");
check(residual.transformed.at(-1)[1]==="-0.2 residual units" && residual.parts[0][1]==="-0.2" &&
  !/NaN|Infinity/.test(JSON.stringify(residual)),
  "zero raw counts cannot be dropped from Pearson residuals");
const same=countArithmetic({...testData,total:147},{...measured,geneTotal:[3,31,3,31],
  depth:[[49,49],[49,49]],example:[1,1,1,1]},0,"Pearson100");
check(same.steps[3][1].endsWith("≈ 0"),"exact matching proportions created a spurious signed residual");
const doubled={...measured,raw:blocks.raw.map(x=>2*x)};
const doubledLayers=stencilLayers({b:2,orders:{both:doubled}},"both",["Log1k"]);
const doubledActual=stencilLayers({b:2,orders:{both:doubled}},"both",["Log1k"],true);
check(doubledLayers.all[0].heights.every((v,k)=>v===raw.heights[k]) &&
  doubledActual.all[0].heights.every((v,k)=>v===2*actual.all[0].heights[k]),
  "relative heights should ignore a uniform multiplication of the raw layer");
check(raw.scale===37/12 && log.scale===36/12, "wrong mean for unequal stencil blocks");
check(pearson.scale===1 && pearson.heights[0]===-.2 && strip.limit===.2,"signed residuals changed");
check(strip.high===5/raw.scale && log.heights[3]===4/3,"positive stencil rulers differ");
check(stencilColor(1,false,2,.2)==="rgb(83,188,170)","1× is not centered on layer mean");
check(stencilColor(0,true,1,0)==="rgb(249,247,241)","degenerate residual scale");
check(stencilColor(-.2,true,2,.2)!==stencilColor(.2,true,2,.2),"positive and negative residuals merged");
// Cameras at right angles used to hide one of the axis titles. Every panel
// needs all three, with heights comparable independently of the rotation.
const {stencilProjection,drawStencil}=context.window;
for (const width of [120,151,210,260]) for (const angle of [-180,-90,-35,0,45,90,133,180]) {
  const h=Math.max(170,Math.round(width*1.1));
  const normal=stencilProjection(width,h,8,angle,13,0.2,false).project;
  const signed=stencilProjection(width,h,8,angle,13,0.2,true).project;
  for (const j of [0,7]) for(const i of [0,7]) {
    const [x,bottom]=normal(j,i,0);
    const top=normal(j,i,13)[1];
    check(x>6 && x<width-6 && top>15 && bottom<h-20,"stencil projection can leave its panel");
    check(Math.abs(signed(j,i,0)[1]-(bottom+top)/2)<1e-8,"residual zero is off center");
    check(Math.abs((bottom-normal(j,i,1)[1])*13-(bottom-top))<1e-8,"height ruler is not linear");
  }
  let signedPoints;
  for(const layer of [raw,pearson,...actual.all]){
    const labels=[];
    const mock=new Proxy({fillText(t){labels.push(t);}}, {get:(t,k)=>t[k]??(()=>{})});
    const canvas={clientWidth:width,clientHeight:h,getContext:()=>mock};
    const points=drawStencil(canvas,layer,2,layer.top,strip.limit,angle,0);
    if (layer===pearson) signedPoints=points;
    if (layer===actual.all[2]) check(JSON.stringify(points)===JSON.stringify(signedPoints),
      "Pearson projection moved when changing height units");
    check(points.length===4 && points.every(p=>p.every(Number.isFinite)),"missing or invalid hit target");
    const zLabel=layer.residual ? "Z · Mean residual" : layer.actualUnit==="counts" ?
      "Z · Mean count" : layer.actualUnit==="log" ? "Z · Mean log value" : "Z · Height";
    for(const prefix of ["X · Gene","Y · Cell",zLabel])
      check(labels.some(t=>t.startsWith(prefix)),"missing "+prefix+" at "+angle+" degrees");
    check(labels.includes("0"),"missing zero tick");
  }
}
if(fail.length)throw Error(fail.join("\n"));
console.log("PASS labeled stencil axes and linear or signed rulers at four widths and eight camera angles");
console.log("PASS native and relative scales, signed residuals, unequal blocks, entry coordinates and zero counts");
console.log("PASS count assignments, 3D and flat slopes, empty movement maps, threshold ties and separated peaks");
