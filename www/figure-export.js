/* Save the plot already drawn in this browser. No upload, R rerun or external service.
   Keep the action outside the drawing so it never covers a gene, legend or brush. */
(function () {
  "use strict";
  const figures = ".shiny-plot-output[id],.plotly.html-widget[id],.tw-graph canvas,.p1-software canvas,.p1-triangle svg,.pca-graph svg";
  const captions = {
    um_map:"UMAP",um_pca:"PCA",p1_scene:"PCA scores",p1_triangle:"PCA reconstruction",
    hb_before:"UMAP · original neighbors",hb_after:"UMAP · Harmony neighbors",
    cl_map:"Leiden groups",ct_map_a:"Cell typing A",ct_map_b:"Cell typing B",tw_view:"Two-gene PCA",
    md_freq:"Observed and expected counts",md_resid:"Residual by depth",q_depth:"RNA depth",
    cs_plot:"Cell screen",am_plot:"Ambient RNA",de_plot:"Differential expression"
  };
  function source(url) {
    return new Promise((resolve,reject)=>{
      const img = new Image();
      img.onload = ()=>resolve(img);
      img.onerror = ()=>reject(new Error("Image could not be drawn"));
      img.src = url;
    });
  }
  // These local teaching diagrams use inherited styles. Copy the visible styles
  // into a detached SVG so that labels keep their size and colour in the PNG.
  async function diagram(svg) {
    const copy = svg.cloneNode(true);
    const nodes = [svg,...svg.querySelectorAll("*")];
    [copy,...copy.querySelectorAll("*")].forEach((node,i)=>{
      const style = getComputedStyle(nodes[i]);
      for (const name of ["fill","stroke","stroke-width","stroke-dasharray","opacity","font-size","font-family","font-weight","text-anchor"])
        node.style.setProperty(name,style.getPropertyValue(name));
    });
    const r = svg.getBoundingClientRect();
    copy.setAttribute("width",Math.round(3*r.width));
    copy.setAttribute("height",Math.round(3*r.height));
    if (!copy.hasAttribute("viewBox")) copy.setAttribute("viewBox","0 0 "+r.width+" "+r.height);
    return source("data:image/svg+xml;charset=utf-8,"+encodeURIComponent(new XMLSerializer().serializeToString(copy)));
  }
  function describe(el,key) {
    let title = captions[key] || "";
    if (key==="ct_map_a" || key==="ct_map_b")
      title = document.getElementById(el.id.replace("_map_","_")+"_title")?.textContent || title;
    const meta = el.layout?.meta?.plColour;
    const triangle = el.closest(".p1-triangle");
    if (triangle) title = triangle.innerText.trim().replace(/\s*\n+\s*/g," · ");
    return {title,meta};
  }
  function writePNG(img,description) {
    // Use actual image pixels for R plots and the current camera for Plotly/canvas.
    const w = img.naturalWidth || img.width, h = img.naturalHeight || img.height;
    if (!w || !h || w*h>32000000) throw new Error("Unsupported image dimensions");
    const canvas = document.createElement("canvas"), ctx = canvas.getContext("2d");
    const {title,meta} = description;
    const size = Math.max(14,Math.min(30,Math.round(w/39)));
    const row = Math.round(size*1.7);
    const header = (title ? row : 0)+(meta ? row : 0);
    canvas.width = w;
    canvas.height = h + header;
    ctx.fillStyle = "#fff";
    ctx.fillRect(0,0,w,canvas.height);
    ctx.fillStyle = "#172b40";
    ctx.font = "600 "+size+"px sans-serif";
    if (title) ctx.fillText(title,size,size*1.2,w-2*size);
    if (meta) {
      const y = header-size*.5;
      ctx.font = size+"px sans-serif";
      ctx.fillText(meta.label,size,y,w*.4);
      ctx.textAlign = "right";
      ctx.fillText(meta.low,w*.58,y,w*.14);
      ctx.textAlign = "left";
      ctx.fillText(meta.high,w*.82,y,w*.16);
      const gradient = ctx.createLinearGradient(w*.6,0,w*.8,0);
      meta.ramp.forEach((c,i)=>gradient.addColorStop(i/(meta.ramp.length-1),c));
      ctx.fillStyle = gradient;
      ctx.fillRect(w*.6,y-size*.8,w*.2,size*.8);
    }
    ctx.drawImage(img,0,header);
    return new Promise((resolve,reject)=>canvas.toBlob(b=>b ? resolve(b) : reject(new Error("PNG unavailable")),"image/png"));
  }
  async function save(el,key) {
    if (!el.isConnected || !el.clientWidth || el.matches(".recalculating,.shiny-output-error"))
      throw new Error("Plot is not ready");
    const description = describe(el,key);
    let img;
    if (el.matches(".plotly")) {
      if (!el.data?.length || !window.Plotly) throw new Error("Map is loading");
      img = await source(await Plotly.toImage(el,{format:"png",scale:2}));
    } else if (el.matches("svg")) img = await diagram(el);
    else if (el.matches("canvas")) img = el;
    else {
      img = el.querySelector("img");
      if (!img?.complete || !img.naturalWidth) throw new Error("Plot is loading");
    }
    const image = await writePNG(img,description);
    const url = URL.createObjectURL(image);
    const a = document.createElement("a");
    a.href = url;
    // Output IDs are fixed by the app. Never put a private barcode or donor in a file name.
    a.download = "SingleCell-"+key.replace(/[^a-z0-9-]/gi,"-")+".png";
    document.body.append(a);
    a.click();
    a.remove();
    window.setTimeout(()=>URL.revokeObjectURL(url),30000);
  }
  function attach(el) {
    if (el.dataset.plFigure || !el.isConnected) return;
    const id = el.id || el.closest("[id]")?.id || "pca";
    const key = id.replace(/^(explore|learn)-/,"");
    const bar = document.createElement("div"), b = document.createElement("button");
    const note = document.createElement("span");
    bar.className = "pl-save-bar";
    note.className = "pl-save-note";
    note.setAttribute("role","status");
    b.type = "button";
    b.dataset.plSave = id;
    b.className = "btn btn-default btn-sm";
    b.textContent = "Save PNG";
    b.title = "Download this figure with the colours and labels shown. Review visible labels before sharing.";
    b.setAttribute("aria-label","Save PNG · "+(captions[key] || key.replace(/_/g," ")));
    // A redraw can leave the old image on screen briefly. Do not offer that image for download.
    let saving = false;
    function refresh() {
      b.disabled = saving || el.matches(".recalculating,.shiny-output-error");
    }
    // Observe this plot only. Its containing card can be replaced when the analysis changes.
    if (el.matches(".shiny-plot-output,.plotly"))
      new MutationObserver(refresh).observe(el,{attributes:true,attributeFilter:["class"]});
    refresh();
    b.addEventListener("click",async()=>{
      saving = true;
      refresh();
      note.textContent = "Preparing…";
      try {
        await save(el,key);
        note.textContent = "PNG ready";
      } catch (error) {
        note.textContent = "Couldn’t save this figure. Wait for the plot to finish and try again.";
      } finally {
        saving = false;
        refresh();
      }
    });
    el.dataset.plFigure = "true";
    bar.append(note,b);
    // Preserve one grid item per output and keep canvas parents intact for pointer events.
    if (el.matches(".shiny-plot-output,.plotly")) {
      const box = document.createElement("div");
      box.className = "pl-figure-box";
      el.before(box);
      box.append(el,bar);
    } else if (el.matches("svg")) el.parentElement.after(bar);
    else el.after(bar);
  }
  function discover(node) {
    if (node.nodeType!==1 || node.parentElement?.closest(".js-plotly-plot,.shiny-plot-output,.dataTables_wrapper")) return;
    if (node.matches(figures)) attach(node);
    else node.querySelectorAll(figures).forEach(attach);
  }
  function start() {
    discover(document.body);
    // Shiny rebuilds individual cards. Scan only the new section after a replacement.
    new MutationObserver(records=>records.forEach(r=>r.addedNodes.forEach(discover)))
      .observe(document.body,{childList:true,subtree:true});
  }
  if (document.readyState==="loading") document.addEventListener("DOMContentLoaded",start);
  else start();
}());
