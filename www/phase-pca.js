(function () {
  "use strict";
  function pick(input, fit, field, id) {
    Shiny.setInputValue(input, {fit: fit, field: field, id: id}, {priority: "event"});
  }
  document.addEventListener("click", function (event) {
    const value = event.target.closest(".pl-pca .p1-value");
    const row = value && value.closest("tr");
    const target = row ? row.querySelector(".p1-link") : event.target.closest(".pl-pca .p1-link");
    if (value) {
      const panel = value.closest(".pl-card").querySelector(".pl-math");
      if (panel) {
        panel.open = true;
        panel.querySelector("summary").focus();
      }
    }
    if (target) {
      const root = target.closest(".pl-pca");
      pick(root.dataset.input, root.dataset.fit, target.dataset.field, target.dataset.id);
    }
    const link = event.target.closest(".pl-pca a[href^='#']");
    if (link) {
      const panel = document.getElementById(link.hash.slice(1));
      if (panel && panel.closest("details")) panel.closest("details").open = true;
    }
  });

  document.addEventListener("keydown", function (event) {
    if (event.key !== "Escape") return;
    const panel = event.target.closest(".pl-pca details[open]");
    if (panel) {
      panel.open = false;
      panel.querySelector("summary").focus();
    }
  });

  // Keep the view state in the browser. Only an explicit click changes the selection.
  let webGL;
  window.plPcaScene = function (el, data) {
    if (webGL === undefined) {
      try {
        const canvas = document.createElement("canvas");
        webGL = !!(canvas.getContext("webgl") || canvas.getContext("experimental-webgl"));
      } catch (error) { webGL = false; }
    }
    Shiny.setInputValue(data.webgl, webGL);
    if (el.p1Click) el.removeListener("plotly_click", el.p1Click);
    if (el.p1Select) el.removeListener("plotly_selected", el.p1Select);
    if (el.p1Record) el.removeListener("plotly_relayout", el.p1Record);
    el.p1Click = function (event) {
      const pt = event.points && event.points[0];
      if (pt && pt.curveNumber === 0) {
        const id = pt.data.customdata[pt.pointNumber];
        if (typeof id === "string") pick(data.input, data.id, "barcode", id);
      }
    };
    el.p1Record = function () {
      const l = el._fullLayout;
      if (!l) return;
      Shiny.setInputValue(data.camera, {view: data.view, width: l.width, height: l.height,
        camera: l.scene ? l.scene.camera : null,
        x: l.xaxis ? l.xaxis.range.slice() : null, y: l.yaxis ? l.yaxis.range.slice() : null});
    };
    el.p1Select = function (event) {
      if (!event || !event.points) return;
      // Only the first trace represents cells. The orange triangle has no barcodes.
      const ids = event.points.filter(p => p.curveNumber === 0).map(p => p.data.customdata[p.pointNumber]);
      if (ids.length) Shiny.setInputValue(data.input, {fit:data.id, view:data.view, field:"population", ids}, {priority:"event"});
    };
    el.on("plotly_selected", el.p1Select);
    el.on("plotly_click", el.p1Click);
    el.on("plotly_relayout", el.p1Record);
    el.p1Record();
  };
}());

// Orthographic projection for viewers without WebGL. The camera applies
// two rotations and one uniform scale to all three original score columns.
(function () {
  "use strict";
  const defaults = () => ({yaw:-0.54, pitch:0.42, zoom:1, dx:0, dy:0});
  const cameras = new WeakMap();
  window.plPcaOrbit = function () {
    requestAnimationFrame(function () {
      document.querySelectorAll(".p1-software canvas[data-scene]").forEach(init);
    });
  };
  function init(canvas) {
    const scene = JSON.parse(canvas.dataset.scene);
    canvas.removeAttribute("data-scene");
    const box = canvas.parentElement;
    const shell = box.closest(".pl-pca");
    const tip = box.querySelector(".p1-hover");
    const ctx = canvas.getContext("2d");
    const previous = cameras.get(shell);
    const camera = previous && previous.view === scene.view ? previous : Object.assign(defaults(), {view:scene.view});
    cameras.set(shell, camera);
    let radius = 0, lo = Infinity, hi = -Infinity;
    scene.s.forEach(function (p,i) {
      radius = Math.max(radius, Math.hypot(...p));
      lo = Math.min(lo, scene.values[i]);
      hi = Math.max(hi, scene.values[i]);
    });
    const palette = [[172,202,212],[53,141,149],[16,63,90]];
    const colours = scene.values.map(n => {
      const t = hi > lo ? 2 * (n - lo)/(hi - lo) : 0;
      const j = t < 1 ? 0 : 1, f = t - j;
      return "rgb(" + palette[j].map((v,k) => Math.round(v*(1-f) + palette[j+1][k]*f)).join(",") + ")";
    });
    function draw() {
      const w = canvas.clientWidth, h = canvas.clientHeight;
      if (!w || !h) return;
      const dpr = Math.min(2, window.devicePixelRatio || 1);
      canvas.width = Math.round(w*dpr);
      canvas.height = Math.round(h*dpr);
      ctx.scale(dpr,dpr);
      const u = camera.yaw, v = camera.pitch;
      const a = Math.cos(u), b = Math.sin(u), c = Math.cos(v), d = Math.sin(v);
      const k = Math.max(35, Math.min(w/2 - 40, h/2 - 25)) * camera.zoom / radius;
      function project([x,y,z]) {
        const depth = a*z - b*x;
        return {x:w/2 + camera.dx + k*(a*x+b*z), y:h/2 + camera.dy - k*(c*y-d*depth), z:d*y + c*depth};
      }
      function line(start,end,colour,width) {
        ctx.beginPath(); ctx.moveTo(start.x,start.y); ctx.lineTo(end.x,end.y);
        ctx.strokeStyle = colour; ctx.lineWidth = width; ctx.stroke();
      }
      function dot(p,r,colour) {
        ctx.beginPath(); ctx.arc(p.x,p.y,r,0,2*Math.PI);
        ctx.fillStyle = colour; ctx.fill();
      }
      ctx.font = "12px system-ui, sans-serif";
      ctx.textAlign = "center";
      const axes = [[radius,0,0],[0,radius,0],[0,0,radius]];
      axes.forEach((p,i) => {
        const tip = project(p);
        line(project(p.map(x=>-x)),tip,"#ccd7dd",1);
        ctx.fillStyle = "#203f55";
        ctx.fillText(scene.names[i], Math.min(w-45,Math.max(45,tip.x)),Math.max(15,tip.y-8));
      });
      const points = scene.s.map((p,i)=>Object.assign(project(p),{id:scene.ids[i],index:i})).sort((p,q)=>p.z-q.z);
      canvas.p1Projected = points;
      ctx.globalAlpha = scene.alpha;
      points.forEach(p => dot(p,scene.size/2,colours[p.index]));
      ctx.globalAlpha = 1;
      const origin = project([0,0,0]);
      if (scene.i !== null && scene.i >= 0) {
        const p = scene.s[scene.i], cell = project(p), foot = project([p[0],p[1],0]);
        line(origin,foot,"#c5552a",2); line(foot,cell,"#c5552a",2); line(cell,origin,"#c5552a",1);
        dot(foot,3,"#286da0"); dot(cell,scene.size/2+3,"white"); dot(cell,scene.size/2+2,"#da5928");
      }
      dot(origin,3,"#162d42");
    }
    function record() {
      if (!canvas.isConnected || !canvas.clientWidth) return;
      Shiny.setInputValue(scene.camera, {view:scene.view,width:canvas.clientWidth,height:canvas.clientHeight,
        camera:Object.assign({projection:"orthographic",angle_units:"radians"},camera)});
    }
    function redraw() {draw(); record();}
    let start = null, dragged = false;
    function nearest(e) {
      const r = canvas.getBoundingClientRect();
      let best = null, distance = Math.max(9,scene.size);
      (canvas.p1Projected || []).forEach(p => {
        const gap = Math.hypot(p.x-e.clientX+r.left,p.y-e.clientY+r.top);
        if (gap <= distance) {distance = gap; best = p;}
      });
      return best;
    }
    canvas.onpointerdown = e => {
      dragged = false;
      start = Object.assign({x:e.clientX,y:e.clientY,pan:e.shiftKey},camera);
      if (canvas.setPointerCapture && e.isTrusted) canvas.setPointerCapture(e.pointerId);
    };
    canvas.onpointermove = e => {
      if (!start) {
        const p = nearest(e);
        tip.textContent = p ? p.id + " · " + scene.s[p.index].map(n=>+n.toPrecision(5)).join(" · ") +
          " · " + scene.label + " " + (+scene.values[p.index].toPrecision(5)) : "";
        return;
      }
      const dx = e.clientX-start.x, dy = e.clientY-start.y;
      if (!dragged && Math.hypot(dx,dy) < 3) return;
      dragged = true;
      if (start.pan) {camera.dx = start.dx+dx; camera.dy = start.dy+dy;}
      else {camera.yaw = start.yaw+dx*0.012; camera.pitch = start.pitch+dy*0.012;}
      draw();
    };
    canvas.onpointerup = canvas.onpointercancel = () => {start = null; record();};
    canvas.onclick = e => {
      if (dragged) {dragged = false; return;}
      const p = nearest(e);
      if (p) Shiny.setInputValue(scene.input, {fit:scene.id,field:"barcode",id:p.id},{priority:"event"});
    };
    function zoom(f) { camera.zoom = Math.max(0.2,Math.min(10,camera.zoom*f)); redraw(); }
    function reset() { Object.assign(camera,defaults()); redraw(); }
    box.querySelector(".p1-reset").onclick = reset;
    box.querySelector(".p1-out").onclick = () => zoom(0.8);
    box.querySelector(".p1-in").onclick = () => zoom(1.25);
    canvas.onkeydown = e => {
      switch (e.key) {
        case "ArrowRight": camera.yaw += .12; break;
        case "ArrowLeft": camera.yaw -= .12; break;
        case "ArrowUp": camera.pitch -= .12; break;
        case "ArrowDown": camera.pitch += .12; break;
        case "Home": reset(); break;
        default: return;
      }
      e.preventDefault(); redraw();
    };
    if (window.ResizeObserver) {
      const resize = new ResizeObserver(() => {
        if (canvas.isConnected) redraw(); else resize.disconnect();
      });
      resize.observe(canvas);
    }
    redraw();
  }
}());
