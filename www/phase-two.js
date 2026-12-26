// R freezes the training set and computes the SVD. User rotations only change
// the measurement on this copy. Send back a stable ID and a fit token, never a row.
(() => {
  "use strict";
  const node = (tag, text) => {
    const el = document.createElement(tag);
    if (text != null) el.textContent = text;
    return el;
  };
  const fmt = x => Number(x.toPrecision(5)).toString();
  const pct = x => (100 * x).toFixed(2) + "%";
  const square = x => x * x;
  const dot = (p, q) => p[0] * q[0] + p[1] * q[1];
  const pt = v => "(" + v.join(", ") + ")";
  const measure = (p, w) => {
    const score = dot(p, w), foot = w.map(v => score * v);
    const left = p.map((v, j) => v - foot[j]);
    return {score, foot, left, kept: square(score), lost: dot(left, left), total: dot(p, p)};
  };
  const views = new WeakMap();
  Shiny.addCustomMessageHandler("plTwo", message => {
    const view = document.getElementById(message.view);
    if (!view) return;
    if (!views.has(view)) views.set(view, attach(view));
    views.get(view)(message);
  });

  function attach(view) {
    const find = s => view.querySelector(s);
    const el = key => find('[data-tw="' + key + '"]');
    const canvas = find("canvas"), slider = find('[type="range"]'), search = find('[type="search"]');
    const math = find(".tw-math"), source = find(".tw-source");
    const blue = "#28669b", rust = "#b95012", ink = "#172b40", teal = "#077367";
    let m, points, selected, w, degrees, radius, sums, kept, focus, page = 0, filtered;
    const pick = change => Shiny.setInputValue(view.dataset.pick, {token:m.token, ...change}, {priority:"event"});
    const select = id => pick({barcode:id});
    let boxStart = null, skipClick = false, marked = new Set();
    const open = (detail, target) => {
      detail.open = true;
      detail.querySelector("summary").focus({preventScroll:true});
      target.scrollIntoView({block:"nearest"});
    };
    const setAngle = angle => {
      const t = angle * Math.PI / 180;
      w = [Math.cos(t), Math.sin(t)];
      degrees = angle;
      update();
    };
    const reset = () => {
      w = m.pc.slice();
      degrees = Math.atan2(w[1], w[0]) * 180 / Math.PI;
      update();
    };
    slider.oninput = () => setAngle(+slider.value);
    slider.onkeydown = e => {
      const diff = {ArrowLeft:-1, ArrowRight:1, ArrowUp:1, ArrowDown:-1}[e.key];
      if (diff) {
        e.preventDefault();
        setAngle(Math.max(-180, Math.min(180, degrees + diff)));
      }
    };
    el("flat").onclick = () => setAngle(0);
    el("reset").onclick = reset;
    el("across").onclick = () => {
      w = [-m.pc[1], m.pc[0]];
      degrees = Math.atan2(w[1], w[0]) * 180 / Math.PI;
      update();
    };
    el("x").onclick = () => pick({gene:m.genes[0]});
    el("y").onclick = () => pick({gene:m.genes[1]});
    view.addEventListener("keydown", e => {
      const detail = e.target.closest("details");
      if (detail && e.key === "Escape") {
        detail.open = false;
        detail.querySelector("summary").focus();
      }
    });
    el("copy").onclick = async () => {
      try {
        await navigator.clipboard.writeText(el("math").innerText);
        el("copied").textContent = "Copied";
      } catch {
        const r = document.createRange();
        r.selectNodeContents(el("math"));
        const s = window.getSelection();
        s.removeAllRanges();
        s.addRange(r);
        el("copied").textContent = "Use your keyboard to copy the selected text.";
      }
    };
    search.oninput = () => {
      filtered = points.map((_, i) => i).filter(i => m.ids[i].toLowerCase().includes(search.value.toLowerCase()));
      page = 0;
      rows();
    };
    el("next").onclick = () => { page++; rows(); };
    el("previous").onclick = () => { page--; rows(); };
    source.ontoggle = () => { if (m && source.open) rows(); };
    math.ontoggle = () => {
      if (m && math.open) arithmetic();
      view.querySelectorAll(".tw-meter").forEach(b => b.setAttribute("aria-expanded", String(math.open)));
    };
    function rows() {
      const table = node("table"), head = node("tr"), body = node("tbody");
      table.className = "calc";
      const columns = ["Barcode", "X count", "Y count", "All genes", "X log", "Y log", "x", "y", "x²", "y²", "xy", "Score", "CB²", "BA²", "CA²"];
      columns.forEach(title => head.append(node("th", title)));
      table.createTHead().append(head);
      const start = page * 10, end = Math.min(start + 10, filtered.length);
      for (const i of filtered.slice(start, end)) {
        const row = node("tr"), td = node("td"), button = node("button", m.ids[i]);
        const p = points[i], a = measure(p, w);
        button.type = "button";
        button.onclick = () => { select(m.ids[i]); open(math, el("math")); };
        if (i === selected) row.className = "hl";
        td.append(button);
        row.append(td);
        [m.raw[0][i], m.raw[1][i], m.totals[i], +m.log[0][i], +m.log[1][i], ...p, ...p.map(square), p[0]*p[1], a.score, a.kept, a.lost, a.total].forEach(x => {
          const value = node("td", typeof x === "number" ? fmt(x) : x);
          value.title = String(x);
          row.append(value);
        });
        body.append(row);
      }
      table.append(body);
      el("rows").replaceChildren(table);
      el("previous").disabled = !page;
      el("next").disabled = end >= filtered.length;
      el("page").textContent = (end ? (start+1) + "–" + end : "0") + " of " + filtered.length;
    }

    // The square viewport uses a single factor for both axes. Projection and
    // residual are computed in fitted coordinates before mapping to pixels.
    function draw() {
      const size = canvas.clientWidth;
      if (!m || !size) return;
      const ctx = canvas.getContext("2d"), dpi = window.devicePixelRatio || 1;
      canvas.width = canvas.height = Math.round(size * dpi);
      ctx.scale(dpi, dpi);
      const c = size / 2, k = (c - 26) / radius;
      const xy = p => [c + k * p[0], c - k * p[1]];
      const line = (a,b,color,width = 1,dash = []) => {
        ctx.strokeStyle = color;
        ctx.lineWidth = width;
        ctx.setLineDash(dash);
        ctx.beginPath(); ctx.moveTo(...a); ctx.lineTo(...b); ctx.stroke();
      };
      const dotAt = (p, r, color) => {
        ctx.fillStyle = color; ctx.beginPath(); ctx.arc(...p, r, 0, 2*Math.PI); ctx.fill();
      };
      ctx.font = "12px system-ui";
      ctx.fillStyle = "#465e76";
      const jump = Math.pow(10, Math.floor(Math.log10(radius / 2)));
      const step = [1,2,5,10].map(v => v*jump).find(v => v >= radius / 3);
      for (let t = -3; t <= 3; t++) {
        const pixel = c + t * step * k;
        if (pixel < 16 || pixel > size - 16) continue;
        const color = t ? "#dfe8ed" : "#9bb2c2";
        line([pixel,12], [pixel,size - 16],color);
        line([12,pixel], [size - 12,pixel],color);
        if (t && size > 225) {
          ctx.textAlign = "center"; ctx.fillText(fmt(t*step), pixel, size - 3);
          ctx.textAlign = "left"; ctx.fillText(fmt(-t*step), 3, pixel - 3);
        }
      }
      ctx.font = "bold 13px system-ui";
      ctx.textAlign = "left"; ctx.fillText("Y", c+6, 15); ctx.fillText("X", size-15, c-6);
      const tip = w.map(v => v*(c - 12)/Math.max(...w.map(Math.abs)));
      line([c-tip[0], c+tip[1]], [c+tip[0], c-tip[1]], blue, 1.8,[6,4]);
      [-1,1].forEach(j => line([c+tip[0],c-tip[1]], [c+tip[0]-9*w[0]+j*4*w[1],c-tip[1]+9*w[1]+j*4*w[0]], blue,2));
      points.forEach((p,i) => dotAt(xy(p),points.length > 500 ? 2.5 : 4.5,
        marked.has(i) ? "#603895" : marked.size ? "#627a902e" : "#627a9080"));
      const C = [c,c], A = selected >= 0 && xy(points[selected]), B = focus && xy(focus.foot);
      if (focus) {
        line(C,A,ink,2); line(C,B,blue,4); line(B,A,rust,3);
        const side = p => Math.hypot(p[0]-B[0],p[1]-B[1]);
        if (Math.min(side(C),side(A)) > 14) {
          const u = C.map((v,j) => 8*(v-B[j])/side(C)), v = A.map((z,j) => 8*(z-B[j])/side(A));
          const q = B.map((z,j) => z+u[j]+v[j]);
          line(B.map((z,j) => z+u[j]), q, ink);
          line(B.map((z,j) => z+v[j]), q, ink);
        }
        dotAt(A,9,"white"); dotAt(A,7,teal);
        dotAt(B,6,"white"); dotAt(B,4.5,blue);
      }
      ctx.fillStyle = ink; ctx.fillRect(c-3.5,c-3.5,7,7);
      const labels = focus ? [[A,"A",teal],[B,"B",blue],[C,"C",ink]] : [[C,"C",ink]];
      const used = labels.map(x => x[0]);
      for (const [p, text, color] of labels) {
        const options = [[14,-10],[-14,14],[-14,-10],[14,14],[0,19],[0,-19],[19,0],[-19,0]];
        const q = options.map(d => [p[0]+d[0], p[1]+d[1]]).find(v => used.every(r => Math.hypot(v[0]-r[0],v[1]-r[1]) > 12)) || p;
        used.push(q);
        ctx.lineWidth = 4; ctx.strokeStyle = "#f4f8fa"; ctx.textAlign = "center";
        ctx.strokeText(text,q[0],q[1]+4); ctx.fillStyle = color; ctx.fillText(text,q[0],q[1]+4);
      }
    }
    new ResizeObserver(draw).observe(canvas);
    function nearest(e) {
      const box = canvas.getBoundingClientRect(), c = box.width/2, k = (c-26)/radius;
      const x = e.clientX-box.left-c, y = c-e.clientY+box.top;
      let best = 13*13, hits = [];
      points.forEach((p,i) => {
        const d = square(x-k*p[0]) + square(y-k*p[1]);
        if (d < best - 1e-8) { hits = [i]; best = d; }
        else if (Math.abs(d-best) <= 1e-8) hits.push(i);
      });
      return hits;
    }
    const hint = find(".tw-hint"), help = hint.textContent;
    // Use the same coordinates as draw(). One rectangle may contain many identical points.
    const at = e => {
      const rect = canvas.getBoundingClientRect();
      return [e.clientX-rect.left,e.clientY-rect.top];
    };
    canvas.onpointerdown = e => {
      if (!m || e.button !== 0) return;
      skipClick = false;
      boxStart = at(e);
      canvas.setPointerCapture(e.pointerId);
    };
    canvas.onpointercancel = () => { boxStart = null; draw(); };
    canvas.onpointerup = e => {
      if (!boxStart || !m) return;
      const [x,y] = boxStart, [a,b] = at(e);
      boxStart = null;
      draw();
      if (Math.hypot(a-x,b-y) < 5) return;
      skipClick = true;
      const c = canvas.clientWidth/2, k = (c-26)/radius;
      const ids = m.ids.filter((id,i) => {
        const px = c+k*points[i][0], py = c-k*points[i][1];
        return px >= Math.min(x,a) && px <= Math.max(x,a) && py >= Math.min(y,b) && py <= Math.max(y,b);
      });
      pick({box:true,ids});
    };
    canvas.onpointermove = e => {
      if (boxStart && m) {
        const [x,y] = boxStart, [a,b] = at(e);
        draw();
        const ctx = canvas.getContext("2d");
        ctx.fillStyle = "#60389530"; ctx.fillRect(x,y,a-x,b-y);
        ctx.strokeStyle = "#603895"; ctx.lineWidth = 1; ctx.strokeRect(x,y,a-x,b-y);
        return;
      }
      const hits = nearest(e), i = hits[0];
      hint.textContent = hits.length ? m.ids[i] + " · " + pt(points[i].map(fmt)) +
        (hits.length > 1 ? " · " + hits.length + " at this position" : "") : help;
    };
    canvas.onpointerleave = () => { hint.textContent = help; };
    canvas.onclick = e => {
      if (skipClick) { skipClick = false; return; }
      const hits = nearest(e);
      if (hits.length) select(m.ids[hits[(hits.indexOf(selected)+1) % hits.length]]);
    };

    function meter(label, ratio, caption, part) {
      const b = node("button");
      b.type = "button";
      b.className = "tw-meter";
      b.title = part === "one" ? "Share of this cell’s squared distance along the current ruler." :
        "Sum of all squared scores divided by total squared spread in both genes.";
      b.setAttribute("aria-expanded", String(math.open));
      const bar = node("i"), fill = node("b");
      fill.style.width = Math.min(100, 100 * ratio) + "%";
      bar.append(fill);
      const help = node("small", b.title + " Open the calculation.");
      help.className = "tw-help";
      b.append(node("strong", pct(ratio)), label, bar, node("small", caption), help);
      b.onclick = () => {
        arithmetic();
        open(math, el("math").querySelector('[data-part="' + part + '"]'));
      };
      el("bars").append(b);
    }
    function update() {
      slider.value = degrees;
      el("angle").textContent = fmt(degrees) + "°";
      focus = selected >= 0 ? measure(points[selected], w) : null;
      kept = 0;
      for (const p of points) kept += square(dot(p,w));
      const result = el("result");
      const rotation = Math.abs(Math.abs(dot(w,m.pc)) - 1) < 1e-12 ? "Fitted PC1 line" : "Trial line";
      canvas.setAttribute("aria-label", rotation + " at " + fmt(degrees) + " degrees, " +
        pct(kept / sums.total) + " of variance retained. Use the source rows to select a barcode.");
      if (focus) {
        result.replaceChildren(node("strong", m.ids[selected]),
          node("div", "A " + pt(points[selected].map(fmt)) + " → B " + pt(focus.foot.map(fmt))),
          node("div", "Signed position " + fmt(focus.score) + " · " + (m.scaled ? "SD units" : "log units")));
      } else {
        result.textContent = "The selected cell is outside this fit. Select a dot or refit to include a retained cell.";
      }
      el("bars").replaceChildren();
      if (focus && focus.total > 0) meter("This cell", focus.kept / focus.total,
        fmt(focus.kept) + " of " + fmt(focus.total) + " squared distance kept", "one");
      else if (focus) result.append(node("p", "This cell sits at the mean. Its kept share is undefined (0 ÷ 0)."));
      meter("All fitted cells", kept / sums.total,
            rotation === "Trial line" ? "Trial line · fitted PC1 keeps " +
              pct(m.variance * (points.length - 1) / sums.total) + " of variance" :
              "Fitted PC1 · maximum share of variance kept", "all");
      el("bars").append(node("small", "Blue shows the part kept. Orange shows the remainder."));
      if (math.open) arithmetic();
      if (source.open) rows();
      draw();
    }
    function arithmetic() {
      const i = selected, n = points.length, t = el("math");
      const title = (text,key) => {
        const h = node("h5", text); h.dataset.part = key;
        t.append(h);
      };
      const say = text => t.append(node("p", text));
      el("copied").textContent = "";
      t.replaceChildren();
      title("Training rows and assumptions", "fit");
      say("Capture " + m.capture + " · run " + m.run + " · " + n + " cells. " +
        (m.three ? "First two other retained cells and the cell selected at fit time, in that order." :
          "All retained cells in matrix order.") + " The denominator for each count uses every eligible gene before feature selection.");
      say("Distances use " + (m.scaled ? "standardized coordinates (gene SD units)." : "centered natural log values.") +
        " Main displays are rounded. The arithmetic below uses the stored numbers, with small floating-point differences possible.");
      m.genes.forEach((g,j) => {
        title((j ? "Y" : "X") + " · " + g, "input");
        const mu = m.center[j], s = m.divisor[j];
        say("Mean = sum of logs ÷ cells = " + sums.logs[j] + " ÷ " + n + " ≈ " + mu +
          ". Sample SD = √[sum of squared deviations ÷ (cells − 1)] = √(" + sums.dev[j] + " ÷ " + (n-1) + ") ≈ " + m.sd[j] + ".");
        if (focus) {
          const val = +m.log[j][i];
          say(m.ids[i] + " · log = ln(1 + count × target ÷ total) = ln(1 + " + m.raw[j][i] + " × " + m.target + " ÷ " + m.totals[i] + ") ≈ " + val + ".");
          say("Subtract the mean" + (m.scaled ? " and divide by SD" : " and use divisor 1") +
            " → (" + val + " − " + mu + ") ÷ " + s + " = " + (val - mu) + " ÷ " + s + " = " + points[i][j] + ".");
        }
      });
      title("Fitted PC1 and the current ruler", "weights");
      say(m.solver + " finds a unit vector maximizing the sum of squared scores across the fitted cells. " +
        "For weights (a, b), this sum is a² Σx² + 2ab Σxy + b² Σy². The three sums are " +
        [sums.xx,sums.xy,sums.yy].join(", ") + ". Fitted weights " + pt(m.pc) + ". Reversing both signs preserves squared distances.");
      say("Current direction (a, b) = (cos θ, sin θ) for θ ≈ " + degrees + "° from X, giving " + pt(w) +
        ". Squared length a² + b² = " + dot(w,w) + ".");
      if (focus) {
        const a = focus, p = points[i];
        title("One cell · " + m.ids[i], "one");
        say("C = (0, 0). A = " + pt(p) + ". Signed score = ax + by = " + w[0] + " × " + p[0] + " + " + w[1] + " × " + p[1] + " = " + a.score + ".");
        say("B = score × direction = " + a.score + " × " + pt(w) + " = " + pt(a.foot) + ". Residual A − B = " + pt(a.left) + ".");
        say("CA² = (" + p[0] + ")² + (" + p[1] + ")² = " + a.total +
          ". CB² = (" + a.score + ")² = " + a.kept + ". BA² = (" + a.left[0] + ")² + (" + a.left[1] + ")² = " + a.lost + ".");
        const delta = a.total - a.kept - a.lost;
        const tolerance = 1e-8 * Math.max(1,a.total);
        say("Check CA² − CB² − BA² = " + delta + (Math.abs(delta) <= tolerance ?
          " (within ±" + tolerance + ")." : " (outside tolerance, review this fit).") + " Lengths CA, CB, BA are the square roots " +
          [a.total,a.kept,a.lost].map(Math.sqrt).join(", ") + ".");
        say(a.total ? "Kept = 100 × " + a.kept + " ÷ " + a.total + " = " + (100*a.kept/a.total) + "%." :
          "Zero total distance gives no defined percentage.");
      }
      title("All fitted cells · sample variance", "all");
      say("The estimated mean uses one degree of freedom. Divide each squared sum by " + n + " − 1 = " + (n-1) + ".");
      say("Current ruler variance = ΣCB² ÷ (n − 1) = " + kept + " ÷ " + (n-1) + " = " + kept/(n-1) +
        ". Total variance = ΣCA² ÷ (n − 1) = " + sums.total + " ÷ " + (n-1) + " = " + sums.total/(n-1) + ".");
      say("The common divisor cancels. Variance kept = 100 × " + kept + " ÷ " + sums.total + " = " +
        100*kept/sums.total + "%. Fitted PC1 variance = " + m.variance + ", or " +
        (100 * m.variance * (n-1)/sums.total) + "% of total variance.");
      say("Replay in R with expr from this run. The ruler estimate is " + m.bytes + " bytes (128 MiB limit). SVD is deterministic up to signs and tied directions.");
      t.append(node("pre", m.call));
      const link = node("button", "Inspect all contributing rows");
      link.type = "button"; link.className = "btn btn-default btn-sm";
      link.onclick = () => { search.value = ""; search.oninput(); open(source, source); };
      t.append(link);
    }
    return msg => {
      if (msg.clear) {
        marked.clear(); boxStart = null;
        view.hidden = true;
        m = points = filtered = focus = null;
        hint.textContent = help;
        search.value = "";
        ["math","rows","result","bars","x","y"].forEach(key => el(key).replaceChildren());
        canvas.width = canvas.width;
        return;
      }
      if (msg.model) {
        marked.clear(); boxStart = null;
        m = msg.model;
        ["center","divisor","sd","pc"].forEach(key => { m[key] = m[key].map(Number); });
        sums = {logs:[0,0], dev:[0,0], xx:0, xy:0, yy:0, total:0};
        radius = 0;
        points = m.ids.map((_,i) => {
          const p = m.log.map((column,j) => {
            const x = +column[i], diff = x - m.center[j];
            sums.logs[j] += x; sums.dev[j] += square(diff);
            return diff / m.divisor[j];
          });
          sums.xx += square(p[0]); sums.yy += square(p[1]); sums.xy += p[0]*p[1];
          sums.total += dot(p,p); radius = Math.max(radius,Math.hypot(...p));
          return p;
        });
        search.value = ""; page = 0; filtered = points.map((_,i) => i);
        view.hidden = false;
      } else if (!m || msg.token !== m.token) return;
      if (msg.marked) marked = new Set(msg.marked);
      selected = m.ids.indexOf(msg.barcode);
      ["x","y"].forEach((key,j) => {
        el(key).textContent = key.toUpperCase() + " · " + m.genes[j];
        el(key).setAttribute("aria-pressed", String(msg.gene === m.genes[j]));
      });
      if (msg.model) reset();
      else update();
    };
  }
})();
