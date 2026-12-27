// The R calculation sends summaries only. A change of camera, threshold or order
// never changes a forecast or the run. All coordinates are (gene group, cell group).
(() => {
  "use strict";
  const ink = "#173b45", rawColor = "#ad490f", normColor = "#007267", lowColor = "#664897", sliceColor = "#9b2169";
  const names = {
    Log1k: "Log 1,000", Log10k: "Log 10,000", Log100k: "Log 100,000",
    FT: "Freeman–Tukey", Pearson10: "Pearson θ 10", Pearson100: "Pearson θ 100"
  };
  const formulas = {
    Terrain: "The fit estimates each gene’s share using other cells. Multiply that share by the original cell total to put the stencil on the raw count scale. Fractional heights are estimates.",
    GeneFit: "Use the same cells and the same reference shares. Trust observations more when a gene varies beyond expected counting noise. Leave out the extra change learned from connected regions.",
    TerrainLog: "Multiply each fitted scTerrain share by 10,000, add one and take the natural log. The fit comes first. The log changes how strongly abundant genes stand out.",
    Equal: "Divide each stack by all counts in its cell. This gives a share of that cell’s measured RNA.",
    FT: "Scale each cell to 10,000. Add the square roots of the scaled count and that count plus one, then subtract one. This narrows large gaps.",
    Pearson10: "Compare the count with the amount expected from cell depth and gene abundance. A smaller θ discounts departures of abundant genes more strongly.",
    Pearson100: "Subtract the expected count and divide by the predicted spread. A larger θ gives departures of abundant genes more weight.",
    scran: "These saved log values use the fitted pooled size factor for each cell.",
    sct: "These are the fitted SCTransform residuals on the genes available in the active layer.",
    pearson: "These are the saved, signed residuals from the active fit. An average near zero can hide positive and negative residuals.",
    freeman_tukey: "These saved heights use the active target and the shifted Freeman–Tukey formula."
  };
  const number = x => x.toLocaleString("en-US", { maximumSignificantDigits: 4 });
  // The gene-only and connected means often agree to four significant digits.
  const fitNumber = x => x.toLocaleString("en-US", { maximumSignificantDigits: 7 });
  const count = x => x.toLocaleString("en-US");
  const percent = x => x === 0 ? "0%" : number(x) + "%";
  const magnitude = a => Math.max(...a.map(Math.abs)) || 1;
  const mean = (a, weights) => a.reduce((s, x, i) => s + x * weights[i], 0) /
    weights.reduce((s, x) => s + x, 0);
  const compress = x => Math.sign(x) * Math.log1p(8 * Math.abs(x));
  const expand = x => Math.sign(x) * Math.expm1(Math.abs(x)) / 8;

  // Count connected components after adding a whole tied level. Only shared
  // edges join blocks. Interpolated contour lines never enter this calculation.
  // These are means over the same positions. Their ratio equals the ratio of sums.
  function assignedPercent(zeroAmount, total) {
    return total > 0 ? Math.min(100, Math.max(0, 100 * (zeroAmount/total))) : null;
  }
  const movementTolerance = 1e-12;
  function islands(values, b, fraction, movement = false) {
    const order = values.filter(x => !movement || x > movementTolerance).sort((x, y) => y - x);
    if (!order.length) return {cut:0, above:0, groups:0, largest:0};
    // The slider supplies integer percentages. 25 blocks × 28% is exactly seven.
    const requested = Math.max(1,Math.ceil(values.length * Math.round(fraction * 100) / 100));
    const cut = order[Math.min(order.length,requested) - 1];
    const left = new Set(values.flatMap((x, k) => x >= cut ? [k] : []));
    const above = left.size;
    let groups = 0, largest = 0;
    while (left.size) {
      const stack = [left.values().next().value];
      let size = 0;
      while (stack.length) {
        const k = stack.pop();
        if (!left.delete(k)) continue;
        size++;
        if (k % b > 0) stack.push(k - 1);
        if (k % b < b - 1) stack.push(k + 1);
        stack.push(k - b, k + b);
      }
      groups++;
      largest = Math.max(largest, size);
    }
    return {cut, above, groups, largest};
  }

  // Piecewise cubic Hermite interpolation (PCHIP) at equally spaced group
  // numbers. Use original units here. No synthetic point enters a statistic.
  function cubics(values) {
    const d = values.slice(1).map((x,i) => x - values[i]);
    const end = (a,b) => {
      const s = (3*a - b)/2;
      if (s*a <= 0) return 0;
      return a*b < 0 && Math.abs(s) > 3*Math.abs(a) ? 3*a : s;
    };
    const slope = (a,b) => a*b <= 0 ? 0 : 2*a*b/(a+b);
    const last = d.length - 1;
    const s = last === 0 ? [d[0],d[0]] :
      [end(d[0],d[1]), ...d.slice(1).map((x,i) => slope(d[i],x)), end(d[last],d[last-1])];
    return d.map((v,i) => [values[i], s[i], 3*v-2*s[i]-s[i+1], s[i]+s[i+1]-2*v]);
  }
  const evaluate = ([a,b,c,d],t) => a+t*(b+t*(c+t*d));
  const steps = 8;
  function sample(values, count = steps) {
    const line = [];
    for (const c of cubics(values))
      for (let i = 0; i < count; i++) line.push(evaluate(c,i/count));
    line.push(values[values.length-1]);
    return line;
  }
  const transpose = a => a[0].map((_,j) => a.map(row => row[j]));
  const meshCache = new WeakMap();
  function drape(values,b) {
    if (meshCache.has(values)) return meshCache.get(values);
    const rows = Array.from({length:b}, (_,i) => values.slice(i*b, (i+1)*b));
    const across = grid => grid.map(row => sample(row));
    const down = grid => transpose(across(transpose(grid)));
    // Interpolation is nonlinear. Give the two axis orders equal weight.
    const first = down(across(rows)).flat(), second = across(down(rows)).flat();
    const mesh = first.map((z,k) => (z + second[k])/2);
    meshCache.set(values,mesh);
    return mesh;
  }

  // Intersect the actual displayed triangles with the requested level. This
  // keeps the lines on the mesh after nonlinear display compression, too.
  function triangles(q, visit) {
    for (let i = 0; i < q-1; i++) for (let j = 0; j < q-1; j++) {
      const k = i*q+j;
      visit(k,k+1,k+q+1);
      visit(k,k+q+1,k+q);
    }
  }
  function contours(z,q,cut) {
    const segments = [];
    const edge = (a,b) => {
      const t = (cut-z[a])/(z[b]-z[a]);
      const x = a%q, y = Math.floor(a/q);
      return [(x+t*(b%q-x))/steps, (y+t*(Math.floor(b/q)-y))/steps];
    };
    triangles(q,(a,b,c) => {
      const A = z[a] >= cut, B = z[b] >= cut, C = z[c] >= cut;
      if (A === B && B === C) return;
      const ends = [];
      if (A !== B) ends.push(edge(a,b));
      if (B !== C) ends.push(edge(b,c));
      if (C !== A) ends.push(edge(c,a));
      if (ends[0][0] !== ends[1][0] || ends[0][1] !== ends[1][1]) segments.push(ends);
    });
    return segments;
  }

  // Centered differences in the interior, one-sided differences on the boundary.
  // Arrow length is for visibility. Its direction is a gradient, never cell motion.
  function gradients(values, b, transform) {
    const z = values.map(transform);
    return z.map((v, k) => {
      const i = Math.floor(k / b), j = k % b;
      const u = i ? k - b : k, d = i + 1 < b ? k + b : k;
      const l = j ? k - 1 : k, r = j + 1 < b ? k + 1 : k;
      const dx = (z[r] - z[l]) / (r - l), dy = b * (z[d] - z[u]) / (d - u);
      return {i, j, dx, dy, size: Math.hypot(dx, dy)};
    });
  }

  // A log transform is increasing in each share. Averages of unequal
  // distributions can switch places. Keep adjacent depth bands fixed and
  // count only gaps greater than 5% of the larger mean at BOTH endpoints.
  function reversals(m, b) {
    const pairs = [];
    const gap = (x, y) => Math.max(x,y) > 0 ? (x-y)/Math.max(x,y) : 0;
    for (let k = 0; k < b*(b-1); k++) {
      const low = gap(m.values.Log1k[k],m.values.Log1k[k+b]);
      const high = gap(m.values.Log100k[k],m.values.Log100k[k+b]);
      if (low*high < 0 && Math.min(Math.abs(low),Math.abs(high)) > .05) pairs.push(k);
    }
    return pairs;
  }

  function surfaces(data, order, method, variation, raw, stencil, fraction, movement) {
    const m = data.orders[order], b = data.b;
    const weights = m.raw.map((_, k) => m.cells[Math.floor(k/b)] * m.genes[k%b]);
    const signed = method.startsWith("Pearson") || (method === "Active" && data.signed);
    const layer = (title, values, scale, color, on, residual = false) => {
      const heights = values.map(x => x / (scale || 1));
      return {title, values, scale:scale || 1, heights, color, on, residual, level: islands(heights, b, fraction)};
    };
    if (variation) {
      const ratio = m.deviation.map((x, k) => x / m.reference[k]);
      return [layer("Spread ÷ shuffle", ratio, 1, normColor, true)];
    }
    if (movement) {
      const from = movement === "mapMovement" ? "Gene-only" : "Raw";
      const values = m.fit[movement].map(x => x > movementTolerance ? x : 0);
      const z = layer("Shift from " + from, values,1,normColor,true);
      z.absolute = z.movement = true;
      z.level = islands(z.heights,b,fraction,true);
      return [z];
    }
    const v = m.values[method];
    if (method === "Terrain" || method === "GeneFit") {
      // Common absolute units. Never normalize away a difference between the two surfaces.
      const a = layer("Raw",m.raw,1,rawColor,raw);
      const z = layer(method === "Terrain" ? "scTerrain" : "Gene-only",v,1,normColor,stencil);
      a.absolute = z.absolute = true;
      return [a,z];
    }
    return [layer("Raw", m.raw, mean(m.raw, weights), rawColor, raw),
            layer("Stencil", v, signed ? 1 : mean(v, weights), normColor, stencil, signed)];
  }

  function draw(canvas, layers, opts) {
    const w = canvas.clientWidth;
    if (!w) return [];
    const {b, angle, linear, flat, pin, lines, vectors, pair} = opts;
    const show = layers.filter(v => v.on);
    const signed = show.some(v => v.residual);
    const small = w < 460;
    const lift = !flat && show.length === 2 ? (opts.lift ?? Number(!!opts.stacked)) : 0;
    const stacked = lift === 1, apart = lift > 0;
    const vertical = flat && w < 490 && show.length > 1;
    const compact = small ? 330 : 375;
    const expanded = Math.max(470, Math.min(590, Math.round(345+w*.31)));
    const h = flat ? (vertical ? 540 : 340) : Math.round(compact+(expanded-compact)*lift);
    const ratio = Math.min(3, window.devicePixelRatio || 1);
    canvas.style.height = h + "px";
    canvas.width = Math.round(ratio*w);
    canvas.height = Math.round(ratio*h);
    const c = canvas.getContext("2d");
    c.scale(ratio, ratio);
    c.lineCap = c.lineJoin = "round";
    const points = [];
    const n = b - 1;
    const f = linear ? x => x : compress, inv = linear ? x => x : expand;
    // Keep the UMI-equivalent ruler fixed as the researcher toggles either layer.
    const max = Math.max(...(layers[0].absolute ? layers : show).map(z => magnitude(z.heights)));
    const limits = new Map(layers.map(z => [z,signed ? magnitude(z.heights) : max]));
    const limit = z => limits.get(z);
    const toCoord = k => [k % b, Math.floor(k/b)];
    const stroke = (path, color, width = 1, fill = null) => {
      c.beginPath();
      c.moveTo(...path[0]);
      for (let k = 1; k < path.length; k++) c.lineTo(...path[k]);
      if (fill) {
        c.closePath();
        c.fillStyle = fill;
        c.fill();
      }
      if (color) {
        c.strokeStyle = color;
        c.lineWidth = width;
        c.stroke();
      }
    };
    const label = (s, x, y, color = ink, align = "center", bold = false, size = 12) => {
      c.font = (bold ? "600 " : "") + size + "px -apple-system, Arial, sans-serif";
      c.textAlign = align;
      c.textBaseline = "middle";
      c.fillStyle = color;
      c.fillText(s, x, y);
    };
    const dot = ([x,y], selected, color) => {
      c.beginPath();
      c.arc(x, y, selected ? 5.4 : 2.3, 0, 2*Math.PI);
      c.fillStyle = selected ? "#ffda49" : color;
      c.fill();
      if (selected) {
        c.lineWidth = 1.7;
        c.strokeStyle = ink;
        c.stroke();
      }
    };
    if (!show.length) {
      label("Select a layer to see the surface.", w/2, h/2, ink, "center", true);
      return points;
    }
    // Vertical coordinates share the same positive ruler except for signed residuals.
    const sin = Math.sin(angle), cos = Math.cos(angle);
    const pad = small ? 45 : 61;
    const width = (w - 2*pad) / (cos + Math.abs(sin));
    // A second zero plane is a display translation, independent of counts and
    // the selected point. Identical surfaces must be exact vertical translates.
    const gap = small ? 43 : 51;
    const windowHeight = (h - 88 - lift*(gap+6)) / (1+lift);
    const extent = lift*windowHeight*.32 + (1-lift)*compact*(small ? .21 : .27);
    const depth = extent / (cos + Math.abs(sin));
    const frames = new Map(layers.map(layer => {
      const lifted = apart && layer === layers[1];
      const floor = h - 54 - extent/2 - (lifted ? lift*(windowHeight + gap) : 0);
      const split = signed && (!stacked || layer.residual);
      const rise = (windowHeight - extent) / (split ? 2 : 1);
      return [layer,{floor, rise, zero:split ? floor - rise : floor}];
    }));
    function project(x, y, z, layer) {
      const {zero,rise} = frames.get(layer);
      const j = x/n - .5, i = y/n - .5;
      return [w/2 + width*(j*cos + i*sin),
              zero + depth*(i*cos - j*sin) - rise*f(z)/f(limit(layer))];
    }
    const base = (x, y, layer = layers[0]) => {
      const {floor,zero} = frames.get(layer);
      const p = project(x, y, 0, layer);
      return [p[0], p[1] + floor - zero];
    };
    function ruler(layer, right) {
      const {floor,rise,zero} = frames.get(layer);
      const side = right ? 1 : -1, x = right ? w-6 : 6;
      const align = right ? "right" : "left";
      const color = signed || apart ? layer.color : ink;
      const title = signed ? (layer.residual ? "Residual" : "Raw ÷ mean") :
        (layer.movement ? "Mean |shift|" : layer.absolute ? "Mean count" : layers.length === 1 ? "Variance ÷ shuffle" : "Height ÷ mean");
      if (stacked) {
        const top = floor + extent/2 - windowHeight - 23;
        const name = layer === layers[0] ? "Raw counts" :
          layer.absolute ? layer.title + " fit" : "Stencil";
        const unit = layer.residual ? "signed residual" : layer.absolute ? "mean count" : "height ÷ mean";
        const value = (layer.absolute ? fitNumber : number)(layer.heights[pin]) +
          (layer.residual || layer.absolute ? "" : "×");
        label(name, 12, top, layer.color, "left", true, small ? 13 : 15);
        label(unit, w/2, top, ink, "center", false, small ? 10.5 : 12);
        label(value, w-12, top, layer.color, "right", true, small ? 12 : 14);
      } else {
        const caption = apart ? layer.title + (layer.absolute ? " · counts" : " ÷ mean") : title;
        label(caption, x, 12, color, align, true, small ? 11 : 12);
      }
      const start = layer.residual ? -1 : 0;
      const pos = right ? w-pad+5 : pad-5;
      stroke([[pos,zero-rise], [pos,zero-start*rise]], "#92aba9");
      for (let a = start; a < 1.01; a += (signed || small ? .5 : .25)) {
        const y = zero - a*rise;
        stroke([[pos,y], [pos + 4*side,y]], ink);
        const v = inv(a * f(limit(layer)));
        const s = v !== 0 && (Math.abs(v) < (layer.absolute ? .0001 : .01) || Math.abs(v) >= 1000) ?
          v.toExponential(0) : String(+v.toPrecision(layer.movement ? (small ? 1 : 2) : 2));
        label(s + (layer.residual || layer.absolute ? "" : "×"), pos + 7*side, y, color, right ? "left" : "right", false, 11);
      }
    }
    function axis(p, q, dir, title) {
      const dx = q[0]-p[0], dy = q[1]-p[1], len = Math.hypot(dx,dy);
      const u = -dir*dy/len, v = dir*dx/len;
      stroke([p,q], ink);
      const step = Math.max(1, Math.ceil(21*n/len));
      for (let i = 0; i <= n; i++) {
        if (i !== n && (i % step || (i && n - i < step))) continue;
        const x = p[0] + i*dx/n, y = p[1] + i*dy/n;
        stroke([[x,y], [x+4*u,y+4*v]], ink);
        // Separate the two tick labels that share the near corner.
        const shift = title === "Genes" ?
          (i === 0 && sin > 0 ? 7 : i === n && sin <= 0 ? -7 : 0) :
          i === n ? (sin > 0 ? -7 : 7) : i === 0 ? (sin > 0 ? 9 : -9) : 0;
        label(i+1, x+13*u+shift, y+13*v, ink, "center", false, 11);
      }
      c.save();
      c.translate((p[0]+q[0])/2 + 28*u, (p[1]+q[1])/2 + 28*v);
      let rotation = Math.atan2(dy,dx);
      if (rotation > Math.PI/2) rotation -= Math.PI;
      c.rotate(rotation);
      label(title, 0, 0, ink, "center", true, 11);
      c.restore();
    }
    if (!flat) {
      const floors = apart ? layers : [layers[0]];
      for (const layer of floors) {
        const footing = (x,y) => base(x,y,layer);
        const tint = layer.color === rawColor ? "#fdf6ef" : "#ecf6f4";
        if (stacked) stroke([[0,0],[0,n],[n,n],[n,0]].map(p=>footing(...p)),null,0,tint);
        for (let k = 0; k <= n; k++) {
          const grid = stacked ? layer.color+"25" : apart ? layer.color+"19" : "#d5e5e1";
          stroke([footing(0,k), footing(n,k)],grid,.8);
          stroke([footing(k,0), footing(k,n)],grid,.8);
        }
        if (signed && (!stacked || layer.residual)) {
          const plane = [[0,0],[0,n],[n,n],[n,0]].map(p => project(...p, 0, layer));
          stroke(plane, "#839b9a", 1, "#ccdedc44");
        }
      }
      axis(base(0,n), base(n,n), 1, "Genes");
      const near = sin > 0 ? 0 : n;
      axis(base(near,0), base(near,n), sin > 0 ? 1 : -1, "Cells");
      if (stacked) {
        for (const layer of layers) ruler(layer, false);
      } else if (apart) {
        ruler(layers[0],false);
        ruler(layers[1],true);
      } else {
        ruler(signed ? layers[1] : show[0], false);
        if (signed && layers[0].on) ruler(layers[0], true);
      }
    }

    for (const [index, layer] of show.entries()) {
      const {heights, color, level} = layer;
      const cw = vertical ? w : w/show.length;
      const ch = vertical ? h/show.length : h;
      const size = Math.max(1, Math.min(cw-62, ch-80) / b);
      const cx = vertical ? w/2 + 10 : (index+.5)*cw + 10;
      const cy = vertical ? (index+.5)*ch : h/2;
      const pos = (x, y, z) => flat ?
        [cx + (x-n/2)*size, cy + (y-n/2)*size] : project(x, y, z, layer);
      const cell = k => pos(...toCoord(k), heights[k]);
      const q = n*steps + 1;
      const mesh = drape(layer.values,b).map(z => z/layer.scale);
      const node = k => pos((k%q)/steps, Math.floor(k/q)/steps, mesh[k]);
      const column = Array.from({length:q}, (_,i) => node(i*q+(pin%b)*steps));
      const segments = lines && level.above ? contours(mesh.map(f),q,f(level.cut)) : [];
      const lineColor = color === rawColor ? "#733414" : "#0e3656";
      if (!flat) {
        for (const segment of segments) stroke(segment.map(p => base(...p, layer)),lineColor+"8a",1.5);
      }
      const order = heights.map((_,k) => k).sort((a,b1) =>
        (Math.floor(a/b)-Math.floor(b1/b))*cos - (a%b-b1%b)*sin);
      if (flat) {
        label(layer.title, cx, cy - size*b/2 - 21, color, "center", true);
        for (let k = 0; k < b; k++) {
          label(k+1, pos(k,0)[0], cy+size*b/2+11, ink, "center", false, 11);
          label(k+1, cx-size*b/2-10, pos(0,k)[1], ink, "center", false, 11);
        }
        label("Genes", cx, cy+size*b/2+26, ink, "center", true, 11);
        c.save();
        c.translate(cx-size*b/2-25, cy);
        c.rotate(-Math.PI/2);
        label("Cells", 0, 0, ink, "center", true, 11);
        c.restore();
      }
      for (const k of order) {
        const [j,i] = toCoord(k), p = cell(k);
        const tone = heights[k] < 0 ? lowColor : color;
        points.push({k, p});
        if (flat) {
          c.save();
          c.fillStyle = tone;
          c.globalAlpha = .05 + .85*Math.abs(f(heights[k])/f(limit(layer)));
          c.fillRect(p[0]-size/2, p[1]-size/2, size, size);
          c.restore();
        } else if (show.length === 1) {
          stroke([pos(j,i,0),p], tone + "3a", .8);
        }
      }
      if (!flat) {
        const points3d = mesh.map((_,k) => node(k));
        const wire = show.length === 2 && !apart && layer === layers[0];
        const overlay = show.length === 2 && !apart;
        triangles(q,(a,b,c) => {
          const mean = (mesh[a]+mesh[b]+mesh[c])/3;
          const tone = mean < 0 ? lowColor : color;
          const shade = Math.min(1, Math.abs(f(mean) / f(limit(layer))));
          const alpha = apart ? Math.round(40+(stacked ? 104 : 63)*shade).toString(16) :
            wire ? "08" : overlay ? "45" : "36";
          stroke([points3d[a],points3d[b],points3d[c]], null, 0, tone + alpha);
        });
        for (let i=0; i<q; i+=steps) {
          const line = color + (apart ? "b0" : overlay ? "89" : "bd");
          stroke(points3d.slice(i*q,(i+1)*q),line,1);
          stroke(Array.from({length:q},(_,j) => points3d[j*q+i]),line,1.1);
        }
        if (apart && !opts.slice) {
          stroke(column,"#ffffffef",5.5);
          stroke(column,color,3.1);
          const here = cell(pin);
          const foot = base(pin%b,Math.floor(pin/b),layer);
          c.setLineDash([3,4]);
          stroke([here,foot],color+"aa",1.35);
          c.setLineDash([]);
        }
      }
      if (lines) {
        for (const segment of segments) {
          const path = segment.map(pair => pos(...pair, level.cut));
          stroke(path, "#ffffffdb", 4);
          stroke(path, lineColor, 2);
        }
      }
      if (opts.slice && (apart || layer === show[show.length-1])) {
        stroke(column, "#fff", 5);
        stroke(column, sliceColor, 2.8);
        const start = Math.min(Math.floor(pin/b),b-2)*steps;
        stroke(column.slice(start,start+steps+1), ink, 3.5);
      }
      for (const k of order) {
        const high = lines && level.above && heights[k] >= level.cut;
        if (!flat || high || (opts.slice && k%b === pin%b)) {
          const tone = heights[k] < 0 ? lowColor : color;
          dot(cell(k), false, high ? ink : tone);
        }
      }
      if (vectors && (flat || apart || layer === show[show.length-1])) {
        const grad = gradients(heights, b, f);
        const maxSlope = Math.max(...grad.map(x => x.size));
        // Lift the endpoints onto the same triangle as the drawn surface.
        // Interpolate in displayed height because compression precedes projection.
        const lift = (x,y) => {
          const u = x*steps, v = y*steps;
          const j = Math.min(q-2,Math.floor(u)), i = Math.min(q-2,Math.floor(v));
          const a = u-j, b = v-i, k = i*q+j;
          const h = (1-Math.max(a,b))*f(mesh[k]) + Math.min(a,b)*f(mesh[k+q+1]) +
            (a >= b ? (a-b)*f(mesh[k+1]) : (b-a)*f(mesh[k+q]));
          return {p:pos(x,y,inv(h)),h};
        };
        for (const g of grad) {
          if (g.size <= .015*maxSlope) continue;
          const factor = .38 * Math.sqrt(g.size/maxSlope) / g.size;
          const point = t => {
            const x = g.j + t*factor*g.dx, y = g.i + t*factor*g.dy;
            if (flat) return {p:pos(x,y,0),h:t};
            const clip = v => Math.max(0,Math.min(n,v));
            return lift(clip(x),clip(y));
          };
          const start = point(-1), end = point(1);
          // At a kink the finite-difference arrow can cross a local peak.
          if (!(end.h > start.h)) continue;
          const [x,y] = end.p, p = start.p;
          const len = Math.hypot(x-p[0], y-p[1]);
          if (len < 5) continue;
          const head = Math.min(4,len*.35);
          const u = (x-p[0])/len*head, v = (y-p[1])/len*head;
          const path = [p,[x,y],[x-u+.6*v,y-v-.6*u],[x,y],[x-u-.6*v,y-v+.6*u]];
          stroke(path, "#ffffffdd", 3);
          stroke(path, ink, 1.35);
        }
      }
      if (pair) {
        const [x, y] = cell(pin + b);
        const start = Math.floor(pin/b)*steps, interval = column.slice(start,start+steps+1);
        stroke(interval, "#ffffffec", 5);
        stroke(interval, ink, 2);
        c.beginPath();
        c.arc(x, y, 6.2, 0, 2*Math.PI);
        c.fillStyle = "#ffffff";
        c.fill();
        c.strokeStyle = ink;
        c.lineWidth = 2;
        c.stroke();
      }
      dot(cell(pin), true, ink);
    }
    // A broad orange line can sit directly under the fitted surface. Redraw its
    // dashed outline for the selected gene group, so an overlap remains visible.
    if (!apart && !flat && show.length === 2 && layers[0].absolute) {
      const j = pin % b;
      const spine = l => sample(Array.from({length:b}, (_,i) => l.values[i*b+j]))
        .map((v,i) => project(j,i/steps,v,l));
      stroke(spine(layers[0]),"#ffffffd9",5);
      stroke(spine(layers[0]),rawColor,4);
      stroke(spine(layers[1]),normColor,2.6);
      c.setLineDash([4,6]);
      stroke(spine(layers[0]),rawColor,2.5);
      c.setLineDash([]);
      const spot = layer => project(j,Math.floor(pin/b),layer.values[pin],layer);
      const rawPoint = spot(layers[0]);
      c.beginPath();
      c.arc(...rawPoint,8.2,0,2*Math.PI);
      c.strokeStyle=rawColor;
      c.lineWidth=2;
      c.stroke();
      dot(spot(layers[1]),true,ink);
    }
    return points;
  }

  // Cut through one original gene column. Both surface passes agree on this
  // line. The slice and equation use its original units, even in compressed 3D.
  function drawSlice(canvas,values,row,start,color,pair,observed = []) {
    const w = canvas.clientWidth, h = 208;
    if (!w) return;
    const ratio = Math.min(3,window.devicePixelRatio || 1);
    canvas.width = Math.round(w*ratio);
    canvas.height = Math.round(h*ratio);
    const ctx = canvas.getContext("2d");
    ctx.scale(ratio,ratio);
    const n = values.length-1;
    const low = Math.min(0,...values,...observed), high = Math.max(0,...values,...observed) || (low < 0 ? 0 : 1);
    const x = i => 68+i*(w-85)/n;
    const y = v => 16+(high-v)*(h-66)/(high-low);
    const line = (points,stroke,width) => {
      ctx.beginPath();
      ctx.moveTo(...points[0]);
      for (const point of points.slice(1)) ctx.lineTo(...point);
      ctx.lineWidth = width;
      ctx.strokeStyle = stroke;
      ctx.stroke();
    };
    const label = (text,u,v,align) => {
      ctx.font = "12px -apple-system, Arial, sans-serif";
      ctx.fillStyle = ink;
      ctx.textAlign = align;
      ctx.textBaseline = "middle";
      ctx.fillText(text,u,v);
    };
    ctx.fillStyle = "#e3edf1";
    ctx.fillRect(x(start),16,x(start+1)-x(start),h-66);
    const ticks = low<0 && high>0 ? [low,0,high] : [low,(low+high)/2,high];
    let last = Infinity;
    for (const tick of ticks) {
      line([[x(0),y(tick)],[x(n),y(tick)]], tick === 0 ? "#899fa7" : "#cfdcdf",1);
      if (last-y(tick)<15) continue;
      label(String(+tick.toPrecision(3)), x(0)-7,y(tick),"right");
      last = y(tick);
    }
    const count = 32;
    const curve = sample(values,count).map((v,k) => [x(k/count), y(v)]);
    line(curve,observed.length ? normColor : sliceColor,2.6);
    line(curve.slice(start*count,(start+1)*count+1),observed.length ? normColor : ink,3.5);
    if (observed.length) {
      ctx.setLineDash([5,4]);
      line(sample(observed,count).map((v,k) => [x(k/count),y(v)]),rawColor,2);
      ctx.setLineDash([]);
      observed.forEach((v,i) => {
        ctx.beginPath();
        ctx.arc(x(i),y(v),i===row ? 7.5 : 5,0,2*Math.PI);
        ctx.strokeStyle=rawColor;
        ctx.lineWidth=1.65;
        ctx.stroke();
      });
    }
    values.forEach((v,i) => {
      const selected = i===row || (pair && i===row+1);
      ctx.beginPath();
      ctx.arc(x(i),y(v),selected ? 5.4 : 3.6,0,2*Math.PI);
      ctx.fillStyle = selected ? (i===row ? "#ffda49" : "#fff") : color;
      ctx.fill();
      ctx.lineWidth = selected ? 1.7 : 1;
      ctx.strokeStyle = selected ? ink : "#fff";
      ctx.stroke();
      label(i+1,x(i),h-33,"center");
    });
    label("Cell group",(x(0)+x(n))/2,h-12,"center");
  }

  // A signed cross-section on its own linear ruler. The distance between
  // display planes and the 3D height transform never enter the difference.
  function countGaps(m, b, col, method) {
    return m.cells.map((_,row) => {
      const idx = row*b + col;
      const delta = m.values[method][idx] - m.raw[idx];
      return Math.abs(delta) <= movementTolerance ? 0 : delta;
    });
  }
  function drawGap(canvas, values, selected) {
    const w = canvas.clientWidth, h = 152;
    if (!w) return;
    const ratio = Math.min(3, window.devicePixelRatio || 1);
    canvas.width = Math.round(w*ratio);
    canvas.height = Math.round(h*ratio);
    const c = canvas.getContext("2d");
    c.scale(ratio,ratio);
    const high = Math.max(...values.map(Math.abs));
    const top = high ? Math.ceil(10*high/10**Math.floor(Math.log10(high))) *
      10**(Math.floor(Math.log10(high))-1) : 0;
    const fmt = t => top && (top < .001 || top >= 1000) ? t.toExponential(1) : String(+t.toPrecision(2));
    const term = fmt(top);
    c.font = "11px -apple-system, Arial, sans-serif";
    c.textBaseline = "middle";
    const x0 = Math.ceil(c.measureText("−"+term).width)+10;
    const step = (w-8-x0)/values.length;
    const mid = 59, rise = 45;
    c.fillStyle = "#fff1be";
    c.fillRect(x0+step*selected+1,4,step-2,125);
    c.textAlign = "right";
    for (const a of (top ? [-1,0,1] : [0])) {
      const y = mid-a*rise;
      c.fillStyle = a ? "#cfdddf" : "#55727d";
      c.fillRect(x0, y-.5, w-x0-6, 1);
      c.fillStyle = ink;
      c.fillText(a===0 ? "0" : (a===1 ? "+" : "−")+term,x0-5,y);
    }
    const width = Math.min(26,step*.59);
    c.textAlign = "center";
    values.forEach((v,k) => {
      const x = x0+step*(k+.5);
      c.fillStyle = v > 0 ? normColor : lowColor;
      if (v && top) c.fillRect(x-width/2,mid,width,-v/top*rise);
      c.font = (k===selected ? "bold " : "")+"11px -apple-system, Arial, sans-serif";
      c.fillStyle = ink;
      c.fillText(k+1,x,120);
    });
    c.font = "600 11px -apple-system, Arial, sans-serif";
    c.fillText("Cell group",(w+x0)/2,141);
  }

  function mount(root) {
    const data = JSON.parse(root.dataset.landscape);
    const b = data.b;
    const ui = Object.fromEntries([...root.querySelectorAll("[data-nl]")].map(el => [el.dataset.nl, el]));
    const on = key => ui[key].checked;
    const hide = (element, value) => { element.hidden = value; };
    const set = (key, message) => {
      if (ui[key].textContent !== message) ui[key].textContent = message;
    };
    let hits = [], tracing = false;
    const bars = {};
    if (data.technical) {
      const high = Math.max(...Object.values(data.risk)) || 1;
      for (const [method, value] of Object.entries(data.risk)) {
        const button = document.createElement("button");
        button.type = "button";
        const caption = document.createElement("span");
        caption.textContent = names[method];
        const track = document.createElement("span");
        track.className = "nl-track";
        const fill = document.createElement("span");
        fill.style.width = (100*value/high) + "%";
        track.append(fill);
        const score = document.createElement("span");
        score.textContent = percent(value);
        button.append(caption, track, score);
        button.addEventListener("click", () => {
          ui.method.value = method;
          if (ui.view.value === "variation") ui.view.value = "relief";
          ui.stencil.checked = true;
          update(true);
        });
        ui.bars.append(button);
        bars[method] = button;
      }
    }
    function update(focus = false) {
      const method = ui.method.value, order = ui.order.value;
      const m = data.orders[order];
      const variation = ui.view.value === "variation", flat = ui.view.value === "map";
      const showChoice = method === "Terrain" && !variation;
      if (ui.movement) hide(ui.movement.parentNode,!showChoice);
      const movement = showChoice && ui.movement?.value !== "fitted" ? ui.movement.value : "";
      const from = movement === "mapMovement" ? "gene-only estimates" : "observed counts";
      const compare = !variation && (on("stencil") || !!movement);
      const risk = data.technical && compare && Object.hasOwn(names, method);
      const fittedCounts = method === "Terrain" || method === "GeneFit";
      const fitView = compare && (fittedCounts || method === "TerrainLog");
      const fitMode = !variation && (fittedCounts || method === "TerrainLog");
      if (ui.fitPanel) hide(ui.fitPanel,!fitView);
      if (ui.fixedPanel) hide(ui.fixedPanel,fitMode);
      const name = ui.method.selectedOptions[0].textContent;
      const signed = method.startsWith("Pearson") || (method === "Active" && data.signed);
      const layers = surfaces(data, order, method, variation, on("raw"), on("stencil"), +ui.cut.value/100, movement);
      const shown = layers.filter(x => x.on);
      const canArrange = !flat && shown.length === 2;
      const space = +ui.lift.value/100;
      // Signed residuals use a different ruler. Only the two explicit layouts apply.
      const lift = canArrange ? (signed && space>0 ? 1 : space) : 0;
      const stacked = lift>0;
      hide(ui.arrange,!canArrange);
      hide(ui.lift,signed);
      ui.lift.setAttribute("aria-valuetext", !lift ? "True overlay" : lift===1 ? "Stacked" : ui.lift.value+" percent of display separation");
      ui.stack.setAttribute("aria-pressed",String(lift===1));
      ui.overlay.setAttribute("aria-pressed",String(lift===0));
      set("spacing",stacked ? (signed ? "Separate rulers for raw counts and residuals." : "Slide the surfaces apart. The gap is for viewing only.") :
        signed ? "The two rulers have different units." :
        fittedCounts ? "Shared zero. Similar heights can hide one another." : "Both surfaces start at the same zero.");
      const plotGap = fittedCounts && canArrange;
      if (ui.gap) hide(ui.gap, !plotGap);
      if (data.technical) {
        const partition = data.spread[method];
        hide(ui.spread, !compare || !partition);
        if (partition && compare) {
          const { initial, centers, added } = partition, total = centers + added;
          const limit = Math.max(initial, total) || 1;
          const relative = v => (100*v/initial).toFixed(1) + "%";
          set("spreadName", name + " · average variance per gene");
          for (const [node, v] of [["original", initial], ["centers", centers], ["added", added]])
            ui[node].style.width = (100*v/limit) + "%";
          if (initial > 1e-25) {
            set("originalLabel", "100%");
            set("afterLabel", relative(total));
            set("spreadText", relative(centers) + " from differences in expected heights plus " +
              relative(added) + " from new sampling noise. Both use the original variance as 100%.");
          } else {
            set("originalLabel", number(initial));
            set("afterLabel", number(total));
            set("spreadText", "The starting variance is close to zero. Values are in squared height units. " +
              number(centers) + " comes from expected heights and " + number(added) + " from new sampling noise.");
          }
        }
      }
      hide(ui.raw.parentNode, variation || !!movement);
      hide(ui.stencil.parentNode, variation || !!movement);
      hide(ui.method.parentNode, variation);
      hide(ui.camera, flat);
      hide(ui.cutLabel, !on("lines"));
      for (const [key, button] of Object.entries(bars))
        button.setAttribute("aria-pressed", String(compare && method === key));
      set("percent", ui.cut.value + "%");
      // Label the exact raw-count ranks. Cell depth includes genes hidden by the display filter.
      const countUnit = data.technical ? "UMIs" : "counts";
      const genes = ["both","genes"].includes(order) ?
        "total " + countUnit + " across " + count(data.n) + " displayed cells, low to high" : "file order";
      const cells = ["both","cells"].includes(order) ?
        "total " + countUnit + " across all " + count(data.measured) + " measured genes, low to high" : "file order";
      const tie = order === "file" ? "" : " Equal totals keep file order and can span multiple groups.";
      set("geneOrder", "Gene groups 1–" + b + " · " + genes + ".");
      set("cellOrder", "Cell groups 1–" + b + " · " + cells + ".");
      set("readOrder", (flat ? "Read genes across and cells down." : "Follow the numbered axes from 1 to " + b + " as you rotate.") + tie);
      set("heightKey", movement ? "Height is the average absolute change from " + from + " in counts per stack." :
        variation ? "Height compares observed variation with a shuffle." :
        "Each block averages one group of cells and one group of genes, including zero counts.");
      const change = movement || !compare ? layers[0].heights : risk ? m.contribution[method] :
        signed ? layers[1].heights.map(Math.abs) :
          layers[0].heights.map((v,i) => Math.abs(v - layers[1].heights[i]));
      const empty = !!movement && layers[0].level.above === 0;
      const biggest = change.indexOf(Math.max(...change));
      ui.find.disabled = empty || !shown.length;
      ui.cut.disabled = empty;
      const canTrace = !variation && on("stencil") && method.startsWith("Log") &&
        (order === "both" || order === "cells");
      hide(ui.cross, !canTrace);
      const pairs = canTrace ? reversals(m,b) : [];
      hide(ui.trace, !pairs.length);
      set("crossCount", pairs.length + " of " + b*(b-1) + " comparisons reverse between 1,000 and 100,000 " +
        "with a gap above 5% of the taller mean at each target.");
      if (focus || !pairs.length || !ui.cross.open) tracing = false;
      if (focus && !empty) {
        ui.row.value = 1 + Math.floor(biggest/b);
        ui.col.value = 1 + biggest%b;
      }
      const i = +ui.row.value - 1, j = +ui.col.value - 1, k = i*b+j;
      set("find", movement ? "Largest movement" : risk ? "Largest contribution" : variation ? "Highest ratio" : !compare ? "Highest raw mean" :
        signed ? "Largest residual" : fittedCounts ? "Largest mean gap" : "Largest change");
      const lines = on("lines");
      const pair = tracing && pairs.includes(k);
      set("trace", !pair ? "Trace a pair" :
          method === "Log1k" ? "Switch to log 100,000" : "Switch to log 1,000");
      let comparison = "";
      if (pair) {
        const group = (idx, marker) => {
          const r = Math.floor(idx/b);
          const area = m.cells[r]*m.genes[j];
          return "Cell group " + (r+1) + " (" + marker + ") has " + count(m.cells[r]) +
            " cells and " + count(m.detected[idx]) +
            " occupied stacks of " + count(area) + " (" + percent(100*m.detected[idx]/area) +
            "), a mean share of " + number(1e6*m.values.Equal[idx]) +
            " per million and a mean log height of " + number(m.values[method][idx]) + ". ";
        };
        const taller = m.values[method][k] > m.values[method][k+b] ? i+1 : i+2;
        comparison = "Cell group " + taller + " is taller at " + name + " for gene group " + (j+1) + ". " +
          group(k,"yellow dot") + group(k+b,"white circle") +
          "As the target grows, how often a gene is detected matters more to the average. The counts stay fixed.";
      }
      set("crossDetail", comparison);
      const active = shown[shown.length-1];
      hide(ui.slice, !active);
      const thisLayer = movement ? "Movement from " + from : variation ? "Variance ÷ shuffle" : compare ? name : "Raw counts";
      const unitsY = movement ? "mean absolute count change" : variation ? "ratio to shuffled variance" :
        !compare ? "mean raw count" : method === "Equal" ? "mean share (0 to 1)" :
        signed ? "mean signed residual" : fittedCounts ? "mean fitted count" : "mean transformed height";
      const lineOrder = "Fix gene group " + (j+1) + " of " + b + " (" + genes + "). Left to right, cell groups 1–" + b + " · " + cells + "." + tie;
      set("sliceTitle", "Follow gene group " + (j+1) + " across cell groups");
      if (ui.slice.open && active) {
        const values = m.cells.map((_,r) => active.values[r*b+j]);
        const start = Math.min(i,b-2);
        const coefficients = cubics(values)[start];
        const fmt = v => String(+v.toPrecision(8));
        const powers = ["","t","t²","t³"];
        set("sliceGuide", thisLayer + " · " + lineOrder + " Up · " + unitsY + " in original units. The dots are block values. " +
          "The curve estimates heights between groups." +
          (fittedCounts && shown.length === 2 ? " Orange dashes show raw counts. The solid teal line and the equation use the fitted counts." : ""));
        set("interval", "Cell group " + (start+1) + " starts the shaded interval at t = 0 (height " +
          number(values[start]) + "). Cell group " + (start+2) + " ends it at t = 1 (height " +
          number(values[start+1]) + ").");
        set("equation", "Height ≈ " + coefficients.map((c,k) =>
          (k ? (c<0 ? " − " : " + ") : "") + fmt(k ? Math.abs(c) : c) + powers[k]).join(""));
        set("midpoint",fmt(evaluate(coefficients,.5)));
        const observed = fittedCounts && shown.length === 2 ? m.cells.map((_,r) => m.raw[r*b+j]) : [];
        ui.profile.setAttribute("aria-label",ui.sliceGuide.textContent + " Heights by cell group " +
          values.map(number).join(", ") + (observed.length ? ". Observed " + observed.map(number).join(", ") : ""));
        drawSlice(ui.profile,values,i,start,active.color,pair,observed);
      }
      if (plotGap && ui.gap) {
        const delta = countGaps(m,b,j,method);
        const fmt = v => (v>0 ? "+" : "") + number(v);
        set("gapTitle","Change along gene group " + (j+1));
        set("gapGuide",lineOrder + " Fitted minus raw, in counts per stack. Above zero means the fitted count is higher.");
        set("gapReadout","Cell group " + (i+1) + "  ·  " + fmt(delta[i]) + " counts");
        ui.gapPlot.setAttribute("aria-label",ui.gapTitle.textContent+". "+ui.gapGuide.textContent+" "+
          delta.map((v,k) => "Cell group "+(k+1)+" "+fmt(v)).join(". "));
        drawGap(ui.gapPlot,delta,i);
      }
      hits = draw(ui.canvas, layers, {
        b, flat, lift, pin:k, pair, lines, slice:ui.slice.open, vectors:on("vectors"), linear:on("linear"),
        angle: Number(ui.angle.value) * Math.PI/180
      });
      const units = movement ? "Teal height measures individual movement. Zero means all the estimates match the " + from + "." : variation ? "1× matches the expected variance under shuffling." :
        fittedCounts ? ((on("raw") ? "Orange · recorded molecules. " : "") +
          (compare ? "Teal · estimated molecules at the same cell totals. " : "") +
          "One shared count scale." + (stacked ?
          " Both yellow dots mark the same block. The bold curves follow gene group " + (j+1) + "." : !flat && shown.length === 2 ?
          " The orange ring and yellow dot follow the same group. They overlap when the estimates are close." : "")) :
        signed && compare ? (flat ? "Purple marks negative residuals. Each layer uses its own color scale." :
          stacked ? "The top ruler shows signed residuals. Purple means below expectation. The lower ruler shows raw height divided by its mean." :
          "Left ruler · signed residuals. Purple means below expectation." +
            (on("raw") ? " Right ruler · raw height divided by its mean. The scales differ." : "")) :
          "Each height is divided by its own layer’s mean. 2× means twice that average.";
      const scaleText = layer => {
        const max = magnitude(layer.heights);
        return (layer.residual ? "−" + number(max) : "0") + " to " + number(max) +
          (layer.absolute ? " counts" : layer.residual ? " residual units" : "×");
      };
      const ramp = flat && !empty ? "Darker colors mean larger absolute heights. " +
        (shown.some(z => z.residual) ? shown.map(z => z.title + " · " + scaleText(z)).join(". ") :
        "Color range · " + scaleText({heights:(layers[0].absolute ? layers : shown).flatMap(z => z.heights),
          absolute:layers[0].absolute})) + ". " : "";
      const scale = on("linear") ? "Linear scale." : "Large heights are compressed for visibility.";
      const arrows = on("vectors") && active ?
        " Arrows show uphill direction on " + (flat ? "each map." : stacked ? "both layers." : "the " + active.title.toLowerCase() + " layer.") : "";
      const surface = flat ? "Tiles show block values. " : stacked ?
        "Dots are group means. Curves interpolate between them. " : "Dots mark block values. The curved surface estimates the gaps. ";
      set("legend", !shown.length ? "Both layers are hidden." : surface + ramp + units + " " + scale + arrows);
      const summary = shown.map(z => {
        const r = z.level;
        const island = r.groups === 1 ? "island" : "islands";
        return z.title + " ≥ " + number(r.cut) + (z.absolute ? " counts" : z.residual ? "" : "×") +
          " · " + r.above + " blocks in " + r.groups + " " + island;
      }).join("   /   ");
      set("islands", empty ? "No measurable movement above 10⁻¹² counts. No islands." :
        lines && shown.length ? summary + ". Count from the tallest down, including ties at the cutoff. Dark dots meet it." +
        (movement ? " Only changes above 10⁻¹² counts can join an island." : "") +
        (flat ? "" : " Pale lines on the floor trace the contours above.") : "");
      ui.canvas.setAttribute("aria-label", [ui.geneOrder,ui.cellOrder,ui.readOrder,ui.heightKey].map(el => el.textContent).join(" ") + (canArrange ? " " + ui.spacing.textContent : "") + " " + ui.legend.textContent + " " + ui.islands.textContent);
      set("methodTitle", variation ? "Where is there extra variation?" : thisLayer);
      let formula = formulas[method];
      if (method === "Active") formula = formulas[data.active] ||
        "These saved heights use the fitted log target of " + number(data.target) + ".";
      if (!formula) formula = "Scale each cell to " + name.split(" ")[1] +
        " counts and take log(1 + scaled count). A larger target lifts small nonzero counts farther from zero.";
      set("formula", movement ? "For each cell and gene, take the distance between its fitted count and its " +
        (movement === "mapMovement" ? "gene-only estimate. This isolates what the map added." : "raw count. This includes both the gene-only fit and the map.") +
        " Average those distances within each block." : variation ?
        "Subtract what each gene would receive at each cell’s depth. Compare the remaining variance with a shuffle that keeps all cell and gene totals fixed." :
        !shown.length ? "Select a layer to inspect block heights." :
        !compare ? "A stack counts molecules for one gene in one cell. Sorting both axes groups the most abundant genes and deepest cells together." : formula);
      const block = "Cell group " + (i+1) + ", gene group " + (j+1);
      const range = a => a[0] === a[1] ? count(a[0]) : count(a[0]) + "–" + count(a[1]);
      const scope = block + " · " + count(m.cells[i]) + " cells with " + range(m.depth[i]) +
        " counts each and " + count(m.genes[j]) + " genes with " + range(m.totals[j]) + " counts each across the sample.";
      const after = method === "Equal" ? percent(100*m.values[method][k]) : (fitView ? fitNumber : number)(m.values[method][k]);
      set("detail", scope + " Mean raw count " + (fitView ? fitNumber : number)(m.raw[k]) +
        (movement ? ". Mean movement " + number(change[k]) + " counts" :
          variation ? ". Mean raw variance " + number(m.variance[k]) : compare ? ". Mean stencil value " + after : "") + ".");
      const part = change[k];
      let note, why;
      if (!shown.length) {
        note = "Both layers are hidden.";
        why = "";
      } else if (variation) {
        note = block + " has " + number(part) + "× the reference variance. A high ratio cannot distinguish cell state from technical effects.";
        why = "Variance after subtracting the expected counts is " + number(m.deviation[k]) +
          ". Shuffling predicts " + number(m.reference[k]) + ". Their ratio gives the height.";
      } else if (!compare) {
        note = block + " averages " + number(m.raw[k]) + " counts per stack" +
          (fittedCounts ? "." : " (" + number(part) + "× the overall average).");
        why = count(m.detected[k]) + " of " + count(m.cells[i]*m.genes[j]) +
          " stacks contain a count. Taller blocks can reflect more captured molecules or a real difference in RNA.";
      } else if (fitView) {
        const v = m.fit;
        const obs = m.raw[k], base = m.values.GeneFit[k], fitted = m.values.Terrain[k];
        const peak = Math.max(obs,base,fitted) || 1;
        const signedNumber = x => Math.abs(x) <= 1e-12 ? "0" : (x > 0 ? "+" : "") + number(x);
        const asShare = value => number(10000*value) + " per 10,000";
        set("fitTitle",block);
        set("fitGuide","Mean counts per cell and gene" + (method === "TerrainLog" ? " before the log step" : "") +
          ". Top to bottom, observed, gene-only, then scTerrain. All three bars start at zero and use the same scale.");
        for (const [key,value] of [["rawBar",obs],["baseBar",base],["fitBar",fitted]]) {
          set(key+"Label",fitNumber(value));
          ui[key].style.width = (100*value/peak) + "%";
        }
        const diff = fitted-base;
        const effect = v.mapMovement[k];
        const primary = method === "GeneFit" ? base : fitted;
        const label = method === "GeneFit" ? "Gene-only" : "scTerrain";
        set("fitEffect",effect <= 1e-12 ?
          "For this group, the map left the gene-only estimates unchanged." :
          "Adding the map shifted the mean by " + signedNumber(diff) + " counts. Individual estimates moved " +
          number(effect) + " counts on average, ignoring direction.");
        // For a signed per-stack change u, its positive part is (|u| + u)/2.
        // Both means use every cell–gene position, including untouched stacks.
        const fromGene = movement === "mapMovement";
        const net = fromGene ? diff : primary-obs;
        const absolute = fromGene ? effect : method === "GeneFit" ? v.geneMovement[k] : v.movement[k];
        const up = absolute <= movementTolerance ? 0 : Math.max(0,(absolute+net)/2);
        const down = absolute <= movementTolerance ? 0 : Math.max(0,(absolute-net)/2);
        const extent = Math.max(up,down) || 1;
        set("splitTitle",method === "TerrainLog" ? "Which counts moved before the log?" :
          movement ? "How much moved in each direction?" : "Why can the surfaces overlap?");
        set("splitBasis", "From " + (fromGene ? "gene-only" : "observed") + " to " +
          (method === "GeneFit" ? "gene-only" : "scTerrain") + ". " +
          "Left shows decreases and right shows increases. Each side adds the shifts in one direction and divides by all " +
          count(m.cells[i]*m.genes[j]) + " stacks here.");
        set("higherLabel", "Up " + number(up));
        set("lowerLabel", "Down " + number(down));
        ui.higherShift.style.width = (100*up/extent) + "%";
        ui.lowerShift.style.width = (100*down/extent) + "%";
        set("splitNote",absolute <= 1e-12 ? "No measurable movement in this block." :
          "Subtract down from up to get the change in mean height (" + signedNumber(net) +
          " counts). Add them to get the average distance moved (" + number(absolute) + " counts).");
        ui.mapFocus.disabled = !movement && Math.max(...v.mapMovement) <= 1e-12;
        set("mapFocus",movement ? "Back to both surfaces" : "Where did the map matter most?");
        note = label + " changed the mean by " + signedNumber(primary-obs) + " counts. " +
          "The mean share moved from " + asShare(m.values.Equal[k]) + " to " +
          asShare(method === "GeneFit" ? v.geneShare[k] : v.fitShare[k]) + "." +
          (method === "TerrainLog" ? " After the log step the relative height gap on the plot is " +
            number(part) + "×. Each layer uses its own mean." : "");
        if (movement) note = "Individual stacks moved " + number(part) + " counts on average from the " + from +
          ". The mean height changed by " + signedNumber(fitted-(movement === "mapMovement" ? base : obs)) + " counts.";
        const selected = m.cells[i]*m.genes[j];
        const totalZeros = selected - m.detected[k];
        set("zeroBasis",count(totalZeros) + " of " + count(selected) + " stacks here recorded zero. " +
          "Gene-only above, scTerrain below. Each bar shows the share of that fit’s counts assigned to those stacks, from 0% to 100%.");
        const zeroBars = [["zeroBase", v.geneZero[k], base], ["zeroFit", v.givenZero[k], fitted]];
        const parts = zeroBars.map(([key,zeroAmount,total]) => {
          const value = assignedPercent(zeroAmount,total);
          set(key+"Label",value === null ? "No fitted counts" : percent(value));
          ui[key].style.width = (value === null ? 0 : value) + "%";
          const name = key === "zeroBase" ? "Gene-only" : "scTerrain";
          return value === null ? name + " had no fitted counts here." :
            name + " assigned " + fitNumber(zeroAmount*selected) + " of " + fitNumber(total*selected) + ".";
        });
        set("zeroDetail","In count equivalents, before any log step. " + parts.join(" "));
        why = "The gene-only fit gave the observation " + percent(100*v.weight0[k]) +
          " weight on average. With the map it was " + percent(100*v.weight[k]) + ". " +
          percent(100*v.weightChanged[k]) + " of these " + count(selected) + " cell–gene pairs changed weight. " +
          "Redistributing each cell’s remaining RNA share can also shift genes whose weights stayed fixed." +
          (totalZeros ? " The " + count(totalZeros) + " raw zeros here received an average of " +
          number(v.givenZero[k]*selected/totalZeros) + " count equivalents from scTerrain." : "");
      } else if (risk) {
        note = block + " contributes " + (part > 0 ? "+" : "") + number(part) +
          " percentage points to " + percent(data.risk[method]) + " for " + name +
          ". Contributions from all " + b*b + " blocks add to this estimate.";
        const loss = m.loss[method][k];
        why = count(m.single[k]) + " entries here contain one molecule. " +
          (signed ? "Sampling changes the expected size of residuals. Shifts of opposite signs can cancel." :
                    "A lone molecule disappears in about half the draws. The surviving height may not make up for that loss.") +
          " Before minus after, the expected change in mean height is " + number(loss) +
          ". Each gene’s contribution also accounts for its variation across cells.";
      } else if (method === "Equal") {
        note = "Equalizing cell totals changes this block by " + number(part) + " on the relative height scale.";
        why = "The mean share is unchanged in expectation under this sampling rule. Individual cells can still move a great deal.";
      } else {
        note = signed ? "Absolute mean residual in this block · " + number(part) :
          "Difference between the two relative heights · " + number(part) + "×.";
        why = method === "Active" ?
          "These are saved fitted values. Select a fixed setting to see the molecule-loss calculation when available." :
          "The shape alone cannot identify how much of a change is technical.";
      }
      set("finding", note);
      set("why", why);
    }
    root.addEventListener("change", e => {
      if (e.target.type === "range") return;
      if (e.target === ui.method) {
        ui.stencil.checked = true;
        if (ui.movement) ui.movement.value = "fitted";
      }
      if (e.target === ui.movement && ui.movement.value === "fitted")
        ui.stencil.checked = ui.raw.checked = true;
      if (e.target === ui.row || e.target === ui.col) tracing = false;
      // A camera or measurement change keeps the same stacks highlighted.
      // A new order changes membership, so pick an informative group again.
      update(e.target === ui.order || (e.target === ui.method && !data.terrain));
    });
    root.addEventListener("input", e => { if (e.target.type === "range") update(); });
    ui.stack.addEventListener("click", () => { ui.lift.value = "100"; update(); });
    ui.overlay.addEventListener("click", () => { ui.lift.value = "0"; update(); });
    ui.find.addEventListener("click", () => update(true));
    if (ui.mapFocus) ui.mapFocus.addEventListener("click", () => {
      if (ui.movement.value !== "fitted" && ui.method.value === "Terrain") {
        ui.movement.value = "fitted";
        ui.raw.checked = ui.stencil.checked = true;
        update();
        return;
      }
      ui.movement.value = "mapMovement";
      const values = data.orders[ui.order.value].fit.mapMovement;
      const k = values.indexOf(Math.max(...values));
      ui.row.value = Math.floor(k/b) + 1;
      ui.col.value = k%b + 1;
      ui.method.value = "Terrain";
      ui.raw.checked = ui.stencil.checked = true;
      tracing = false;
      update();
    });
    ui.compareBoth.addEventListener("click", () => {
      ui.order.value = "both";
      if (ui.movement) ui.movement.value = "fitted";
      ui.view.value = "relief";
      ui.raw.checked = ui.stencil.checked = true;
      update(true);
    });
    ui.slice.addEventListener("toggle", () => update());
    ui.cross.addEventListener("toggle", () => update());
    ui.trace.addEventListener("click", () => {
      const pairs = reversals(data.orders[ui.order.value],b);
      if (!pairs.length) return;
      const selected = (+ui.row.value - 1)*b + (+ui.col.value - 1);
      const k = pairs.includes(selected) ? selected : pairs[0];
      ui.row.value = 1 + Math.floor(k/b);
      ui.col.value = 1 + k%b;
      ui.method.value = tracing && ui.method.value === "Log1k" ? "Log100k" : "Log1k";
      tracing = true;
      update();
    });
    ui.canvas.addEventListener("click", e => {
      const rect = ui.canvas.getBoundingClientRect();
      const distance = h => Math.hypot(e.clientX-rect.left-h.p[0], e.clientY-rect.top-h.p[1]);
      const hit = [...hits].sort((a,b1) => distance(a)-distance(b1))[0];
      if (!hit || distance(hit) > 36) return;
      tracing = false;
      ui.row.value = Math.floor(hit.k/b) + 1;
      ui.col.value = hit.k%b + 1;
      update();
    });
    const observer = new ResizeObserver(() => update());
    observer.observe(ui.canvas);
    update(true);
    return observer;
  }

  // Shiny replaces a view when its data change. Retire observers with the old output.
  const mounted = new Map();
  function discover(node) {
    if (node.nodeType !== 1) return;
    const selector = "[data-landscape]";
    const roots = node.matches(selector) ? [node] : node.querySelectorAll(selector);
    for (const root of roots) if (!mounted.has(root)) mounted.set(root, mount(root));
  }
  new MutationObserver(changes => {
    for (const [root, observer] of mounted) {
      if (!root.isConnected) {
        observer.disconnect();
        mounted.delete(root);
      }
    }
    for (const record of changes) record.addedNodes.forEach(discover);
  }).observe(document.documentElement, {childList:true, subtree:true});
  discover(document.documentElement);
})();
