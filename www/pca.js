// PCA is a self-contained lesson. The example counts and fitted loadings come
// from pca_classroom() in R. Both views use the same unrounded input matrix.
(function () {
  'use strict';

  const root = document.getElementById('pencil-pca');
  if (!root) return;
  const {names, colors, raw, target, fits, parents} = JSON.parse(root.dataset.classroom);
  const sum = values => values.reduce((acc, x) => acc + x, 0);
  const square = x => x * x;
  const sumSquares = values => sum(values.map(square));
  const select = selector => root.querySelector(selector);
  const focus = names.indexOf('BagX');
  const size = raw.length;
  const totals = raw.map(sum);
  const normalized = raw.map((row, i) => row.map(value => target * value / totals[i]));
  const logs = normalized.map(row => row.map(Math.log1p));
  const means = colors.map((_, g) => sum(logs.map(row => row[g])) / size);
  const deviations = colors.map((_, g) => sumSquares(logs.map(row => row[g] - means[g])));
  const sd = deviations.map(value => Math.sqrt(value / (size - 1)));
  const standardized = logs.map(row => row.map((value, g) => (value - means[g]) / sd[g]));

  for (const fit of fits) {
    const {cols, weights} = fit;
    fit.scores = standardized.map(row => cols.map((_, j) =>
      sum(cols.map((g, index) => row[g] * weights[index][j]))));
    fit.squares = cols.map((_, j) => sumSquares(fit.scores.map(row => row[j])));
    fit.total = sum(fit.squares);
  }

  const fmt = (x, digits = 3) => String(+x.toFixed(digits)).replace('-', '−');
  const percent = x => fmt(100 * x, 1) + '%';
  const choices = (items, selected) => items.map((item, index) =>
    '<option value="' + index + '"' + (index === selected ? ' selected' : '') + '>' + item + '</option>'
  ).join('');

  function table(head, rows) {
    const header = head.map(h => '<th scope="col">' + h + '</th>').join('');
    const body = rows.map(row => {
      const cls = row[0] === 'BagX' ? ' class="pca-hot"' : '';
      return '<tr' + cls + '>' + row.map(v => '<td>' + v + '</td>').join('') + '</tr>';
    }).join('');
    return '<table><thead><tr>' + header + '</tr></thead><tbody>' + body + '</tbody></table>';
  }

  function track(fraction, showSecond) {
    return '<div class="pca-track" aria-hidden="true"><span style="width:' + 100 * fraction +
      '%"></span>' + (showSecond ? '<span></span>' : '') + '</div>';
  }

  // Each trace has its own controls, confined to its enclosing details element.
  function startTrace(details) {
    details.innerHTML = '<summary>Check the counts and standardization</summary>' +
      '<div class="pca-options"><label>Bag<select class="form-control bag-choice">' +
      choices(names, focus) + '</select></label><label>Color<select class="form-control color-choice">' +
      choices(colors, 0) + '</select></label></div><div class="count-steps"></div>' +
      '<details><summary>All 36 terms in the mean and spread</summary><div class="all-logs"></div></details>';
    const bag = details.querySelector('.bag-choice');
    const color = details.querySelector('.color-choice');

    function update() {
      const i = Number(bag.value);
      const g = Number(color.value);
      const count = raw[i][g];
      const pair = parents[i - (size - parents.length)];
      const from = pair ? raw[pair[0]][g] + ' + ' + raw[pair[1]][g] + ' = ' + count : count + ' observed';
      const rawSum = raw[i].filter(v => v > 0).join(' + ');
      const logSum = sum(logs.map(row => row[g]));
      details.querySelector('.count-steps').innerHTML = table(['Step', 'Calculation'], [
        [colors[g], from],
        ['Total (nonzero counts)', rawSum + ' = ' + totals[i]],
        ['Per ' + target, count + ' ÷ ' + totals[i] + ' × ' + target + ' ≈ ' + fmt(normalized[i][g], 5)],
        ['Log', 'ln(1 + ' + fmt(normalized[i][g], 5) + ') ≈ ' + fmt(logs[i][g], 5)],
        ['Mean', fmt(logSum, 5) + ' ÷ ' + size + ' ≈ ' + fmt(means[g], 5)],
        ['Sample variance', fmt(deviations[g], 5) + ' ÷ (' + size + ' − 1) ≈ ' + fmt(square(sd[g]), 5)],
        ['Sample SD', '√' + fmt(square(sd[g]), 5) + ' ≈ ' + fmt(sd[g], 5)],
        ['Standardized', '(' + fmt(logs[i][g], 5) + ' − ' + fmt(means[g], 5) + ') ÷ ' +
          fmt(sd[g], 5) + ' ≈ ' + fmt(standardized[i][g], 5)]
      ]);
      const values = names.map((name, j) => [
        name, raw[j][g] + ' / ' + totals[j], fmt(logs[j][g], 4), fmt(square(logs[j][g] - means[g]), 4)
      ]);
      values.push(['Sum', '', fmt(logSum, 4), fmt(deviations[g], 4)]);
      details.querySelector('.all-logs').innerHTML = table(['Bag', 'Count / total', 'Log', '(Log − mean)²'], values);
    }
    bag.onchange = color.onchange = update;
    update();
  }

  function startTriangle() {
    const chart = select('.pca-graph');
    const svg = chart.querySelector('svg');
    const back = select('#pca-back');
    const next = select('#pca-next');
    const labels = ['Raw counts', 'Scale every bag to 60', 'Log and standardize',
      'One ruler and one triangle', 'The second ruler', 'Turn the picture'];
    const actions = ['Normalize', 'Log and standardize', 'Fit one ruler',
      'Slide AB over to C', 'Turn both rulers', 'Start again'];
    const {cols, scores, squares, total, weights} = fits[0];
    const plane = matrix => matrix.map(row => cols.map(g => row[g]));
    const [observed, scaled, z] = [raw, normalized, standardized].map(plane);
    const [red, green] = z[focus];
    const [a, b] = scores[focus];
    const wide = red + green;
    const unit = Math.sqrt(2);
    const series = [observed, scaled, z];
    const turn = Math.atan2(weights[0][1], weights[0][0]);
    let stage = 0;
    let frame;
    const ink = 'var(--ink)', faint = 'var(--muted)', grid = '#d8e0e6', bg = 'white';
    const blue = 'var(--blue)', orange = '#bf6308';
    const move = ([x, y], dx, dy) => [x + dx, y + dy];
    const between = (p, q, t) => p.map((v, i) => v + t * (q[i] - v));
    const rotate = ([x, y], angle) =>
      [x * Math.cos(angle) - y * Math.sin(angle), x * Math.sin(angle) + y * Math.cos(angle)];
    const segment = ([x, y], [u, v], col, width, dash = '') =>
      '<line x1="' + x + '" y1="' + y + '" x2="' + u + '" y2="' + v +
      '" stroke="' + col + '" stroke-width="' + width + '" stroke-dasharray="' + (dash || 'none') + '"/>';
    const dot = ([x, y], radius, col, border = bg, sw = 1) =>
      '<circle cx="' + x + '" cy="' + y + '" r="' + radius + '" stroke="' + border +
      '" stroke-width="' + sw + '" fill="' + col + '"/>';
    const label = ([x, y], str, align = 'middle', extra = '') =>
      '<text x="' + x + '" y="' + y + '" text-anchor="' + align + '" ' + extra + '>' + str + '</text>';

    function draw(from = stage, t = 1) {
      const w = chart.clientWidth;
      if (!w) return;
      const h = Math.round(Math.max(300, Math.min(410, w * .74)));
      chart.style.height = h + 'px';
      svg.setAttribute('width', w);
      svg.setAttribute('height', h);
      svg.setAttribute('viewBox', '0 0 ' + w + ' ' + h);
      const left = stage < 3 ? 64 : 12, right = w - 13, top = 15, bottom = h - (stage < 3 ? 43 : 17);
      const step = Math.min((right - left - 16) / 5.4, (bottom - top - 24) / 5.4);
      function map(k, [x, y]) {
        if (k < 2) {
          return [left + 18 + x * (right - left - 36) / (k === 0 ? 6 : 20),
            bottom - 18 - y * (bottom - top - 36) / (k === 0 ? 2 : 7.5)];
        }
        return [(left + right) / 2 + step * x, (bottom + top) / 2 - step * y];
      }
      const C = map(2, [0, 0]);
      const phase = from + (stage - from) * t;
      const theta = turn * Math.max(0, phase - 4);
      const points = z.map((p, i) => Math.min(stage, from) >= 2 ?
        map(2, rotate(p, theta)) : between(map(from, series[from][i]), map(stage, series[stage][i]), t));
      const A = points[focus];
      let plot = '', over = '';
      if (stage < 3) {
        const ticks = [[[0, 2, 4, 6], [0, 1, 2]], [[0, 10, 20], [0, 2.5, 5, 7.5]], [[-2, 0, 2], [-2, 0, 2]]][stage];
        for (const x of ticks[0]) {
          const X = map(stage, [x, 0])[0];
          plot += segment([X, top], [X, bottom], x === 0 ? faint : grid, 1) + label([X, bottom + 17], x);
        }
        for (const y of ticks[1]) {
          const Y = map(stage, [0, y])[1];
          plot += segment([left, Y], [right, Y], y === 0 ? faint : grid, 1) + label([left - 9, Y + 4], y, 'end');
        }
        const units = [' pencils', ' per 60', ' (standardized)'][stage];
        plot += label([(left + right) / 2, h - 5], 'Red' + units);
        plot += label([17, C[1]], 'Green' + units, 'middle', 'transform="rotate(-90 17 ' + C[1] + ')"');
      }
      plot += '<g opacity=".55">' + points.map((p, i) => i === focus ? '' : dot(p, 4, faint)).join('') + '</g>';
      if (stage < 3) {
        const origin = map(stage, [0, 0]);
        plot += segment([A[0], origin[1]], A, blue, 1.6, '4 3') + segment([origin[0], A[1]], A, blue, 1.6, '4 3');
        over += label(move(A, 10, -10), 'BagX', 'start');
        if (stage === 2) over += dot(C, 3.5, ink) + label(move(C, -10, 16), 'C · average', 'end');
      } else {
        // The rulers share an origin. Orthogonal projection gives B on PC1 and D on PC2.
        const angle = -turn * Math.max(0, Math.min(1, phase - 2)) + theta;
        const u = [Math.cos(angle), -Math.sin(angle)], v = [-Math.sin(angle), -Math.cos(angle)];
        const along = (P, U, d) => move(P, U[0] * d, U[1] * d);
        const project = U => along(C, U, (A[0] - C[0]) * U[0] + (A[1] - C[1]) * U[1]);
        const B = project(u), D = project(v);
        function ruler(U, col, text) {
          const end = Math.min(((right - left) / 2 - 8) / Math.max(.001, Math.abs(U[0])),
            ((bottom - top) / 2 - 7) / Math.max(.001, Math.abs(U[1])));
          return segment(along(C, U, -end), along(C, U, end), col, 1.6) +
            label(move(along(C, U, end - 21), 0, -6), text);
        }
        plot += ruler(u, blue, 'PC1');
        const progress = Math.min(1, Math.max(0, phase - 3));
        if (progress > 0) plot += '<g opacity="' + progress + '">' + ruler(v, orange, 'PC2') + '</g>';
        plot += '<polygon points="' + [A, B, C].join(' ') + '" fill="' + blue + '" opacity=".09"/>';
        plot += segment(A, C, ink, 1.7) + segment(C, B, blue, 4) + segment(B, A, orange, 2.6, '5 3');
        const distance = (P, Q) => Math.hypot(P[0] - Q[0], P[1] - Q[1]);
        const r = Math.min(8, distance(B, C) * .32, distance(A, B) * .35);
        if (r > 1) {
          const L = between(B, C, r / distance(B, C)), M = between(B, A, r / distance(B, A));
          const N = move(L, M[0] - B[0], M[1] - B[1]);
          plot += segment(L, N, ink, 1.2) + segment(N, M, ink, 1.2);
        }
        if (progress > 0) {
          plot += segment(between(B, C, progress), between(A, D, progress), orange, 4);
          if (progress === 1) plot += segment(A, D, blue, 1.5, '4 3') + dot(D, 4, bg, orange, 2);
        }
        plot += dot(B, 4, bg, blue, 2) + dot(C, 3.6, ink);
        if (t === 1) {
          over += label(move(A, stage === 5 ? -10 : 11, -10), 'A · BagX', stage === 5 ? 'end' : 'start');
          over += label(move(B, -10, stage === 5 ? 16 : 0), 'B', 'end');
          over += label(move(C, 8, 19), 'C', 'start');
          if (stage >= 4) over += label(move(D, 12, stage === 5 ? 4 : 9), 'D', 'start');
        }
      }
      svg.innerHTML = plot + dot(A, 5.5, blue, bg, 1.5) + over;
      svg.setAttribute('aria-label', labels[stage] + '. ' + select('#pca-read').textContent);
    }

    function explain() {
      const single = stage === 3;
      const directions = [
        'BagX contains 2 red and 1 green pencil out of 14. Each simulated pair is the sum of two bags, color by color.',
        'For BagX, 2 ÷ 14 × 60 ≈ 8.57 red and 1 ÷ 14 × 60 ≈ 4.29 green. This puts bags of different sizes on a shared scale.',
        'Take ln(1 + scaled count), subtract the color’s mean and divide by its sample standard deviation. C is the new origin.',
        'A is BagX, B is its projection onto PC1 and C is the average. PC1 captures the greatest variation across all 36 bags. The orange side AB is what this one ruler misses for BagX.',
        'Slide AB to the center C. The orange segment CD now measures the same length along PC2. For two colors, this second ruler captures all remaining variation.',
        'BagX now has scores PC1 = ' + fmt(a) + ' and PC2 = ' + fmt(b) + '. The picture turned, so the axes changed. Distances between the bags stayed the same.'
      ];
      select('#pca-read').textContent = directions[stage];
      const more = select('#pca-more');
      more.querySelector('summary').textContent = stage < 3 ? 'Compare the bags' : 'Check both scores and the 36 squared distances';
      const out = select('#pca-explain'), math = select('#pca-math');
      if (stage < 3) {
        out.innerHTML = stage === 2 ? table(['Color', 'Log', 'Mean', 'SD', 'Score'],
          cols.map(g => [colors[g], fmt(logs[focus][g]), fmt(means[g]), fmt(sd[g]), fmt(standardized[focus][g])])) : '';
        const first = [focus, 0, 1, 3, names.indexOf('Joe + Mia')];
        const order = first.concat(names.map((_, i) => i).filter(i => !first.includes(i)));
        math.innerHTML = table(['Bag', 'Red', 'Green', 'Total raw'],
          order.map(i => [names[i], fmt(series[stage][i][0]), fmt(series[stage][i][1]), totals[i]]));
        return;
      }
      const other = single ? 'Left over' : 'PC2';
      out.innerHTML = '<div class="pca-line"><span>PC1 · ' + percent(squares[0] / total) +
        '</span><span>' + other + ' · ' + percent(squares[1] / total) + '</span></div>' +
        track(squares[0] / total, !single) +
        '<div>All 36 bags · ' + fmt(squares[0], 2) + ' ÷ ' + fmt(total) + ' on PC1 · ' +
        fmt(squares[1], 2) + ' ÷ ' + fmt(total) + (single ? ' left over' : ' on PC2') + '</div>';
      const expected = 2 * (size - 1);
      const rows = names.map((name, i) =>
        [name, fmt(scores[i][0]), fmt(square(scores[i][0])), fmt(square(scores[i][1]))]);
      rows.push(['Sum', '0', fmt(squares[0]), fmt(squares[1])]);
      math.innerHTML =
        '<p>Both standardized colors have sample variance 1. Red and green tend to move in opposite directions here. The first ruler measures their difference and the perpendicular ruler measures their sum. Dividing by √2 makes each ruler a unit vector.</p>' +
        table(['BagX', 'Calculation'], [
          ['Unit weight', '1 ÷ √(1² + 1²) ≈ ' + fmt(1 / unit, 4)],
          ['PC1', '(' + fmt(red, 5) + ' − ' + fmt(green, 5) + ') ÷ √2 ≈ ' + fmt(a, 5)],
          [single ? 'AB length' : 'PC2', '(' + fmt(red, 5) + ' + ' + fmt(green, 5) + ') ÷ √2 ≈ ' + fmt(b, 5)],
          ['BC²', '(' + fmt(a, 5) + ')² ≈ ' + fmt(a * a, 5)],
          ['AB²', '(' + fmt(b, 5) + ')² ≈ ' + fmt(b * b, 5)],
          ['AC²', fmt(a * a, 5) + ' + ' + fmt(b * b, 5) + ' ≈ ' + fmt(a * a + b * b, 5)],
          ['All bags', '2 colors × (36 − 1) = ' + expected + ' ≈ ' + fmt(squares[0], 4) + ' + ' + fmt(squares[1], 4)],
          ['Kept on PC1', fmt(squares[0], 4) + ' ÷ ' + expected + ' × 100 ≈ ' + percent(squares[0] / total)],
          ['Left for PC2', fmt(squares[1], 4) + ' ÷ ' + expected + ' × 100 ≈ ' + percent(squares[1] / total)]
        ]) + table(['Bag', 'PC1', 'BC²', 'AB²'], rows);
    }

    function setStage(k) {
      cancelAnimationFrame(frame);
      const from = stage;
      stage = k;
      back.disabled = k === 0;
      next.textContent = actions[k] + (k === 5 ? '' : ' →');
      select('#pca-title').textContent = labels[k];
      select('#pca-stage').textContent = (k + 1) + ' / ' + actions.length;
      select('#pca-more').open = false;
      explain();
      if (Math.abs(k - from) !== 1 || matchMedia('(prefers-reduced-motion: reduce)').matches) {
        draw();
        return;
      }
      const start = performance.now();
      function animate(time) {
        const duration = k === 4 ? 1350 : 850;
        const f = Math.min(1, Math.max(0, (time - start) / duration));
        draw(from, f === 1 ? 1 : (1 - Math.cos(Math.PI * f)) / 2);
        if (f < 1) frame = requestAnimationFrame(animate);
      }
      frame = requestAnimationFrame(animate);
    }
    next.onclick = () => setStage((stage + 1) % labels.length);
    back.onclick = () => setStage(Math.max(0, stage - 1));
    let width = 0;
    new ResizeObserver(() => {
      if (width !== chart.clientWidth) {
        width = chart.clientWidth;
        draw();
      }
    }).observe(chart);
    setStage(0);
  }

  function startRulers() {
    const buttons = root.querySelectorAll('#pca-rulers .pca-options button');
    const slider = select('#pca-keep'), axis = select('.pca-axis');
    const bag = select('.pca-bag'), other = select('.pca-other');
    bag.innerHTML = choices(names, focus);
    other.innerHTML = choices(names, names.indexOf('Joe + Mia'));
    other.options[focus].disabled = true;
    let fit, k;
    const squaredGap = j => sumSquares(fit.scores[focus].slice(0, k).map((v, t) => v - fit.scores[j][t]));
    const terms = array => array.map(x => '(' + fmt(x, 4) + ')²').join(' + ');

    function showWeights() {
      const j = Number(axis.value), i = Number(bag.value);
      const list = fit.cols.map((g, t) => [
        colors[g], fmt(standardized[i][g], 4), fmt(fit.weights[t][j], 4), fmt(standardized[i][g] * fit.weights[t][j], 4)
      ]);
      list.push(['Score', '', '', fmt(fit.scores[i][j], 4)]);
      const scores = names.map((name, b) =>
        [name, fmt(fit.scores[b][j], 4), fmt(square(fit.scores[b][j]), 4)]);
      scores.push(['Sum', '0', fmt(fit.squares[j], 4)]);
      select('#pca-weight').innerHTML =
        '<p>Multiply each standardized color by its weight. Add the products to get this bag’s score.</p>' +
        table(['Color', 'Standardized', 'Weight', 'Product'], list) +
        '<details><summary>All 36 scores on this ruler</summary>' +
        table(['Bag', 'Score', 'Score²'], scores) + '</details>';
    }

    function showDistance() {
      const j = Number(other.value);
      const gaps = fit.scores[focus].slice(0, k).map((x, t) => {
        const y = fit.scores[j][t];
        return ['PC' + (t + 1), fmt(x, 4), fmt(y, 4), fmt(square(x - y), 4)];
      });
      const ordered = names.map((name, i) => [name, Math.sqrt(squaredGap(i))])
        .filter((_, i) => i !== focus).sort((x, y) => x[1] - y[1]);
      const best = ordered[0][1];
      const ties = ordered.filter(row => Math.abs(row[1] - best) < 1e-8).map(row => row[0]);
      select('#pca-nearest').textContent = 'Closest to BagX · ' + ties.join(' and ') + ' · distance ' + fmt(best, 4);
      select('#pca-distance').innerHTML =
        '<p>Subtract the two scores on each ruler and square the gap. Sum the squares, then take the square root.</p>' +
        table(['Ruler', 'BagX', names[j], 'Gap²'], gaps) +
        '<div>Distance = √' + fmt(squaredGap(j), 6) + ' ≈ ' + fmt(Math.sqrt(squaredGap(j)), 4) + '</div>' +
        '<details><summary>All neighbors in distance order</summary>' +
        table(['Bag', 'Distance'], ordered.map(([name, distance]) => [name, fmt(distance, 4)])) + '</details>';
    }

    function update() {
      k = Number(slider.value);
      const {cols, scores, squares, total, rank} = fit;
      const kept = sum(squares.slice(0, k));
      const fraction = kept / total;
      const dropped = 1 - fraction;
      const loss = dropped > 0 && dropped < .0005 && k < rank ? 'under 0.05%' : percent(dropped);
      const captured = k < rank && fraction > .9995 ? 'over 99.95%' : percent(fraction);
      select('#pca-howmany').textContent = k + ' of ' + cols.length;
      select('#pca-live').innerHTML =
        '<div class="pca-line"><strong>All bags · kept ' + captured + '</strong><span>Left out ' + loss +
        '</span></div>' + track(fraction, false) + '<div>' + fmt(kept, 4) + ' ÷ ' + fmt(total) +
        ' × 100 ≈ ' + percent(fraction) + '</div><div id="pca-nearest"></div>';
      const size2 = sumSquares(cols.map(g => standardized[focus][g]));
      const retained = sumSquares(scores[focus].slice(0, k));
      select('#pca-single').innerHTML = table(['BagX', 'Squared lengths'], [
        ['From center', terms(cols.map(g => standardized[focus][g])) + ' ≈ ' + fmt(size2, 4)],
        ['Kept', terms(scores[focus].slice(0, k)) + ' ≈ ' + fmt(retained, 4)],
        ['Left out', fmt(size2, 4) + ' − ' + fmt(retained, 4) + ' ≈ ' + fmt(size2 - retained, 4)],
        ['Share kept', fmt(retained, 4) + ' ÷ ' + fmt(size2, 4) + ' × 100 ≈ ' + percent(retained / size2)]
      ]);
      const bars = squares.slice(0, rank).map((value, t) => {
        const width = 100 * value / total;
        const active = t < k;
        return '<div class="pca-component' + (active ? ' kept' : '') + '" aria-label="PC' + (t + 1) +
          (active ? ' kept' : ' omitted') + '"><span>PC' + (t + 1) + '</span><div style="width:' + width +
          '%"></div><span>' + fmt(width, 2) + '%</span></div>';
      });
      select('#pca-bars').innerHTML = bars.join('') + (cols.length > rank ?
        '<p>PC' + (rank + 1) + '–' + cols.length + ' add zero variation to numerical precision. Green and emerald have the same count in every bag. The 25 colors contain only 12 distinct patterns, and the fitted matrix has rank ' + rank + '.</p>' : '');
      select('#pca-ss').innerHTML =
        '<p>Each color has sample variance 1, so its squared deviations sum to 36 − 1 = 35. Each ruler’s share is its sum of squared scores divided by the total.</p>' +
        '<div>Total = ' + cols.length + ' colors × (36 − 1) = ' + fmt(total) + '</div><div>Kept = ' +
        squares.slice(0, Math.min(k, rank)).map(v => fmt(v, 4)).join(' + ') +
        (k > rank ? ' + 0' : '') + ' ≈ ' + fmt(kept, 4) + '</div>' +
        table(['Ruler', 'Sum of scores²', 'Share'], squares.map((v, t) =>
          ['PC' + (t + 1), fmt(v, 4), fmt(100 * v / total, 3) + '%']));
      showDistance();
    }

    function chooseFit(index) {
      fit = fits[index];
      buttons.forEach((button, i) => button.setAttribute('aria-pressed', String(i === index)));
      slider.max = fit.cols.length;
      slider.value = Math.min(fit.cols.length, Number(slider.value));
      axis.innerHTML = choices(fit.cols.map((_, i) => 'PC' + (i + 1)), 0);
      select('#pca-colors').textContent = ['Red and green', 'Red, green and orange', 'All 25 classroom colors'][index];
      select('#pca-r-code').textContent = [
        'bags <- read.csv("data/classroom/counts.csv", row.names = 1)',
        'bags <- as.matrix(bags[, 1:9])  # omit Empty',
        'pairs <- combn(1:8, 2)  # 8 × 7 / 2 = 28',
        '# Omit Bob + Mia, the known copy of BagX',
        'pairs <- pairs[, !(pairs[1, ] == 1 & pairs[2, ] == 4)]',
        'mixtures <- bags[, pairs[1, ]] + bags[, pairs[2, ]]',
        'counts <- cbind(bags, mixtures)',
        'per60 <- 60 * t(counts) / colSums(counts)',
        'cols <- c(' + fit.cols.map(c => c + 1).join(', ') + ')',
        'Z <- scale(log1p(per60[, cols]))',
        '# Each column of V is one unit-length ruler',
        'V <- svd(Z, nu = 0)$v',
        'if (length(cols) == 2) V <- sweep(V, 2, sign(V[1, ]), "*")',
        'scores <- Z %*% V',
        'print(V)',
        'print(scores["BagX", ])',
        'squares <- colSums(scores^2)',
        'print(100 * squares / sum(squares))'
      ].join(String.fromCharCode(10));
      update();
      showWeights();
    }

    buttons.forEach((button, i) => button.onclick = () => chooseFit(i));
    slider.oninput = update;
    axis.onchange = bag.onchange = showWeights;
    other.onchange = showDistance;
    chooseFit(0);
  }

  root.querySelectorAll('.pca-trace').forEach(startTrace);
  startTriangle();
  startRulers();
})();
