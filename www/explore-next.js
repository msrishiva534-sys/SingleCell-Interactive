/* Linked selection for the tabs after PCA. Every event carries a stable ID and
   the key of the result that drew it. The server rejects stale keys. */
(function () {
  "use strict";
  function send(input, value) {
    if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue(input, value, {priority: "event"});
  }

  // Both QC and feature selection lead to this one reversible screen.
  function attachScreen() {
    if (!window.Shiny) return;
    Shiny.addCustomMessageHandler("pl-open-screen", function (id) {
      var box = document.getElementById(id);
      if (!box) return;
      box.open = true;
      window.requestAnimationFrame(function () { box.scrollIntoView({block:"start"}); });
    });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", attachScreen);
  else attachScreen();

  // Tables: first column holds the ID. Click, Enter or Space selects.
  window.plIdTable = function (table, config) {
    var body = table.table().body();
    function paint() {
      body.querySelectorAll("tr").forEach(function (row) {
        if (row.cells.length < 2) return;
        row.tabIndex = 0;
        row.title = "Select " + row.cells[0].textContent;
      });
    }
    table.on("draw.dt", paint);
    paint();
    function choose(e) {
      if (e.type === "keydown" && e.key !== "Enter" && e.key !== " ") return;
      if (e.target.closest("button, a, input, select")) return;
      var row = e.target.closest("tr[tabindex]");
      if (!row) return;
      e.preventDefault();
      body.querySelectorAll("tr.pl-selected").forEach(function (r) { r.classList.remove("pl-selected"); });
      row.classList.add("pl-selected");
      send(config.input, {id: row.cells[0].textContent, run: config.run, kind: config.kind});
    }
    body.addEventListener("click", choose);
    body.addEventListener("keydown", choose);
  };

  // Buttons carrying an ID anywhere in Explore.
  document.addEventListener("click", function (e) {
    var b = e.target.closest("[data-pl-pick]");
    if (!b) return;
    e.preventDefault();
    var value = {id: b.dataset.id, nonce: Math.random()}; // Repeated clicks on one ID are distinct events.
    var trial = b.closest("[data-pl-trial]"); // Only comparison lists identify a trial and origin cell.
    if (trial) {
      value.trial = trial.dataset.plTrial; // Reject clicks from a preview that has since been replaced.
      value.cell = trial.dataset.plCell;   // Reject a previous cell's list even within the same preview.
    }
    send(b.dataset.plPick, value);
  });

  // Maps: click selects one cell, box or lasso highlights a set. Camera moves stay local.
  // WebGL availability is a browser capability. Reporting it as an event after
  // each render invalidates both 3D plots while the user is rotating them.
  // Both views share a Shiny input. Remember which inputs already received a result.
  var webglReported = Object.create(null);
  function reportWebGL(id) {
    // Skip plots without a capability input, repeated renders and non-Shiny pages.
    if (!id || webglReported[id] || !window.Shiny) return;
    var gl = null;
    try {
      // Use a disposable canvas so the active PCA and UMAP scenes remain untouched.
      var c = document.createElement("canvas");
      gl = c.getContext("webgl") || c.getContext("experimental-webgl");
      // Release the probe context where supported. Browsers limit live WebGL contexts.
      var release = gl && gl.getExtension("WEBGL_lose_context");
      if (release) release.loseContext();
    } catch (err) { gl = null; }
    // Mark the probe complete before the server can request another render.
    webglReported[id] = true;
    // Send a Boolean at ordinary priority so Shiny can suppress duplicate values.
    Shiny.setInputValue(id, !!gl);
  }
  window.plMap = function (el, data) {
    // R supplies the exact module input name for plots that need the 3D fallback.
    reportWebGL(data.webgl);
    // Scatter3d can emit plotly_click on press, before an orbit has begun.
    // Hold a candidate until release. Follow the pointer even outside the canvas.
    // Attach one pointer listener per widget, even if Plotly updates the same element.
    if (!el.plGesture) {
      el.plGesture = {};
      el.addEventListener("pointerdown", function (start) {
        // A second finger must not overwrite the primary pointer’s pending selection.
        if (!start.isPrimary) return;
        // Start a fresh gesture so an earlier drag cannot suppress a later click.
        var gesture = el.plGesture = {down: true, dragged: false};
        function move(e) {
          // Ignore movement from any other finger or pointing device.
          if (e.pointerId !== start.pointerId) return;
          // Measure Euclidean displacement in CSS pixels. Four pixels allow minor hand jitter.
          if (Math.hypot(e.clientX - start.clientX, e.clientY - start.clientY) > 4)
            gesture.dragged = true;
        }
        function finish(e) {
          // Only the pointer that started this gesture may finish it.
          if (e.pointerId !== start.pointerId) return;
          // Remove the temporary listeners immediately after release or cancellation.
          window.removeEventListener("pointermove", move, true);
          window.removeEventListener("pointerup", finish, true);
          window.removeEventListener("pointercancel", finish, true);
          // Include the release position in case the browser skipped the last move event.
          move(e);
          gesture.down = false;
          // Treat a cancelled gesture as a drag so it can never select a cell.
          if (e.type === "pointercancel") gesture.dragged = true;
          // Deliver a pending selection only if this same gesture stayed within tolerance.
          if (!gesture.dragged && gesture.pick && el.plGesture === gesture) gesture.pick();
        }
        // Capture events on the window so dragging outside the canvas still ends cleanly.
        window.addEventListener("pointermove", move, true);
        window.addEventListener("pointerup", finish, true);
        window.addEventListener("pointercancel", finish, true);
      }, true);
    }
    // Replace callbacks from the previous render to prevent duplicate picks or stale run IDs.
    if (el.plClick) el.removeListener("plotly_click", el.plClick);
    if (el.plSelect) el.removeListener("plotly_selected", el.plSelect);
    el.plClick = function (ev) {
      // Decorative rings and the highlight have no cell ID payload.
      var pt = ev.points && ev.points[0];
      if (!pt || !pt.data.customdata) return;
      // Point numbers are local to one trace. Resolve the stable barcode before sending.
      var id = pt.data.customdata[pt.pointNumber];
      var gesture = el.plGesture;
      // A drag must not trigger a single-cell pick, even when it starts over a cell.
      if (typeof id !== "string" || gesture.dragged) return;
      // Carry the graph key so the server can reject a selection from a previous fit.
      function pick() { send(data.input + "_pick", {id: id, run: data.run}); }
      // Delay an early click until release. A click received after release can go straight through.
      if (gesture.down) gesture.pick = pick;
      else pick();
    };
    el.on("plotly_click", el.plClick);
    // Keep box and lasso selections separate from single-point clicks.
    el.plSelect = function (ev) {
      if (!ev || !ev.points) return;
      var ids = [], seen = new Set();
      // Collect each barcode once, ignoring overlays with no barcode data.
      ev.points.forEach(function (pt) {
        if (pt.data.customdata) {
          var id = pt.data.customdata[pt.pointNumber];
          if (typeof id === "string" && !seen.has(id)) {
            seen.add(id);
            ids.push(id);
          }
        }
      });
      if (ids.length) send(data.input + "_pick", {ids: ids, run: data.run});
    };
    el.on("plotly_selected", el.plSelect);
  };

  // Tooltip text on focus for keyboard users.
  document.addEventListener("focusin", function (e) {
    var n = e.target.closest(".pl-num");
    if (!n) return;
    var tip = n.parentNode.querySelector(".pl-num-tip");
    if (tip) tip.remove();
    tip = document.createElement("span");
    tip.className = "pl-num-tip";
    tip.setAttribute("role", "tooltip");
    tip.textContent = n.title;
    n.after(tip);
    n.addEventListener("blur", function () { tip.remove(); }, {once: true});
  });

  var help = {
    "Neighbors": "Build the neighbor graph from PCA scores and follow one pair to its edge weight.",
    "UMAP": "Fit 2D and 3D maps of the saved graph and check which neighbors stay nearby.",
    "Clusters": "Run Leiden on the graph, compare resolutions by shared cell IDs and rank markers.",
    "Cell typing": "Run marker review, SingleR or CellTypist on the same cells and review the labels.",
    "Counts & models": "Follow one gene from counts to Poisson, negative binomial and Pearson residuals.",
    "Artifacts": "Optional ambient RNA and doublet review before final normalization."
  };
  function hints() {
    document.querySelectorAll(".pl-explore .nav-pills a").forEach(function (a) {
      var h = help[a.dataset.value];
      if (h) { a.title = h; a.setAttribute("aria-description", h); }
    });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", hints); else hints();
}());
