/* A row carries a text ID plus its originating run. Never infer IDs from a
   displayed row number, the visible sort order or a duplicated gene name. */
(function () {
  "use strict";
  var prior = new WeakMap();
  function show(detail, origin) {
    if (!detail) return;
    if (!detail.contains(origin)) prior.set(detail, origin);
    detail.open = true;
    var summary = detail.querySelector("summary");
    summary.focus({preventScroll:true});
    summary.scrollIntoView({block:"center"});
  }
  function close(detail) {
    if (!detail) return;
    detail.open = false;
    var origin = prior.get(detail);
    (origin && origin.isConnected ? origin : detail.querySelector("summary")).focus();
    prior.delete(detail);
  }
  function copy(button) {
    var source = document.getElementById(button.dataset.plCopy);
    var status = button.parentNode.querySelector("[role=status]");
    function selectText() {
      var range = document.createRange();
      range.selectNodeContents(source);
      var selection = window.getSelection();
      selection.removeAllRanges();
      selection.addRange(range);
      status.textContent = "Text selected. Press Ctrl+C or ⌘C to copy.";
    }
    if (!navigator.clipboard || !navigator.clipboard.writeText) return selectText();
    navigator.clipboard.writeText(source.innerText).then(function () {
      status.textContent = "Copied.";
      window.setTimeout(function () { status.textContent = ""; }, 2000);
    }, selectText);
  }
  function highlight(panel) {
    var state = panel.querySelector("[data-pl-gene]");
    if (!state) return;
    panel.querySelectorAll("[data-pl-kind]").forEach(function (table) {
      var key = state.getAttribute("data-pl-" + table.dataset.plKind);
      table.querySelectorAll("tbody tr[tabindex]").forEach(function (row) {
        row.classList.toggle("pl-chosen", row.cells[0].textContent === key);
      });
    });
  }
  window.plLayerTable = function (table, config) {
    var body = table.table().body();
    var panel = body.closest(".pl-layer");
    if (!panel) return;
    function paint() {
      body.querySelectorAll("tr").forEach(function (row) {
        if (row.cells.length < 2) return;
        row.tabIndex = 0;
        row.title = "Select this " + config.kind + " and show its calculation";
      });
      highlight(panel);
    }
    table.on("draw.dt", paint);
    paint();
    function choose(e) {
      if (e.type === "keydown" && e.key !== "Enter" && e.key !== " ") return;
      var row = e.target.closest("tr[tabindex]");
      if (!row) return;
      e.preventDefault();
      Shiny.setInputValue(config.input, {id:row.cells[0].textContent,
        run:config.run, scope:config.scope}, {priority:"event"});
      show(document.getElementById(config.math), row);
    }
    body.addEventListener("click", choose);
    body.addEventListener("keydown", choose);
  };
  document.addEventListener("click", function (event) {
    var copier = event.target.closest("[data-pl-copy]");
    if (copier) return copy(copier);
    if (event.target.closest("[data-pl-close]")) return close(event.target.closest("details"));
    var button = event.target.closest("[data-pl-jump]");
    if (!button) return;
    var detail = document.getElementById(button.dataset.plJump);
    show(detail, button);
  });
  document.addEventListener("keydown", function (event) {
    if (event.key !== "Escape") return;
    var detail = event.target.closest(".pl-layer details[open]");
    close(detail);
  });
  document.addEventListener("DOMContentLoaded", function () {
    document.querySelectorAll(".pl-layer .pl-state").forEach(function (state) {
      new MutationObserver(function () { highlight(state.closest(".pl-layer")); })
        .observe(state, {childList:true, subtree:true});
    });
  });
})();
