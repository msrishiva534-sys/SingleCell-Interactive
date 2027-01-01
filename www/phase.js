(function () {
  "use strict";
  // The visible index is unstable after sorting or filtering. Send the ID in
  // the first column together with the originating QC run and capture.
  window.plSelectID = function (table, config) {
    const body=table.table().body();
    const paint=function () {
      body.querySelectorAll("tr").forEach(function (row) {
        if (row.cells.length<2) return;
        row.tabIndex=0;
        row.title="Select "+row.cells[0].textContent+" across Explore";
        row.style.cursor="pointer";
      });
    };
    table.on("draw.dt",paint);
    paint();
    const select=function(e) {
      if (e.type==="keydown" && e.key!=="Enter" && e.key!==" ") return;
      const t=e.target.closest("tr");
      if (!t || t.cells.length<2) return;
      e.preventDefault();
      body.querySelectorAll("tr").forEach(function(r){r.classList.toggle("pl-selected", r===t);});
      Shiny.setInputValue(config.input, {kind:config.kind, run:config.run, id:t.cells[0].textContent},
        {priority:"event"});
    };
    body.addEventListener("click",select);
    body.addEventListener("keydown",select);
  };
  function bind() {
    document.querySelectorAll('.pl-explore [id$="-g_back"] .card-num').forEach(function (node) {
      if (node.hasAttribute("data-pin")) return;
      node.setAttribute("data-pin","true");
      node.tabIndex=0;
      node.setAttribute("role","button");
      node.title="Pin the selected gene and barcode calculation below this tab";
      node.addEventListener("keydown",function(e){if(e.key==="Enter"||e.key===" "){e.preventDefault();node.click();}});
      node.addEventListener("click",function(){const btn=document.querySelector(".pl-explore .pl-pin");if(btn)btn.click();});
    });
  }
  if(window.jQuery) jQuery(document).on("shiny:idle",bind);
}());

(function () {
  const help = {
    "Import report": "Inspect which RNA rows, barcodes and counts came from the source.",
    "Quality control": "Check the flags, cutoffs and manual decisions for this barcode.",
    "Trace a gene": "Follow this gene from a raw matrix entry to its log value.",
    "Normalize": "Compare fixed and median targets while keeping the same retained cells.",
    "Select features": "Inspect the counts behind the rank and the selection boundary.",
    "Two-gene PCA": "Fit a separate line through two measured genes and rotate it.",
    "PCA": "Inspect the selected-feature fit, variance and per-gene contributions.",
    "Compare & export": "Lock a baseline, compare IDs and inspect what will be shared."
  };
  function init() {
    document.querySelectorAll(".pl-explore .nav-pills a").forEach(function (a) {
      const hint = help[a.dataset.value];
      if (hint) {a.title=hint; a.setAttribute("aria-description",hint);}
    });
    document.addEventListener("keydown",function(e){
      if(e.key!=="Escape"||e.defaultPrevented)return;
      const node=e.target.closest(".pl-explore details[open]");
      if (node) {node.open=false;node.querySelector("summary").focus();}
    });
  }
  if (document.readyState==="loading") document.addEventListener("DOMContentLoaded",init); else init();
}());

// Switch the explanation only. The analysis controls and Shiny tab never move.
(function () {
  "use strict";
  const selector = ".pl-why [role=tab]";
  function select(tab) {
    for (const choice of tab.parentElement.querySelectorAll("[role=tab]")) {
      const active = choice === tab;
      choice.tabIndex = active ? 0 : -1;
      choice.setAttribute("aria-selected", String(active));
      document.getElementById(choice.getAttribute("aria-controls")).hidden = !active;
    }
  }
  document.addEventListener("click", event => {
    const tab = event.target.closest(selector);
    if (tab) select(tab);
  });
  document.addEventListener("keydown", event => {
    const tab = event.target.closest(selector);
    if (!tab || event.altKey || event.metaKey || event.ctrlKey) return;
    const list = tab.parentElement;
    let next;
    switch (event.key) {
      case "ArrowRight": next = tab.nextElementSibling || list.firstElementChild; break;
      case "ArrowLeft": next = tab.previousElementSibling || list.lastElementChild; break;
      case "Home": next = list.firstElementChild; break;
      case "End": next = list.lastElementChild; break;
      default: return;
    }
    event.preventDefault();
    select(next);
    next.focus({preventScroll:true});
  });
}());
