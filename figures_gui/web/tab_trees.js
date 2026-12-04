/* S1-S5 · Trees: every simulation of one scenario as a phylogeny, one tab and
   one figure per scenario, the colouring's key on the right. The clade definition is the Clustering tab's (k, m_T, origin
   rule); the colouring and palette are each tab's own (colourKey(id, ...),
   trees_SOTColourBy, ...), the tree axis is shared. Reads
   only the per-seed export (/api/run, runs/), as the Clustering overview does. */

const TR_ASPECT = 0.62;              // cell height over cell width

function treesRail(rail, id) {
  railCompact(rail);
  rail.append(card("Display", [
    segmentControl({setting: colourKey(id, "colourBy"), label: "Colour by",
      options: [["origin", "Origin"], ["clade", "Clade"]],
      hint: "Origin compares across simulations: clade colours are per-simulation "
          + "and mean nothing from one cell to the next."}),
    segmentControl({setting: "treeAxis", label: "Tree x axis",
      options: [["time", "Time"], ["div", "Divergence"]]}),
    paletteControl(id),
    segmentControl({setting: "trCols", label: "Per row",
      options: [[5, "5"], [7, "7"], [10, "10"]]}),
    checkControl({setting: "trTags", label: "Seed numbers"}),
    checkControl({setting: "trBurnin", label: "Burn-in day",
      hint: "A dashed rule at the simulation's burn-in day, on the time axis only."}),
  ]));
  rail.append(dataCard(DATA_CLADE));
}

/* the key of the colouring in force, the Figure 2 legend's rows */
function trLegend(id) {
  const r = (c, t) => `<div class="r"><i class="c4sw" style="background:${c}"></i><span>${t}</span></div>`;
  const rows = colourOpt(id, "colourBy") !== "origin" ? `<div class="r"><span>one colour per clade, per simulation</span></div>`
    : (settings.originRule === "frac"
      ? [["--std", "all definers standard-born"], ["--long", "all definers long-born"], ["--founder", "founding clade"]]
      : [["--std", "standard"], ["--long", "long"], ["--mixed", "mixed"], ["--founder", "founding clade"]])
      .map(([c, t]) => r(css(c), t)).join("");
  const bi = settings.trBurnin && settings.treeAxis === "time"
    ? `<div class="r"><i class="c4bi">${[0, 8, 16].map(x => `<i style="left:${x}px"></i>`).join("")}</i><span>burn-in day</span></div>` : "";
  return `<aside class="c4leg">${rows}${bi}</aside>`;
}

async function renderTrees(main, sc, id) {
  const runs = ((await apiGet("/api/runs", {slot: "runs", label: "simulation index"}))
    .scenarios || {})[sc] || [];
  const cols = +settings.trCols || 10, k = settings.k, mt = settings.mt;
  main.classList.remove("fit");
  /* every simulation first, under the loading note, then the grid in one go.
     Six at a time, outside the "run" slot (one url per slot would abort the
     other five); a newer render or another tab stops the rest. The answers stay
     cached, and the server lets the browser keep them across reloads. */
  const tok = renderTrees.tok = (renderTrees.tok || 0) + 1;
  const live = () => activeTabId === id && renderTrees.tok === tok;
  let next = 0, done = 0;
  const note = () => { main.innerHTML = `<div class="loading">loading ${SCENARIO_LABEL[sc]}: `
    + `${done} of ${runs.length} simulations…</div>`; };
  note();
  await Promise.all(Array.from({length: 6}, async () => {
    while (live() && next < runs.length) {
      const i = next++;
      try { await apiGet(runUrl(sc, i), {label: `loading ${sc} seed ${i}`}); } catch (e) { /* the cell says why */ }
      done++;
      if (live()) note();
    }
  }));
  if (!live()) return;
  main.innerHTML = `<div class="plot"><div class="c4wrap"><div class="trgrid"
      style="grid-template-columns:repeat(${cols},minmax(0,1fr))">${runs.map((r, i) =>
      `<div class="trcell" data-seed="${i}" title="${sdEsc(r.seed)}">${settings.trTags
        ? `<b>${String(i).padStart(2, "0")}</b>` : ""}<canvas></canvas></div>`).join("")}</div>
    ${trLegend(id)}</div>
    <div class="cap">All ${runs.length} simulations of ${SCENARIO_LABEL[sc]}, each cell one
      phylogeny under the clade definition set on <a href="#clustering">Clustering</a>, at k = ${k} and
      m<sub>T</sub> = ${mtPct(mt)}%, x: ${settings.treeAxis === "time" ? "time" : "divergence"}.
      Every cell has its own x range, the simulation's last day or deepest lineage, so
      branch lengths compare within a cell, not across cells.</div></div>`;
  const grid = main.querySelector(".trgrid");
  const h = Math.max(30, Math.round((grid.clientWidth / cols - 6) * TR_ASPECT));
  for (let i = 0; i < runs.length; i++) {
    const cell = grid.querySelector(`.trcell[data-seed="${i}"]`);
    if (!cell || cell.isConnected === false) return;      // re-rendered under us
    try {
      const v = await runView(sc, i, k, mt);
      const {colMap} = colourMapFor(v.T, v.C, id);
      const {g, w, h: hh} = fit(cell.querySelector("canvas"), h);
      const {xmax, sx} = paintTree(g, w, hh, v.D, v.T, v.C, colMap, 0.4);
      const day = burninDayOf(v.D);
      if (settings.trBurnin && day !== null && settings.treeAxis === "time" && day <= xmax)
        drawBurnin(g, sx(day), w, hh, null, true);
    } catch (e) {
      if (isSuperseded(e)) return;
      cell.classList.add("empty");
      cell.title = e.message;
    }
  }
}

SCENARIOS.forEach((sc, i) => registerTab({
  id: `trees_${sc}`, group: "supp", num: `S${i + 1}`, title: `${cap1(SCENARIO_LABEL[sc])} trees`,
  viewId: `viewTrees_${sc}`,
  lede: `Every simulation of ${SCENARIO_LABEL[sc]} as a phylogeny, coloured by the clade definition set on Clustering.`,
  rail: rail => treesRail(rail, `trees_${sc}`),
  render: main => renderTrees(main, sc, `trees_${sc}`),
}));
