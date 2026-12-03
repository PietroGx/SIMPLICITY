/* S6 · Sensitivity to clustering, S7 · outbreaks and S8 · cryptic outbreaks
   over the detection rules.

   Each metric is the one its figure shows, computed by that figure's own code
   at each level, one parameter moved at a time around the settings in force:

     S6  /api/across (the clade builds): clades per simulation and median clade
         size, Figure 2's, over k and over m_T
     S7, S8  /api/explore_panel under the detection tabs' rules, then
         p3Breakouts -- Figure 5's own per-clade pass -- with the level patched
         over the settings (swWithSettings)

   Bands are the bootstrap 95% interval over simulations, the figures' own
   estimator (p3BootBy, panels._boot). The figures carry panel letters only and
   the scenarios' key on the right; what each panel walks is its x label. */

const SA_F2 = [["clades", "clades per simulation", "count"],
               ["median_size", "median clade size (lineages)", "count"]];

let saToken = 0;                      // a newer render abandons an older one mid-fetch
const saGet = (url, label) => apiGet(url, {label}).catch(e => ({error: e.message}));
const saLetter = i => String.fromCharCode(65 + i);
const saLegend = () => `<aside class="c4leg">${SCENARIOS.map(sc => `<div class="r"><i class="c4sw"
  style="background:${scenarioColour(sc)}"></i><span>${cap1(SCENARIO_LABEL[sc])}</span></div>`).join("")}</aside>`;
const saSeries = (per, key) => SCENARIOS.map(sc => ({colour: scenarioColour(sc), label: SCENARIO_LABEL[sc],
  vals: per.map(q => q instanceof Error || !q ? null : ((q[sc] || {})[key]) || null)}));
const saMissing = (levels, per) => levels.filter((_, i) => per[i] instanceof Error).join(", ");
const saErr = d => d && d.error ? new Error(d.error) : null;
const saSay = (id, html) => { const el = document.getElementById(id); if (el) el.innerHTML = html; };

/* Figure 5's outbreak counts per scenario from one /api/explore_panel answer,
   under `patch` over the settings in force. p3Source is pinned to the
   detection tabs' rules, the source the answer came from. */
function saFig5(d, patch) {
  const B = swWithSettings(Object.assign({}, patch, {p3Source: "sweep"}), () => p3Breakouts(d));
  const out = {};
  SCENARIOS.forEach(sc => {
    const b = B[sc];
    if (!b || !b.nRuns) { out[sc] = {}; return; }
    const brk = new Array(b.nRuns).fill(0), cry = new Array(b.nRuns).fill(0);
    b.cl.forEach(c => { if (c.ev) brk[c.slot]++; if (c.cry) cry[c.slot]++; });
    out[sc] = {brk: p3Boot(brk), cry: p3Boot(cry)};
  });
  return out;
}

/* Figure 2's metrics per scenario at m_T = m from one /api/across answer */
function saFig2(d, m) {
  const out = {};
  SCENARIOS.forEach(sc => {
    const seeds = ((d.scenarios || {})[sc] || {}).seeds || [];
    const at = key => seeds.map(s => ((s.per_value || []).find(x => Math.abs(x.m - m) < 1e-12) || {})[key]);
    out[sc] = seeds.length ? {clades: p3Boot(at("clades")), median_size: p3Boot(at("median_size"))} : {};
  });
  return out;
}


/* ------------------------------------------------- S6: clustering sensitivity */

function saClustRail(rail) {
  rail.append(railFocus());
  rail.append(dataCard(`${DATA_CLADE} The k panels hold m<sub>T</sub> at the value in force,
    the m<sub>T</sub> panels hold k.`));
}

/* rows are the metrics, columns the parameter walked: A, B clades per
   simulation over k and m_T; C, D median clade size */
async function renderSaClust(main) {
  const tok = ++saToken;
  const ks = (AXES.k || [5, 7, 10]).map(Number), mts = (AXES.mt || []).map(Number);
  const walks = [
    {p: "k", pairs: ks.map(k => ({k, mt: +settings.mt})), levels: ks.map(String),
     mark: String(settings.k), xlab: "shared-mutation threshold k"},
    {p: "mt", pairs: mts.map(m => ({k: +settings.k, mt: m})), levels: mts.map(m => mtPct(m) + "%"),
     mark: mtPct(settings.mt) + "%", xlab: "minimum transmissions m_T"}];
  main.innerHTML = `<div class="loading">reading the clade builds…</div>`;
  const across = {};
  for (const k of new Set(walks.flatMap(w => w.pairs.map(p => p.k))))
    across[k] = await saGet("/api/across?" + buildQuery({k}), "Figure 2 over the clade builds");
  if (tok !== saToken) return;
  walks.forEach(w => { w.per = w.pairs.map(p => saErr(across[p.k]) || saFig2(across[p.k], p.mt)); });
  const cells = SA_F2.flatMap(m => walks.map(w => ({m, w})));
  main.innerHTML = `<div class="plot"><div class="c4wrap"><div class="sagrid sa2">${cells.map((c, i) =>
      `<div><h4>${figLetter(null, saLetter(i), false)}</h4><canvas id="sac2_${c.w.p}_${c.m[0]}"></canvas></div>`).join("")}
    </div>${saLegend()}</div></div>
    <div id="sac_miss"></div>
    <div class="cap">Figure 2's clade counts over the clade definition. A, C: over k at
      m<sub>T</sub> = ${mtPct(settings.mt)}%; B, D: over m<sub>T</sub> at k = ${settings.k}.
      Each line is one scenario, the band the bootstrap 95% interval of the mean over
      simulations, the dashed rule the setting in force; burn-in ${settings.burnin ? "excluded" : "included"}.
      Each panel has its own y axis.</div>`;
  /* each panel its own y: m_T = 0 makes clades of single lineages, orders of magnitude more of them */
  SA_F2.forEach(([key, ylab]) => {
    walks.forEach(w => { const cv = document.getElementById(`sac2_${w.p}_${key}`);
      if (cv) linesOverLevels(cv, {levels: w.levels, mark: w.mark, ribbon: true, height: 200, zero: true,
        xlab: w.xlab, ylab, fmtY: v => fmt(v, Math.abs(v) < 10 ? 1 : 0), series: saSeries(w.per, key)}); });
  });
  const miss = walks.map(w => [w.xlab, saMissing(w.levels, w.per)]).filter(([, m]) => m);
  saSay("sac_miss", miss.length ? `<div class="err">No clade build at ${miss.map(([l, m]) => `${l}: ${m}`).join("; ")}.
    The clade builds come from the HPC (<code>figures_gui/prepare.py --slurm</code>).</div>` : "");
}

/* ------------------------- S7, S8: outbreaks and cryptic outbreaks over the rules */

/* axis -> [label, level format, patch for a level, the level in force] */
const SA_OS = {
  brkF: ["outbreak peak F", v => brkPct(v), v => ({brkF: v}), () => +settings.brkF],
  brkH: ["cryptic hidden time H", v => v + " d", v => ({brkH: v}), () => +settings.brkH],
  brkN: ["threshold N (hosts)", v => String(v), v => ({brkN: v}), () => +settings.brkN],
  sdWin: ["smoothing window", v => v + " d", v => ({sdWin: v}), () => +settings.sdWin],
  sdProm: ["peak prominence", v => fmt(v, 2), v => ({sdProm: v}), () => +settings.sdProm],
};
const SA_OS_CLUST = {
  k: ["shared-mutation threshold k", v => String(v), v => ({k: v}), () => +settings.k],
  mt: ["minimum transmissions m_T", v => mtPct(v) + "%", v => ({mt: v}), () => +settings.mt],
};
/* tab -> [metric key, y label, the parameters that enter it]. H and f decide
   which outbreaks are cryptic, not how many there are (H and N). */
const SA_OS_METRIC = {
  saout: ["brk", "outbreaks per simulation", ["brkF", "sdWin", "sdProm", "k", "mt"]],
  sacry: ["cry", "cryptic per simulation", ["brkF", "brkH", "brkN", "sdWin", "sdProm", "k", "mt"]],
};
const saOsParam = p => SA_OS[p] || SA_OS_CLUST[p];
const saOsVals = p => {
  const base = SA_OS[p] ? ((SA_LEVELS.outbreak || {})[p] || []) : (AXES[p] || []);
  return [...new Set([...base.map(Number), saOsParam(p)[3]()])].sort((a, b) => a - b);
};

function saOsRail(rail) {
  rail.append(railFocus());
  rail.append(dataCard(`Every panel walks one parameter, every other as set: the detection
    and cryptic rules on <a href="#sweep">Outbreak detection</a> and <a href="#cryptic">Cryptic
    outbreaks</a>, k and m<sub>T</sub> on <a href="#clustering">Clustering</a>.`));
}

async function renderSaOs(main, id) {
  const tok = ++saToken, [mk, ylab, params] = SA_OS_METRIC[id];
  const plan = params.map(p => { const [label, fmtL, patchOf, now] = saOsParam(p), vals = saOsVals(p);
    return {p, label, patchOf, vals, levels: vals.map(fmtL), mark: fmtL(now()),
            urls: vals.map(v => "/api/explore_panel?" + swWithSettings(patchOf(v), () => exploreQuery({mf: 0}))),
            per: vals.map(() => null)}; });
  main.innerHTML = `<div class="plot"><div class="c4wrap"><div class="sagrid">${plan.map((x, i) =>
      `<div><h4>${figLetter(null, saLetter(i), false)}</h4><canvas id="${id}_${x.p}"></canvas></div>`).join("")}
    </div>${saLegend()}</div></div>
    <div class="note" id="${id}_status"></div><div id="${id}_miss"></div>
    <div class="cap">${mk === "brk" ? "Outbreaks" : "Cryptic outbreaks"} per simulation, Figure 5's own pass, with one parameter walked per panel
      (its x axis) and every other as set. Each line is one scenario, the band its bootstrap
      95% interval of the mean over simulations, the dashed rule the setting in force. One y
      axis for every panel, so a steeper line is a parameter that moves the count more.${mk === "brk"
      ? " H and N are not shown: they decide which outbreaks are cryptic, not how many there are." : ""}</div>`;
  const draw = () => {
    const ylim = yWindow(plan.flatMap(x => saSeries(x.per, mk)), {zero: true, pct: false});
    plan.forEach(x => { const cv = document.getElementById(`${id}_${x.p}`);
      if (cv) linesOverLevels(cv, {levels: x.levels, mark: x.mark, ribbon: true, height: 190, ylim,
        xlab: x.label, ylab, fmtY: v => fmt(v, Math.abs(v) < 10 ? 1 : 0), series: saSeries(x.per, mk)}); });
  };
  draw();
  /* the browser-side rules (F, H) reuse one answer: each url is fetched once */
  const got = {}, todo = [...new Set(plan.flatMap(x => x.urls))];
  for (let i = 0; i < todo.length; i++) {
    if (tok !== saToken || activeTabId !== id) return;
    saSay(`${id}_status`, `measuring ${i} of ${todo.length}…`);
    got[todo[i]] = await saGet(todo[i], `Figure 5, ${ylab}`);
    if (tok !== saToken) return;
    let any = false;
    plan.forEach(x => x.vals.forEach((v, j) => { if (x.per[j] === null && got[x.urls[j]]) { any = true;
      x.per[j] = saErr(got[x.urls[j]]) || saFig5(got[x.urls[j]], x.patchOf(v)); } }));
    if (any) draw();
  }
  saSay(`${id}_status`, "");
  const miss = plan.map(x => [x.label, saMissing(x.levels, x.per)]).filter(([, m]) => m);
  saSay(`${id}_miss`, miss.length ? `<div class="err">Not measured at ${miss.map(([l, m]) => `${l}: ${m}`).join("; ")}.</div>` : "");
}

registerTab({
  id: "saclust", group: "supp", num: "S6", title: "Sensitivity to clustering", viewId: "viewSaClust",
  lede: "Clades per simulation and median clade size over k and over m<sub>T</sub>.",
  rail: saClustRail,
  render: renderSaClust,
});
registerTab({
  id: "saout", group: "supp", num: "S7", title: "Outbreaks over the rules", viewId: "viewSaOut",
  lede: "Outbreaks per simulation over every rule that enters them, one at a time.",
  rail: saOsRail,
  render: main => renderSaOs(main, "saout"),
});
registerTab({
  id: "sacry", group: "supp", num: "S8", title: "Cryptic outbreaks over the rules", viewId: "viewSaCry",
  lede: "Cryptic outbreaks per simulation over every rule that enters them, one at a time.",
  rail: saOsRail,
  render: main => renderSaOs(main, "sacry"),
});
registerTab({
  id: "s9ctl", group: "supp", num: "S9", title: "Hidden times", viewId: "viewS9",
  lede: "The hidden times of Figure 5's cryptic outbreaks, one panel per scenario: each cryptic "
      + "outbreak's intra-host against its between-host hidden time.",
  rail: rail_s9,
  render: render_s9,
});
