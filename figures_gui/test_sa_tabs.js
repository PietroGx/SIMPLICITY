/* S1-S5 (trees, one tab per scenario), S6 (clustering sensitivity), S7 and S8
   (outbreaks and cryptic outbreaks over the rules) and S9 (control's hidden
   times) against a running studio.

     python -I figures_gui/server.py --stamp 2 --port 8619 &
     node figures_gui/test_sa_tabs.js [http://127.0.0.1:8619] [--skip-s6]

   The sensitivity tabs are only as good as their claim to be "the figure's own
   measurement at another setting", so the core checks hold them to that:
   saFig5 at no patch must give the per-simulation means of swScenCounts, the
   counting Cryptic by scenario and Figure 5's panel A share (check_app.js pins
   those two together); under a patch it must equal swScenCounts under the same
   patch; and a patch must never leak into the settings. The renders count draw
   calls per canvas, since an empty frame looks like a boring chart.
*/
const fs = require("fs"), path = require("path"), vm = require("vm"), http = require("http");

const realTimeout = setTimeout;
const wait = ms => new Promise(r => realTimeout(r, ms));
const ARGS = process.argv.slice(2), SKIP_S6 = ARGS.includes("--skip-s6");
const BASE = (ARGS.find(a => a.startsWith("http")) || "http://127.0.0.1:8619").replace(/\/$/, "");
const WEB = path.join(__dirname, "web");
const F = require(path.join(__dirname, "fakedom.js"));

F.El.prototype.append = function (...cs) { cs.forEach(c => this.children.push(c)); };
F.El.prototype.prepend = function (...cs) { cs.forEach(c => this.children.unshift(c)); };
if (!F.El.prototype.closest) F.El.prototype.closest = function () { return null; };
/* one context per canvas element, so a cell or facet that drew nothing shows */
const CTXS = [];
F.El.prototype.getContext = function () {
  if (!this._ctx) { this._ctx = F.mkCtx(); this._ctx.el = this; }
  /* a canvas the last render drew is reused by id: count it afresh */
  if (!CTXS.includes(this._ctx)) { this._ctx.ops = 0; CTXS.push(this._ctx); }
  return this._ctx;
};

function httpGet(url) {
  return new Promise((res, rej) => {
    http.get(url, r => {
      let b = "";
      r.on("data", d => b += d);
      r.on("end", () => res({ok: r.statusCode < 400, status: r.statusCode, body: b}));
    }).on("error", rej);
  });
}
global.fetch = async u => {
  const url = String(u);
  const r = await httpGet(url.startsWith("http") ? url : BASE + url);
  return {ok: r.ok, status: r.status,
          async json() { return JSON.parse(r.body); },
          async text() { return r.body; }};
};
global.AbortController = class { constructor() { this.signal = {aborted: false}; }
                                 abort() { this.signal.aborted = true; } };
global.URLSearchParams = URLSearchParams;
global.window = global;
global.setInterval = () => 0;

let pass = 0, fail = 0;
const ck = (c, m) => { c ? pass++ : fail++; console.log((c ? "  ok   " : "  FAIL ") + m); };
const near = (a, b) => (a === null && b === null) || Math.abs(a - b) < 1e-9;

const SCRIPTS = fs.readFileSync(path.join(WEB, "index.html"), "utf8")
  .match(/<script src="([^"]+)"><\/script>/g)
  .map(s => s.replace(/.*src="|"><\/script>/g, ""));

async function main() {
  const up = await httpGet(BASE + "/api/index").catch(() => null);
  if (!up || !up.ok) { console.log(`server not answering at ${BASE}`); process.exit(2); }
  F.REG.clear();
  global.document.body = F.$el("body");
  const ctx = vm.createContext(global);
  for (const s of SCRIPTS)
    new vm.Script(fs.readFileSync(path.join(WEB, s), "utf8"), {filename: s}).runInContext(ctx);
  const peek = expr => new vm.Script(`(${expr})`).runInContext(ctx);
  await peek("loadAxes()");
  peek("startStudio()");

  /* ---- the levels are the file's, one copy */
  const file = JSON.parse(fs.readFileSync(path.join(__dirname, "sa_levels.json"), "utf8")).outbreak;
  ck(JSON.stringify(peek("SA_LEVELS.outbreak")) === JSON.stringify(file),
     "S7/S8's levels in the page are sa_levels.json's, through /api/index");
  ck(peek(`Object.keys(SA_OS).every(k => (SA_LEVELS.outbreak || {})[k])`),
     "every rule S7/S8 walks has levels");

  /* ---- Figure 2 extraction, on payloads shaped like the endpoints' */
  global.__A = {scenarios: {control: {seeds: [
    {seed: "a", per_value: [{m: 0.01, clades: 4, median_size: 3}, {m: 0.1, clades: 1, median_size: 9}]},
    {seed: "b", per_value: [{m: 0.01, clades: 6, median_size: 5}, {m: 0.1, clades: 3, median_size: 7}]}]}}};
  const f2 = peek("saFig2(__A, 0.1)");
  ck(near(f2.control.clades.mean, 2) && near(f2.control.median_size.mean, 8),
     `saFig2 reads the asked m_T only: clades ${f2.control.clades.mean}, size ${f2.control.median_size.mean} at m_T = 10%`);
  ck(JSON.stringify(f2.SOT) === "{}", "saFig2: a scenario with no seeds is empty, not zero");
  /* ---- Figure 5, live: the figure's own counting */
  global.__D = await peek(`apiGet("/api/explore_panel?" + exploreQuery({mf: 0}))`);
  ck(!!(global.__D && global.__D.scenarios), "Figure 5's panel answers at the settings in force");
  const cmp = patch => peek(`(() => {
    const P = ${JSON.stringify(patch)};
    const C = swWithSettings(P, () => swScenCounts(__D)), S = saFig5(__D, P), m = a => a.reduce((t, x) => t + x, 0) / a.length;
    return SCENARIOS.map(sc => ({sc, n: C[sc].brk.length, brk: [m(C[sc].brk), (S[sc].brk || {}).mean],
                                 cry: [m(C[sc].cry), (S[sc].cry || {}).mean], nS: (S[sc].brk || {}).n}));
  })()`);
  for (const patch of [{}, {brkF: 0.2}, {brkH: 15}, {brkH: 120}, {brkF: 0.1, brkH: 30}]) {
    const rows = cmp(patch);
    const bad = rows.filter(r => !near(r.brk[0], r.brk[1]) || !near(r.cry[0], r.cry[1]) || r.n !== r.nS);
    ck(!bad.length, `saFig5 ${JSON.stringify(patch)} = swScenCounts per simulation: `
       + rows.map(r => `${r.sc} ${r.brk[1].toFixed(2)}/${r.cry[1].toFixed(2)}`).join(", ")
       + (bad.length ? `  -- off: ${bad.map(r => r.sc).join(", ")}` : ""));
  }
  const before = peek("JSON.stringify([settings.brkF, settings.brkH, settings.p3Source])");
  peek(`saFig5(__D, {brkF: 0.5, brkH: 365})`);
  ck(peek("JSON.stringify([settings.brkF, settings.brkH, settings.p3Source])") === before,
     "a patch leaves the settings as they were");
  /* ---- S7, S8: one panel per parameter that enters the metric, every level measured */
  for (const [id, want] of [["saout", ["brkF", "sdWin", "sdProm", "k", "mt"]],
                            ["sacry", ["brkF", "brkH", "brkN", "sdWin", "sdProm", "k", "mt"]]]) {
    CTXS.length = 0;
    peek(`showTab("${id}")`);
    peek(`staleTabs.add("${id}")`);
    await peek(`renderTab(tabById("${id}"))`);
    for (let i = 0; i < 4800 && ((F.REG.get(`${id}_status`) || {}).innerHTML || "") !== ""; i++) await wait(25);
    const html = (F.REG.get(`${id}_main`) || {}).innerHTML || "", miss = (F.REG.get(`${id}_miss`) || {}).innerHTML || "";
    const re = new RegExp(`^${id}_`);
    const drew = new Set(CTXS.filter(c => c.ops > 0 && re.test(c.el.id || "")).map(c => c.el.id.slice(id.length + 1)));
    ck(JSON.stringify([...drew].sort()) === JSON.stringify([...want].sort()) && !miss && !/undefined|NaN/.test(html),
       `${tabHeading(peek(`tabById("${id}")`))}: panels for ${[...drew].join(", ")}${miss ? " -- " + miss.replace(/<[^>]+>/g, "") : ", every level measured"}`);
    ck(!/<h3/.test(html) && /class="c4leg"/.test(html), `${id}: no title, the scenarios' key on the right`);
  }

  /* ---- S9: every scenario's scatter, no bars */
  CTXS.length = 0;
  peek(`showTab("s9ctl")`); peek(`staleTabs.add("s9ctl")`);
  await peek(`renderTab(tabById("s9ctl"))`);
  const s9 = (F.REG.get("s9ctl_main") || {}).innerHTML || "";
  const s9sc = [...s9.matchAll(/id="p9_bo_(\w+)"/g)].map(m => m[1]);
  ck(!/p9_bars/.test(s9) && s9sc.length === 5   /* every scenario has cryptic outbreaks under the defaults */
     && s9sc[0] === "control" && /<h5>Panels<\/h5>/.test(s9) && !/<h3/.test(s9.split("f5notes")[0]),
     `S9: one panel per scenario (${s9sc.join(", ")}), no A, no titles, the panels named in the key`);
  ck(s9sc.every(sc => CTXS.some(c => c.ops > 0 && c.el.id === "p9_bo_" + sc)), "S9: every scatter drew");
  peek(`showTab("panel3")`); peek(`staleTabs.add("panel3")`);
  await peek(`renderTab(tabById("panel3"))`);
  const f5 = (F.REG.get("panel3_main") || {}).innerHTML || "";
  ck(/p3_bars/.test(f5) && !/p3_bo_/.test(f5), "Figure 5: A only, the scatter panels are S9");

  /* ---- S1-S5: one tab per scenario, one tree per simulation */
  ck(JSON.stringify(peek(`SCENARIOS.map(sc => tabById("trees_" + sc).num)`)) === JSON.stringify(["S1", "S2", "S3", "S4", "S5"]),
     "trees: S1-S5, one tab per scenario in scenario order");
  CTXS.length = 0;
  peek(`showTab("trees_HIV_high")`);     // the walk stops when its tab is not active
  peek(`staleTabs.add("trees_HIV_high")`);
  await peek(`renderTab(tabById("trees_HIV_high"))`);
  for (let i = 0; i < 1200 && CTXS.filter(c => c.ops > 0 && !c.el.id).length < 50; i++) await wait(25);
  const th = (F.REG.get("trees_HIV_high_main") || {}).innerHTML || "";
  ck(!/<h3/.test(th) && /class="c4leg"/.test(th), "trees: no title, the key on the right");
  const cells = (th.match(/class="trcell"/g) || []).length;
  const drewT = CTXS.filter(c => c.ops > 0 && !c.el.id).length;   // the cells' canvases carry no id
  // fakedom hands out a fresh canvas per lookup, so each of the shell's renders adds 50
  ck(cells === 50 && drewT >= 50 && drewT % 50 === 0, `S4: ${cells} cells, every render drew 50 trees (${drewT / 50} render(s)) for HIV high`);

  /* ---- S6: clades per simulation and median size over k and m_T, whatever is on disk */
  if (SKIP_S6) { console.log(`\n${pass} passed, ${fail} failed (S6 skipped)`); process.exit(fail ? 1 : 0); }
  CTXS.length = 0;
  peek(`showTab("saclust")`);
  peek(`staleTabs.add("saclust")`);
  await peek(`renderTab(tabById("saclust"))`);
  const sh6 = (F.REG.get("saclust_main") || {}).innerHTML || "", ms = (F.REG.get("sac_miss") || {}).innerHTML || "";
  const drew6 = new Set(CTXS.filter(c => c.ops > 0 && /^sac2_/.test(c.el.id || "")).map(c => c.el.id));
  ck(drew6.size === 4 && ["k_clades", "mt_clades", "k_median_size", "mt_median_size"].every(x => drew6.has("sac2_" + x)),
     `S6: ${drew6.size} of 4 panels drew${ms ? " -- " + ms.replace(/<[^>]+>/g, "").replace(/\s+/g, " ").slice(0, 160) : ""}`);
  ck(!/undefined|NaN/.test(sh6) && !/<h3/.test(sh6) && /class="c4leg"/.test(sh6), "S6: no undefined or NaN, no title, key on the right");

  console.log(`\n${pass} passed, ${fail} failed`);
  process.exit(fail ? 1 : 0);
}
main().catch(e => { console.log("crashed: " + (e.stack || e)); process.exit(1); });
