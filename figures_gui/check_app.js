/* Renders every tab of the studio headlessly against a RUNNING server.

     python -I figures_gui/server.py &
     node figures_gui/check_app.js [http://127.0.0.1:8600] [<experiment, e.g. impact_long_shedders_2>]

   Without an experiment it renders the server's --stamp one. With one, the
   page boots as if opened at ?exp=<it>, and every request must carry it.

   Replaces check_pages.js, which rendered nine separate documents. The studio
   is one document now, so this loads the scripts index.html loads, in that
   order, and then renders each registered tab.

   Three things it checks that the per-page version could not:

     no repeated call   a render must not fetch one URL twice, and switching to
                        a tab already rendered must fetch nothing at all
     superseding        changing a setting mid-flight must not leave the answer
                        to the abandoned value on screen
     a pending label    every endpoint slower than the threshold must report
                        something for the indicator to show
*/
const fs = require("fs"), path = require("path"), vm = require("vm"), http = require("http");

const realTimeout = setTimeout;
const wait = ms => new Promise(r => realTimeout(r, ms));

const BASE = (process.argv[2] || "http://127.0.0.1:8600").replace(/\/$/, "");
const ASK_EXP = process.argv[3] || "";
const WEB = path.join(__dirname, "web");
const F = require(path.join(__dirname, "fakedom.js"));

F.El.prototype.append = function (...cs) { cs.forEach(c => this.children.push(c)); };
F.El.prototype.prepend = function (...cs) { cs.forEach(c => this.children.unshift(c)); };
if (!F.El.prototype.addEventListener)
  F.El.prototype.addEventListener = function () {};
if (!F.El.prototype.closest)
  F.El.prototype.closest = function () { return null; };

function httpGet(url) {
  return new Promise((res, rej) => {
    http.get(url, r => {
      let b = "";
      r.on("data", d => b += d);
      r.on("end", () => res({ok: r.statusCode < 400, status: r.statusCode, body: b}));
    }).on("error", rej);
  });
}

/* Every fetch the app makes, in order, so a repeat is visible. */
let fetchLog = [], postLog = [];
global.fetch = async (u, opt) => {
  const url = String(u);
  /* one exception: Figure 1 starts its own local build when stale or missing
     (tab_fig1.js f1Rebuild). Answered here, never sent: no check builds it. */
  if (opt && opt.method === "POST" && url.split("?")[0] === "/api/rebuild/fig1") {
    postLog.push(url);
    return {ok: false, status: 409, async json() { return {started: false, msg: "check_app does not build"}; }};
  }
  if (opt && opt.method === "POST") throw new Error("a render must not POST");
  fetchLog.push(url);
  const r = await httpGet(url.startsWith("http") ? url : BASE + (url.startsWith("/") ? "" : "/") + url);
  return {ok: r.ok, status: r.status,
          async json() { return JSON.parse(r.body); },
          async text() { return r.body; }};
};
global.alert = () => {};
global.AbortController = class { constructor() { this.signal = {aborted: false}; }
                                 abort() { this.signal.aborted = true; } };
global.URLSearchParams = URLSearchParams;
global.history = {replaceState: () => {}};
global.location = {hash: "", pathname: "/", search: ASK_EXP ? "?exp=" + encodeURIComponent(ASK_EXP) : ""};
global.window = global;
global.setInterval = () => 0;
global.getComputedStyle = () => ({getPropertyValue: () => "#888"});
global.Path2D = class { moveTo() {} lineTo() {} arc() {} closePath() {} };

let store = {};
global.localStorage = {getItem: k => (k in store ? store[k] : null),
                       setItem: (k, v) => { store[k] = String(v); },
                       removeItem: k => { delete store[k]; }};

let pass = 0, fail = 0;
const ck = (c, m) => { c ? pass++ : fail++; console.log((c ? "  ok   " : "  FAIL ") + m); };

const LISTED = fs.readFileSync(path.join(WEB, "index.html"), "utf8")
  .match(/<script src="([^"]+)"><\/script>/g)
  .map(s => s.replace(/.*src="|"><\/script>/g, ""));
/* A tab listed before its file exists 404s in a browser and boots without it;
   do the same here rather than fail. */
const MISSING = LISTED.filter(s => !fs.existsSync(path.join(WEB, s)));
const SCRIPTS = LISTED.filter(s => !MISSING.includes(s));
const GROUPS = ["explore", "figures", "supp", "tools"];

async function main() {
  const up = await httpGet(BASE + "/api/index").catch(() => null);
  if (!up || !up.ok) {
    console.log(`server not answering at ${BASE} -- start figures_gui/server.py first`);
    process.exit(2);
  }

  F.REG.clear();
  const body = F.$el("body");
  global.document.body = body;
  const ctx = vm.createContext(global);
  console.log(`loading ${SCRIPTS.length} scripts`
              + (MISSING.length ? ` (not on disk yet, skipped: ${MISSING.join(", ")})` : ""));
  for (const s of SCRIPTS) {
    try {
      new vm.Script(fs.readFileSync(path.join(WEB, s), "utf8"), {filename: s}).runInContext(ctx);
    } catch (e) {
      ck(false, `${s}: ${e.message}`);
      process.exit(1);
    }
  }
  ck(true, `all ${SCRIPTS.length} scripts loaded without throwing`);

  /* The modules declare `tabs` and `settings` with const, so they live in the
     context's lexical scope, exactly as separate <script> tags share one in a
     browser. They are not properties of globalThis, so reach them by evaluating
     in the same context rather than off `global`. */
  const peek = expr => new vm.Script(`(${expr})`).runInContext(ctx);
  const tabs = peek("tabs");
  ck(Array.isArray(tabs) && tabs.length >= 10,
     `${tabs ? tabs.length : 0} tabs registered`);

  // one source of truth: no tab may define its own settings copy
  ck(typeof peek("settings") === "object", "a single settings object exists");
  const ids = tabs.map(t => t.id);
  ck(new Set(ids).size === ids.length, `tab ids are unique: ${ids.join(", ")}`);
  const views = tabs.map(t => t.viewId);
  ck(new Set(views).size === views.length, "view ids are unique");

  /* index.html awaits this before the first render, so the checker must too:
     the rail's build-parameter sliders take their stops from the grid's axes,
     and with none they would be dead rather than wrong. */
  /* index.html's own inline script, which the checker does not run: both
     wirings are part of the boot, and a selection that never clears or a rise
     band whose two ends drift apart would otherwise go unseen. */
  peek("wireRiseBand()");
  peek("wireCladeSelection()");

  /* The experiment picker: the page boots on ?exp= (or the server's default),
     and every request names it, so two browser tabs can show two experiments. */
  const exps = JSON.parse((await httpGet(BASE + "/api/experiments")).body);
  const expTags = (exps.experiments || []).map(x => x.tag);
  ck(expTags.length >= 1 && expTags.includes(exps.default),
     `/api/experiments lists ${expTags.join(", ")}; default ${exps.default}`);
  await peek("studioExpBoot()");
  const EXP = peek("STUDIO_EXP");
  ck(EXP === (ASK_EXP || exps.default), `the page shows ${EXP}${ASK_EXP ? " as asked" : ", the server's default"}`);
  for (const t of expTags) {
    const r = await httpGet(`${BASE}/api/index?exp=${encodeURIComponent(t)}`);
    const got = r.ok ? (JSON.parse(r.body).experiment || {}).tag : `HTTP ${r.status}`;
    ck(got === t, `/api/index?exp=${t} answers for ${got}`);
  }
  const bogus = await httpGet(`${BASE}/api/index?exp=test_no_such_experiment_1`);
  ck(bogus.status === 400, `an unknown experiment is refused (${bogus.status})`);
  ck(peek(`apiUrl("/api/run?scenario=SOT&seed=0")`) === `/api/run?scenario=SOT&seed=0&exp=${encodeURIComponent(EXP)}`
     && peek(`apiUrl("/api/runs")`) === `/api/runs?exp=${encodeURIComponent(EXP)}`,
     "apiUrl appends the experiment to an /api/ url, with or without a query");
  /* Figure 2's shortlist is the experiment's own; every other setting is shared */
  {
    const keep = [peek("settings.f2Seeds"), peek("settings.k")];
    peek(`settings.f2Seeds = "3, 7", mirrorSettings()`);
    peek(`settingsUseExperiment("test_check_app_exp_#1")`);
    peek(`settings.f2Seeds = "11", settings.k = 10, mirrorSettings()`);
    peek(`settingsUseExperiment(${JSON.stringify(EXP)})`);
    ck(peek("settings.f2Seeds") === "3, 7" && peek("settings.k") === 10,
       `switching experiment brings back its own f2Seeds (${peek("settings.f2Seeds")}) and keeps the shared k`);
    peek(`settings.f2Seeds = ${JSON.stringify(keep[0])}, settings.k = ${keep[1]}, mirrorSettings()`);
    peek(`localStorage.removeItem("studio@test_check_app_exp_#1")`);
  }
  await peek("loadAxes()");
  const axes = peek("AXES");
  const upAxes = (JSON.parse(up.body) || {}).axes || {};
  ck(axes && Object.keys(axes).length > 0,
     `build grid axes loaded: ${Object.keys(axes || {}).join(", ")}`);
  ck(JSON.stringify(axes) === JSON.stringify(upAxes),
     "the rail's axes are the server's, not a second copy");

  peek("startStudio()");
  {
    const nav0 = (F.REG.get("body").children || []).find(c => c.className === "tabs");
    const picker = ((nav0 && nav0.children) || []).find(c => c.className === "expsel");
    const opts = picker ? [...picker.innerHTML.matchAll(/<option value="([^"]+)"( selected)?/g)] : [];
    ck(!!picker && opts.length === expTags.length && opts.filter(m => m[2]).map(m => m[1]).join() === EXP,
       `the header's picker offers ${opts.length} experiment(s), ${EXP} selected`);
  }
  const GLOBAL_API = ["/api/experiments", "/api/presets", "/api/studio_sets", "/api/storyline",
                      "/api/storyline_img", "/api/jobs", "/api/count_tests"];

  /* Nav groups: the shell's order is the contract, every tab names one of
     them, and the nav draws them in that order with tabs in registration order. */
  ck(JSON.stringify(peek("TAB_GROUPS.map(g => g.id)")) === JSON.stringify(GROUPS),
     `shell defines the groups ${GROUPS.join(", ")} in that order`);
  const badGroup = tabs.filter(t => !GROUPS.includes(t.group)).map(t => t.id);
  ck(badGroup.length === 0, "every tab names a valid group"
     + (badGroup.length ? ` -- not: ${badGroup.join(", ")}` : ""));
  ck(!ids.includes("figure"), "the retired Figure tab is not registered");
  const nav = (F.REG.get("body").children || []).find(c => c.className === "tabs");
  const navHtml = nav ? nav.innerHTML : "";
  const navGroups = [...navHtml.matchAll(/data-group="([^"]+)"/g)].map(m => m[1]);
  ck(JSON.stringify(navGroups) === JSON.stringify(GROUPS),
     `nav shows the four groups in order: ${navGroups.join(", ")}`);
  const labels = [...navHtml.matchAll(/class="glab">([^<]+)</g)].map(m => m[1]);
  ck(JSON.stringify(labels) === JSON.stringify(
       ["Data exploration", "Figures", "Supplementary", "Tools"]),
     `nav group labels: ${labels.join(" | ")}`);
  const navTabs = [...navHtml.matchAll(/data-tab="([^"]+)"/g)].map(m => m[1]);
  const wantTabs = GROUPS.flatMap(g => tabs.filter(t => t.group === g).map(t => t.id));
  ck(JSON.stringify(navTabs) === JSON.stringify(wantTabs),
     `nav order, registration order inside a group: ${navTabs.join(", ")}`);
  const figs = tabs.filter(t => t.group === "figures").map(t => t.id).filter(i => i !== "fig1");
  ck(JSON.stringify(figs) === JSON.stringify(["clades4", "panel2", "panel1", "panel3"]),
     `figures are clades4, panel2, panel1, panel3 after fig1: ${figs.join(", ")}`);

  for (const tab of tabs) {
    fetchLog = [];
    peek(`showTab(${JSON.stringify(tab.id)})`);
    /* panel 4 takes about 8 s, panel + sens at ~4 s each, past the old 4 s */
    for (let i = 0; i < 600; i++) {
      await wait(25);
      const m = F.REG.get(`${tab.id}_main`);
      if (m && m.innerHTML.length > 300 && !/class="loading"/.test(m.innerHTML)) break;
    }
    const main = F.REG.get(`${tab.id}_main`);
    /* errorBox() is appended as an element, so it lands in children rather than
       innerHTML. Fold both in, or a failed render reads as a silent empty one. */
    const kids = main ? (main.children || []) : [];
    const kidText = kids.map(c => (c.className === "err" ? "ERROR: " : "")
                                  + (c.textContent || c.innerHTML || "")).join(" ");
    const html = (main ? main.innerHTML : "") + kidText;
    if (/ERROR:/.test(kidText)) console.log("         " + kidText.slice(0, 200));
    const label = `${tab.id}`;
    ck(!!main, `${label}: built its main region`);
    ck(html.length > 200, `${label}: rendered ${html.length}B`);
    ck(!/class="loading"/.test(html), `${label}: left the loading state`);
    const errs = /class="err"/.test(html) || /ERROR:/.test(kidText);
    ck(!errs, `${label}: no error panel`);
    const LEAK = />\s*(undefined|NaN)\s*</i, LEAK2 = /(undefined|NaN)\s*(%|d\b|days)/i;
    const bad = LEAK.test(html) || LEAK2.test(html) || /\[object Object\]/.test(html);
    if (bad) {
      const m2 = html.match(/.{0,70}(>\s*(undefined|NaN)\s*<|(undefined|NaN)\s*(%|d\b)|\[object Object\]).{0,40}/i);
      console.log("         context: " + (m2 ? m2[0].replace(/\s+/g, " ") : "?"));
    }
    ck(!bad, `${label}: no undefined/NaN leaked into the markup`);

    const noExp = fetchLog.filter(u => u.startsWith("/api/") && !GLOBAL_API.includes(u.split("?")[0])
      && new URLSearchParams(u.split("?")[1] || "").get("exp") !== EXP);
    ck(noExp.length === 0, `${label}: every request names the experiment` + (noExp.length ? ` -- not ${noExp[0]}` : ""));
    const dupes = fetchLog.filter((u, i) => fetchLog.indexOf(u) !== i);
    ck(dupes.length === 0,
       `${label}: fetched ${fetchLog.length} URL(s), none twice`
       + (dupes.length ? ` -- repeated ${dupes[0]}` : ""));

    /* A second visit must be free -- unless the first ERRORED, in which case
       retrying is the wanted behaviour and refetching is correct. */
    if (!errs) {
      /* a tab that draws, then fills in (S2's Figure 5 levels), is revisited
         only once its first visit has nothing left in flight */
      for (let i = 0; i < 1200 && peek("apiInflight.size"); i++) await wait(25);
      fetchLog = [];
      peek(`showTab(${JSON.stringify(tab.id)})`);
      await wait(60);
      ck(fetchLog.length === 0, `${label}: revisiting fetched nothing${fetchLog.length ? " -- fetched " + fetchLog.slice(0, 3).join(", ") : ""}`);
    }
  }

  const f1Stale = !!(peek("f1Last") && peek("f1Last").index && peek("f1Last").index.stale);
  ck(postLog.length === (f1Stale ? 1 : 0),
     `Figure 1 asks for its local build only when stale: ${postLog.length} POST(s), stale=${f1Stale}`);

  // every endpoint the app uses must have a pending label to show
  const labelled = Object.keys(peek("API_LABELS") || {});
  const used = [...new Set(SCRIPTS.flatMap(s =>
    [...fs.readFileSync(path.join(WEB, s), "utf8")
       .matchAll(/["'`](\/api\/[a-z0-9_]+)/g)].map(m => m[1])))];
  const unlabelled = used.filter(u => !labelled.includes(u));
  ck(unlabelled.length === 0,
     `every endpoint has a pending label` + (unlabelled.length ? ` -- missing ${unlabelled}` : ""));

  /* The Muller's band hit test, against the geometry that was actually drawn:
     the middle of each band, at its thickest sample, must map back to that
     band. An off-by-one in the x or y mapping selects a neighbouring clade,
     which looks like a working feature pointing at the wrong lineage. */
  peek('showTab("sweep")');
  for (let i = 0; i < 160; i++) {
    await wait(25);
    if (peek("sweepMuller")) break;
  }
  const mull = peek("sweepMuller");
  let hitBad = 0, hitN = 0;
  for (const b of (mull && mull.bands) || []) {
    if (b.id === null) continue;
    let j = 0, thick = -1;
    for (let k = 0; k < b.lo.length; k++)
      if (b.hi[k] - b.lo[k] > thick) { thick = b.hi[k] - b.lo[k]; j = k; }
    if (!(thick > 0.01)) continue;        // too thin to click at all
    hitN++;
    if (mull.hit(mull.sx(j), mull.sy((b.lo[j] + b.hi[j]) / 2)) !== b.id) hitBad++;
  }
  ck(hitN > 0 && hitBad === 0,
     `Muller hit test: ${hitN - hitBad}/${hitN} bands select themselves`);
  ck(mull && mull.hit(-5, -5) === null && mull.hit(1e6, 1e6) === null,
     "a click outside the stack selects nothing");

  /* Selecting one, end to end: the painter must report it as selected and the
     cell that matches it must be marked, or the band pops out against a grid
     where nothing says which row it is. */
  /* Not every band has a cell: the founding clade and clades with no defining
     mutation are outside fig2's pool by design, and the biggest band is
     usually the founder. So try bands until one lands in the grid. */
  const bandIds = mull.bands.filter(b => b.id !== null).map(b => b.id);
  let popped = null, marked = null;
  for (const id of bandIds) {
    peek(`setSetting("clade", ${JSON.stringify(id)})`);
    await wait(220);
    if (peek("sweepMuller").selected === id) popped = id;
    /* The cells live in #rl_grid, whose innerHTML the tab sets directly; the
       fake DOM does not fold a child's markup back into its parent's. */
    const gr = F.REG.get("rl_grid");
    const h = gr ? gr.innerHTML : "";
    if (/rcell[^"]*\bsel\b/.test(h)) { marked = id; break; }
  }
  ck(popped !== null,
     `the painter pops out the selected clade: ${JSON.stringify(popped)}`);
  ck(marked !== null,
     `the matching cell in the grid is marked: ${JSON.stringify(marked)}`);

  /* And it cannot outlive the run it names. */
  peek("setSetting('seed', 3)");
  ck(peek("settings.clade") === null, "changing the seed clears the selection");
  peek("setSetting('seed', 0)");

  /* The boot path: index.html snaps every build parameter before the first
     render. Run LAST, because it moves the whole rail off the defaults and the
     tabs above would then be measuring a different build. */
  for (const n of ["k", "mt", "win", "prom", "lo", "hi", "window"])
    peek(`setSetting(${JSON.stringify(n)}, ${JSON.stringify(
      Array.isArray(upAxes[n]) && typeof upAxes[n][0] === "number" ? 999 : "nope")})`);
  peek("snapBuildSettings()");
  const offGrid = ["k", "mt", "win", "prom", "lo", "hi", "window"]
    .filter(n => !(upAxes[n] || []).includes(peek(`settings.${n}`)));
  ck(offGrid.length === 0,
     "every build parameter lands on the grid before the first render"
     + (offGrid.length ? ` -- off: ${offGrid.join(", ")}` : ""));

  /* A build parameter may not come to rest between the grid's stops. A saved
     prom=0.5 against a grid of [0.10, 0.20] left the Sweep tab on the 9.2-day
     fallback, where m_F is never applied and nothing greys out. */
  for (const [name, bad, want] of [["prom", 0.5, 0.2], ["k", 15, 10],
                                   ["win", 61, 21], ["lo", 0.25, 0.1]]) {
    peek(`setSetting(${JSON.stringify(name)}, ${bad})`);
    peek(`sliderControl({setting: ${JSON.stringify(name)}, label: "x",
                         values: AXES[${JSON.stringify(name)}]})`);
    const got = peek(`settings.${name}`);
    ck(got === want, `${name}=${bad} snaps to the grid: ${got} (want ${want})`);
  }
  /* back to the operating point: the renders below must not need a build at
     whichever grid corner the checks above left behind (m_T among them) */
  peek(`setSettings(Object.fromEntries(BUILD_SETTINGS.map(n => [n, SETTING_DEFAULTS[n]])))`);

  /* A control that decides what the rail OFFERS has to rebuild it: a rail is
     built once per tab, so without the rebuild it kept whatever state it had
     when the tab was first opened. */
  for (const [tabId, setting, form, want] of [
        ["panel1", "p1Pal", "cvd", null],
        ["panel1", "p1Pal", "texture", null],
        ["panel1", "p1Pal", "normal", null],
        ["panel3", "f5Brackets", 0, null],
        ["panel3", "f5Brackets", 1, null],
        ["s9ctl", "f5Scale", "linear", null],
        ["s9ctl", "f5Scale", "loglog", null]]) {
    peek(`setSetting(${JSON.stringify(setting)}, ${JSON.stringify(form)})`);
    peek(`showTab(${JSON.stringify(tabId)})`);
    await wait(400);
    /* innerHTML is stored, not parsed (figures_gui/fakedom.js:1), so a
       parent does not carry its appended children's markup -- walk the tree. */
    const deep = el => !el ? "" :
      (el.innerHTML || "") + (el.children || []).map(deep).join("");
    const html = deep(F.REG.get(`${tabId}_rail`));
    const off = /type="checkbox"[^>]*disabled/.test(html);
    const boxes = (html.match(/Show the individual simulations/g) || []).length;
    const mainHtml = deep(F.REG.get(`${tabId}_main`));
    ck(mainHtml.length > 200 && !/class="err"|Not available/.test(mainHtml),
       `${setting}=${form}: renders without an error (${mainHtml.length}B)`
       + (mainHtml.length > 200 ? "" : ` -- at ${peek("buildQuery()")}; main: ${String(F.REG.get(`${tabId}_main`)?.textContent || "").slice(0, 160)}`));
    if (want === null) ck(boxes === 0, `${setting}=${form}: no runs box (${boxes})`);
    else ck(off === want && boxes === 1,
       `${setting}=${form}: the runs box is ${want ? "greyed" : "tickable"}`
       + ` (got ${off ? "greyed" : "tickable"}, ${boxes} box(es))`);
  }

  /* Figure 5 under the detection tabs' source counts what Cryptic by scenario
     counts: same request, and per scenario the same outbreak and cryptic totals
     as swScenCounts. */
  peek(`setSetting("p3Source", "sweep")`);
  const p3d = await peek(`apiGet(p3Url())`);
  ck(peek(`p3Url()`) === "/api/explore_panel?" + peek(`exploreQuery({mf: 0})`),
     "Figure 5 asks /api/explore_panel exactly what Cryptic by scenario asks");
  {
    ctx.__p3d = p3d;
    const cmp = peek(`(() => { const B = p3Breakouts(__p3d), C = swScenCounts(__p3d);
      return SCENARIOS.map(sc => { const s = a => a.reduce((t, x) => t + x, 0);
        return [sc, B[sc].nRuns, B[sc].cl.filter(c => c.ev).length, B[sc].cl.filter(c => c.cry).length,
                C[sc].brk.length, s(C[sc].brk), s(C[sc].cry)]; }); })()`);
    ck(cmp.every(([, a, b, c, d, e, f]) => a === d && b === e && c === f),
       `Figure 5's simulations/outbreaks/cryptic equal Cryptic by scenario's: `
       + cmp.map(r => `${r[0]} ${r[1]}/${r[2]}/${r[3]} vs ${r[4]}/${r[5]}/${r[6]}`).join("; "));
  }

  /* S9's between-host hidden time runs from first transmission to the first day
     N infected hosts carry the clade (/api/explore's per-clade `hosts`) for 7 days. A rule once stayed off the request, so the server measured
     at its own default whatever the rail said: set N away from that default, and
     recompute the crossing from the daily series /api/explore sends, for every
     cryptic outbreak of one simulation per scenario */
  {
    peek(`setSettings({brkN: 10})`);
    ctx.__p3d2 = await peek(`apiGet(p3Url())`);
    const sel = peek(`(() => { const B = p3Breakouts(__p3d2), out = [];
      SCENARIOS.forEach(sc => { const c = B[sc].cl.filter(c => c.cry && isNum(c.bh));
        const run = c.length ? c[0].run : null;
        c.filter(x => x.run === run).forEach(x => out.push([sc, x.run, x.name, x.tem, x.tTx, x.bh, x.t, x.ih])); });
      return out; })()`);
    let n = 0, bad = [], sum = 0;
    for (const [sc, run, name, tem, tTx, bh, t, ih] of sel) {
      const d = await peek(`apiGet("/api/explore?" + exploreQuery({scenario: ${JSON.stringify(sc)}, seed: ${run}, mf: 0}))`);
      const c = d.clades.find(x => x.name === name), T = d.t.slice(d.j0 || 0);
      /* on the host counts: the first run of >= N hosts from first appearance on that lasts 7 days or to the end */
      const Hn = c.hosts.slice(d.j0 || 0);
      const up = i => T[i] >= tem - 1e-9 && Hn[i] >= 10;
      let want = null;
      for (let i = 0; i < T.length && want === null; i++) {
        if (!up(i) || (i > 0 && up(i - 1))) continue;
        let e = i; while (e < T.length && up(e)) e++;
        if (e === T.length || T[e] - T[i] >= 7) want = Math.max(0, T[i] - tTx);
      }
      n++;
      if (want === null || Math.abs(bh - want) > 0.02) bad.push(`${sc} ${name}: ${bh} vs ${want}`);
      if (Math.abs(ih + bh - t) > 0.02) sum++;
    }
    ck(n > 0 && !bad.length, `N=10: between-host hidden time = first transmission to first day 10 infected hosts carry it for 7 days, `
       + `recomputed from /api/explore: ${bad.length} of ${n} off ${bad.slice(0, 3).join("; ")}`);
    ck(!sum, `intra-host + between-host hidden time = hidden time: ${sum} of ${n} off`);
    /* every outbreak: visible inside its first host before any transmission means
       0 between hosts and intra-host hidden time ending at the crossing */
    const [nAll, nPre, offs] = peek(`(() => { const B = p3Breakouts(__p3d2); let n = 0, pre = 0; const off = [];
      SCENARIOS.forEach(sc => B[sc].cl.filter(c => c.ev && isNum(c.bh)).forEach(c => { n++;
        const early = c.tCross < c.tTx; pre += early;
        const ih = (early ? c.tCross : c.tTx) - c.tEm, bh = early ? 0 : c.tCross - c.tTx;
        if (c.bh < 0 || Math.abs(c.ih - ih) > 0.02 || Math.abs(c.bh - bh) > 0.02) off.push(sc + " " + c.name + ": " + c.ih + "/" + c.bh); }));
      return [n, pre, off]; })()`);
    /* before its first transmission a clade is in one host: under N > 1 it cannot be visible then */
    ck(nPre === 0 && !offs.length, `N = 10: no outbreak visible before its first transmission (one host is under N); intra-host = first transmission - first appearance; `
       + `${nPre} visible earlier of ${nAll} outbreaks, ${offs.length} off ${offs.slice(0, 3).join("; ")}`);
  }
  peek(`setSettings({brkN: SETTING_DEFAULTS.brkN})`);

  /* A Cryptic outbreaks cell's dots open S9's popup on the same record: the
     fields swPeek builds from the cell's row must equal Figure 5's record of that
     clade (p3Breakouts), and p3DrawPeek must find the clade in the cell's
     /api/explore answer and draw it. */
  {
    const pick = peek(`(() => { const B = p3Breakouts(__p3d);
      for (const sc of SCENARIOS) { const c = B[sc].cl.find(c => c.cry && isNum(c.bh)); if (c) return [sc, c.run, c.name]; }
      return null; })()`);
    if (!pick) ck(false, "a cryptic outbreak to open the popup on");
    else {
      const [sc, run, name] = pick;
      ctx.__pk = await peek(`(async () => {
        const v = await runView(${JSON.stringify(sc)}, ${run}, settings.k, settings.mt);
        const d = await apiGet("/api/explore?" + exploreQuery({scenario: ${JSON.stringify(sc)}, seed: ${run}, mf: 0}));
        const r = prepareEpisodes(v, d, "cryptic").rows.find(r => r.name === ${JSON.stringify(name)});
        const cv = document.createElement("canvas"); cv.parentElement = {clientWidth: 240};
        if (r && r.brk) swPeek(cv, [[10, 10], [50, 20]], r, ${JSON.stringify(sc)}, ${run}, d.seed);
        const want = p3Breakouts(__p3d)[${JSON.stringify(sc)}].cl.find(c => c.run === ${run} && c.name === ${JSON.stringify(name)});
        const pc = document.createElement("canvas"); pc.parentElement = {clientWidth: 400};
        const g = pc.getContext("2d"), ops0 = g.ops, n0 = g.texts.length;
        const rec = cv._ptHit && cv._ptHit[0].text.rec;
        if (rec) p3DrawPeek(pc, d, rec, "sweep");
        return {cv, rec, want, drew: g.ops - ops0, msg: g.texts.slice(n0).join("|")};
      })()`);
      const {cv, rec, want, drew, msg} = ctx.__pk;
      const keys = ["t", "ih", "bh", "tp", "launch", "top", "rise", "cry", "tCross", "tEm", "tTx"];
      /* /api/explore_panel rounds days to 0.01 and frequencies to 1e-5; /api/explore does not */
      const near = (x, y, k) => typeof x !== "number" || typeof y !== "number" ? String(x) === String(y)
        : Math.abs(x - y) <= (["launch", "top"].includes(k) ? 1.1e-5 : 0.011);
      const off = rec && want ? keys.filter(k => !near(rec[k], want[k], k)) : keys;
      ck(!!rec && off.length === 0, `Cryptic outbreaks popup: ${sc} ${name}, the cell's record equals Figure 5's to its rounding`
         + (off.length ? ` -- off: ${off.map(k => `${k} ${rec && rec[k]} vs ${want && want[k]}`).join(", ")}` : ""));
      ck(!!(cv.handlers && cv.handlers.mousemove && cv.handlers.click && cv._ptHit.length === 2),
         "Cryptic outbreaks popup: the cell's canvas answers hover and click on its two dots");
      ck(drew > 20 && !/not among|unavailable|too short/.test(msg),
         `Cryptic outbreaks popup: p3DrawPeek draws the clade from the cell's /api/explore answer (${drew} ops${msg ? ", " + msg : ""})`);
    }
  }

  /* Colouring is per tab: changing Clustering's leaves Figure 2's, and no
     source still reads the one global pair it used to be. */
  {
    const src = SCRIPTS.map(s => fs.readFileSync(path.join(WEB, s), "utf8")).join("\n");
    const stale = src.match(/settings\.(colourBy|cladePal)\b|setting: "(colourBy|cladePal)"|paletteControl\(\)|colourMapFor\([^,()]+,[^,()]+\)/g);
    ck(!stale && !("colourBy" in peek("settings")) && !("cladePal" in peek("settings")),
       `no global colourBy/cladePal left${stale ? " -- " + stale.slice(0, 3).join(", ") : ""}`);
    peek(`setSettings({clusteringColourBy: "origin", clades4CladePal: "viridis"})`);
    const [c4, cl, clPal, inf] = peek(`(() => { const inf = {isRoot: false, p: 0.5};
      return [colourFor(1, inf, 0, 5, "clades4"), colourFor(1, inf, 0, 5, "clustering"),
              colourFor(1, inf, 0, 5, "trees_control"), originColour(inf)]; })()`);
    ck(peek("settings.clades4ColourBy") === "clade" && c4 === peek(`cladeColour(1, 0, 5, "viridis")`)
       && cl === inf && clPal === peek(`cladeColour(1, 0, 5, "okabe")`),
       "Clustering's colour by origin leaves Figure 2 by clade; Figure 2's Viridis leaves the trees on Okabe–Ito");
    peek(`resetSettings(["clusteringColourBy", "clades4CladePal"])`);
    const keep = store.studio;
    store.studio = JSON.stringify({v: peek("SETTINGS_VERSION"), s: {colourBy: "origin", cladePal: "viridis", clades4ColourBy: "clade"}});
    const ld = peek("loadSettings()");
    store.studio = keep;
    ck(!("colourBy" in ld) && ld.clustering0 === undefined && ld.clusteringColourBy === "origin" && ld.trees_SOTCladePal === "viridis"
       && ld.crypticColourBy === "origin" && ld.clades4ColourBy === "clade",
       "a stored pre-v2.6.8 colourBy/cladePal seeds every tab's own once, a tab's own key wins");

    /* each S1-S5 tree tab its own: its rail sets its own keys, and S2's colouring moves no other */
    const TS = peek("TREE_SCOPES");
    ck(TS.length === 5 && TS.every(id => peek(`!!tabById("${id}")`)) && !peek(`COLOUR_SCOPES.includes("trees")`)
       && !("treesColourBy" in peek("SETTING_DEFAULTS")),
       `the five tree tabs are five colour scopes, named by tab id: ${TS.join(", ")}`);
    const railKeys = peek(`(() => { const seg = segmentControl, pal = paletteControl, got = [];
      segmentControl = o => { got.push(o.setting); return seg(o); };
      paletteControl = sc => { got.push(colourKey(sc, "cladePal")); return pal(sc); };
      try { tabById("trees_SOT").rail(document.createElement("div")); }
      finally { segmentControl = seg; paletteControl = pal; }
      return got; })()`);
    ck(railKeys.includes("trees_SOTColourBy") && railKeys.includes("trees_SOTCladePal")
       && !railKeys.some(k => /^trees(_(?!SOT)|[A-Z])/.test(k)),
       `S2's rail sets S2's own colouring: ${railKeys.filter(k => /^trees/.test(k)).join(", ")}`);
    peek(`setSettings({trees_SOTColourBy: "origin", trees_SOTCladePal: "viridis"})`);
    const trCols = peek(`(() => { const inf = {isRoot: false, p: 0.5};
      return TREE_SCOPES.map(sc => [sc, colourFor(1, inf, 0, 5, sc), trLegend(sc)]); })()`);
    const inf2 = peek(`originColour({isRoot: false, p: 0.5})`), okabe = peek(`cladeColour(1, 0, 5, "okabe")`);
    ck(trCols.every(([sc, c, leg]) => sc === "trees_SOT" ? c === inf2 && !/one colour per clade/.test(leg)
         : c === okabe && /one colour per clade/.test(leg)),
       "S2 coloured by origin leaves S1, S3, S4 and S5 by clade on Okabe–Ito, legends included");
    peek(`resetSettings(["trees_SOTColourBy", "trees_SOTCladePal"])`);
    store.studio = JSON.stringify({v: peek("SETTINGS_VERSION"), s: {treesColourBy: "origin", treesCladePal: "viridis",
      trees_HIV_lowCladePal: "okabe", colourBy: "clade"}});
    const ld2 = peek("loadSettings()");
    store.studio = keep;
    ck(!("treesColourBy" in ld2) && !("treesCladePal" in ld2) && TS.every(sc => ld2[sc + "ColourBy"] === "origin")
       && TS.every(sc => ld2[sc + "CladePal"] === (sc === "trees_HIV_low" ? "okabe" : "viridis"))
       && ld2.clusteringColourBy === "clade",
       "a stored pre-v2.6.14 treesColourBy/treesCladePal seeds all five tree tabs, a tab's own key wins");
  }

  /* Studio settings: every setting round-trips through the server's store and
     back through setSettings, rails rebuilt. Saved under a test name, then deleted. */
  {
    const NAME = "test_check_app_#1";
    const post = body => new Promise((res, rej) => {
      const u = new URL(BASE + "/api/studio_sets"), data = JSON.stringify(body);
      const rq = http.request({hostname: u.hostname, port: u.port, path: u.pathname, method: "POST",
        headers: {"Content-Type": "application/json", "Content-Length": Buffer.byteLength(data)}},
        r => { let b = ""; r.on("data", d => b += d); r.on("end", () => res({status: r.statusCode, body: JSON.parse(b)})); });
      rq.on("error", rej); rq.end(data); });
    const saved = JSON.parse(JSON.stringify(peek("settings")));
    const w = await post({name: NAME, settings: saved});
    const back = JSON.parse((await httpGet(BASE + "/api/studio_sets")).body)[NAME];
    ck(w.status === 200 && back && Object.keys(saved).every(k => String(back[k]) === String(saved[k])),
       `studio set saved and read back: ${back ? Object.keys(back).length : 0} settings`);
    peek(`setSettings({trCols: 5, crypticColourBy: "origin", sdWin: 30, brkH: 90})`);
    peek(`tabs.forEach(t => { t.railBuilt = true; })`);
    ctx.__back = back;
    peek(`studioSetApply(__back)`);
    const diff = Object.keys(saved).filter(k => String(peek("settings")[k]) !== String(saved[k]));
    ck(diff.length === 0 && peek("tabs.every(t => !t.railBuilt || t.id === activeTabId)"),
       `loading it restores every setting and rebuilds every rail${diff.length ? " -- off: " + diff.slice(0, 4).join(", ") : ""}`);
    ck(peek(`studioSetPatch({colourBy: "origin"}).cryptic` + `ColourBy`) === "origin"
       && peek(`studioSetPatch({}).sdWin`) === peek("SETTING_DEFAULTS.sdWin"),
       "an older set's global colourBy seeds every tab; a key it lacks takes its default");
    const oldSet = Object.assign({}, saved, {treesColourBy: "origin", treesCladePal: "viridis"});
    peek("TREE_SCOPES").forEach(sc => { delete oldSet[sc + "ColourBy"]; delete oldSet[sc + "CladePal"]; });
    const wOld = await post({name: NAME, settings: oldSet});
    ctx.__old = JSON.parse((await httpGet(BASE + "/api/studio_sets")).body)[NAME];
    peek(`studioSetApply(__old)`);
    const offOld = Object.keys(saved).filter(k => !/^trees_/.test(k) && String(peek("settings")[k]) !== String(saved[k]));
    ck(wOld.status === 200 && peek(`TREE_SCOPES.every(sc => settings[sc + "ColourBy"] === "origin" && settings[sc + "CladePal"] === "viridis")`)
       && !("treesColourBy" in peek("settings")) && offOld.length === 0,
       `a set saved before v2.6.14 (one treesColourBy/treesCladePal) loads into all five tree tabs${offOld.length ? " -- off: " + offOld.slice(0, 4).join(", ") : ""}`);
    ctx.__back = back;
    peek(`studioSetApply(__back)`);
    const del = await post({name: NAME, settings: null});
    ck(del.status === 200 && !(NAME in del.body), "the test set is deleted again");
    const bad = await post({name: "test_check_app_#2", settings: {sdWin: [1, 2]}});
    ck(bad.status === 400, `the store refuses a non-scalar setting (${bad.status})`);
  }

  /* Every share the server sends is a fraction now. A tab that forgot to
     convert shows 0.36 where 36% belongs, which no other check would catch:
     the markup is valid and the canvas draws. */
  const pctScaled = peek(`asPct({n: 5, mean: 0.36, lo: null, hi: 0.4}).mean`);
  ck(Math.abs(pctScaled - 36) < 1e-9,
     `asPct scales a fraction to a percentage: ${pctScaled}`);
  const keptNull = peek(`asPct({n: 2, mean: 0.5, lo: null, hi: null}).lo`);
  ck(keptNull === null, `asPct keeps a null bound null: ${keptNull}`);

  console.log(`\n${pass} passed, ${fail} failed`);
  process.exit(fail ? 1 : 0);
}

main();
