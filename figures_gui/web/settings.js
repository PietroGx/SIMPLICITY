/* The one copy of every setting in the studio.

   No tab keeps its own copy and no tab reads localStorage. A tab reads
   `settings`, and calls `setSetting` to change one; localStorage is a mirror so
   a browser reload starts where you left off, never the source of truth.

   Which store a setting reaches decides what changing it costs:

     build parameters   k, mt, win, prom, lo, hi, window   a build must exist
     read parameters    burnin                             applied when read
     view parameters    everything else                    nothing is refetched

   m_T moved from read to build in v2.5.5. Under rule B a lineage founds a
   clade only if its subtree carries at least m_T of the run's transmissions,
   so moving m_T moves the PARTITION: it cannot be applied over a build the way
   the burn-in toggle can, and each value needs its own clade build.

   `settingKind` answers that, so a tab can tell the difference without
   hardcoding a list of names.
*/

const SETTING_DEFAULTS = {
  // build parameters -- these name a clade build on disk
  k: 7, mt: 0.01, win: 15, prom: 0.10, lo: 0.10, hi: 0.90, window: "post",
  // read parameters -- applied over a build when a panel is computed
  mf: 0,
  // read parameters -- applied over a build when a panel is computed
  burnin: 1,
  // view parameters -- never leave the browser
  scenario: "control", seed: 0, originRule: "frac",
  // colouring, each tab its own (colourKey): colour by clade or origin, and the clade palette
  clusteringColourBy: "clade", clusteringCladePal: "okabe", clades4ColourBy: "clade", clades4CladePal: "okabe",
  trees_controlColourBy: "clade", trees_controlCladePal: "okabe", trees_SOTColourBy: "clade", trees_SOTCladePal: "okabe",
  trees_HIV_lowColourBy: "clade", trees_HIV_lowCladePal: "okabe", trees_HIV_highColourBy: "clade", trees_HIV_highCladePal: "okabe",
  trees_edge_caseColourBy: "clade", trees_edge_caseCladePal: "okabe",
  sweepColourBy: "clade", sweepCladePal: "okabe", crypticColourBy: "clade", crypticCladePal: "okabe",
  // the clade the Muller plot has selected, or null: see wireCladeSelection
  clade: null,
  treeAxis: "time", episodeView: "grid", episodeCols: 3, showRaw: 1,
  overview: 0, sdOverview: 0, sdOvCols: 6, sdOvShow: "breakout", sdOvWhy: "all", crOverview: 0, crOvShow: "cryptic", crOvWhy: "all", yScale: "shared",
  // which plot each panel tab draws
  focus: "",
  plot3: "breakouts",
  // Figure 4's colours: normal, colour-blind colours, or those plus a texture per class
  p1Pal: "normal",
  // the Export tab: which figure, file format, printed width (mm) and resolution (dpi)
  exFig: "fig1", exFmt: "png", exWidth: 183, exDpi: 300,
  // the Storyline tab: list the supplementary figures too
  stSupp: 1,
  // what Figure 5 measures with: the detection tabs' rules (/api/explore_panel) or
  // the clade build's (/api/panel?n=3b)
  p3Source: "sweep",
  // Figure 5 outbreaks: peak that makes a sweep big, hidden days, and N, the
  // infected hosts that must carry a clade for it to be visible
  brkF: 0.05, brkH: 60, brkN: 5,
  // the detection tabs' rules, their own so exploring cannot move a build
  // parameter; tab_sweep.js SD_FIG5 says which values are Figure 5's
  sdKernel: "box", sdWin: 15, sdProm: 0.10, sdPromRef: "peak",
  sdWidth: 0, sdCens: 1, sdStart: "trough", sdTrough: 0.0001,
  sdFrac: 0.1, sdPick: "first", sdGate: "start",
  // the detection tabs' views: which cells, every episode drawn (tab_sweep.js)
  sdShowDet: "all", sdEpsDet: 1, sdShow: "all", sdEps: 0,
  // the saved data-settings set last matched, loaded or saved: what Cryptic by
  // scenario compares against once the settings move off it (presets.js)
  presetRef: "",
  // Figure 1's Display switches (tab_fig1.js)
  f5TextCol: 0, f5ShowN: 1, f5HideEmpty: 1, f5Scale: "loglog", f5Brackets: 1,
  f4Titles: 1, f4Dots: 1, f4LegLetters: 1, f4TextCol: 0,
  f3Titles: 1, f3ShowN: 1, f3Sub: 1, f3Dots: 1, f3LegLetters: 1, f3TextCol: 0,
  f2Seeds: "", f2Titles: 1, f2Dots: 1, f2DotsLeg: 1, f2TextCol: 0,
  // S1-S5 trees: cells per row, seed tags, burn-in rule
  trCols: 10, trTags: 1, trBurnin: 1,
  f1Titles: 1, f1ShowN: 1, f1Hist: 1, f1DotsData: 0, f1DotsModel: 0, f1Cloud: 0,
};

/* Settings whose value changes what the rail OFFERS, not just what it shows:
   the plot form decides which controls apply. A rail is built once per tab so
   that dragging a slider cannot lose its focus, so these ask for a rebuild. */
const RAIL_SETTINGS = ["plot3", "focus", "p3Source", "sdStart", "sdKernel"];

const BUILD_SETTINGS = ["k", "mt", "win", "prom", "lo", "hi", "window"];
const READ_SETTINGS = ["burnin", "mf"];

function settingKind(name) {
  if (BUILD_SETTINGS.includes(name)) return "build";
  if (READ_SETTINGS.includes(name)) return "read";
  return "view";
}

const SETTINGS_STORAGE_KEY = "studio";
/* Bump when a stored value changes MEANING, not when one is added: a saved
   blob from an older schema is dropped rather than merged. v2 is m_T moving
   from a percentage to a fraction -- a saved mt=1 meant 1% and would now ask
   for 100%, which has no build. */
const SETTINGS_VERSION = 2;

/* Colouring is per tab: Clustering, Figure 2, each of the S1-S5 trees (its tab
   id, trees_<scenario>), Outbreak detection, Cryptic outbreaks. The clade
   definition it colours (k, m_T, originRule, burnin) and treeAxis stay shared. */
const TREE_SCOPES = ["trees_control", "trees_SOT", "trees_HIV_low", "trees_HIV_high", "trees_edge_case"];
const COLOUR_SCOPES = ["clustering", "clades4", ...TREE_SCOPES, "sweep", "cryptic"];
const colourKey = (scope, name) => {
  if (!COLOUR_SCOPES.includes(scope)) throw new Error(`no colour scope ${scope}`);
  return scope + name[0].toUpperCase() + name.slice(1);
};
const colourOpt = (scope, name) => settings[colourKey(scope, name)];

/* A stored blob from before v2.6.8 held one colourBy and cladePal for every
   tab, one from before v2.6.14 one pair (treesColourBy, treesCladePal) for the
   five tree tabs: each tab starts from them, so nobody's look changes on reload. */
function migrateSettings(saved) {
  for (const n of ["ColourBy", "CladePal"]) if ("trees" + n in saved) {
    TREE_SCOPES.forEach(sc => { if (!(sc + n in saved)) saved[sc + n] = saved["trees" + n]; });
    delete saved["trees" + n];
  }
  for (const n of ["colourBy", "cladePal"]) if (n in saved) {
    COLOUR_SCOPES.forEach(sc => { if (!(colourKey(sc, n) in saved)) saved[colourKey(sc, n)] = saved[n]; });
    delete saved[n];
  }
  return saved;
}

function loadSettings() {
  let saved = {};
  try {
    const raw = JSON.parse(localStorage.getItem(SETTINGS_STORAGE_KEY) || "{}");
    if (raw && raw.v === SETTINGS_VERSION) saved = raw.s || {};
  }
  catch (e) { saved = {}; }          // private window, blocked storage: defaults
  return Object.assign({}, SETTING_DEFAULTS, migrateSettings(saved));
}

const settings = loadSettings();
/* the detection tabs offer these kernels; a saved one they dropped returns to Figure 5's */
const SD_KERNELS = [["box", "Moving average"], ["gauss", "Gaussian"], ["median", "Median"]];
if (!SD_KERNELS.some(([k]) => k === settings.sdKernel)) settings.sdKernel = SETTING_DEFAULTS.sdKernel;
const settingListeners = [];

/* Settings that name something in ONE experiment's simulations: Figure 2's
   shortlist of seeds and the selected clade. Mirrored per experiment as well
   (key "studio@<experiment>"), so switching experiment brings back its own;
   every other setting is shared, so two experiments compare under one set of
   rules. Before the picker each experiment had its own port, hence its own
   localStorage: an experiment first opened here starts from the shared copy. */
const EXP_SETTINGS = ["f2Seeds", "clade"];
let settingsExp = "";

function settingsUseExperiment(tag) {
  settingsExp = tag || "";
  try {
    const own = JSON.parse(localStorage.getItem(`${SETTINGS_STORAGE_KEY}@${settingsExp}`) || "null");
    if (own && typeof own === "object") EXP_SETTINGS.forEach(n => { if (n in own) settings[n] = own[n]; });
  } catch (e) {}
  mirrorSettings();
}

function mirrorSettings() {
  try {
    localStorage.setItem(SETTINGS_STORAGE_KEY, JSON.stringify({v: SETTINGS_VERSION, s: settings}));
    if (settingsExp) localStorage.setItem(`${SETTINGS_STORAGE_KEY}@${settingsExp}`,
      JSON.stringify(Object.fromEntries(EXP_SETTINGS.map(n => [n, settings[n]]))));
  }
  catch (e) {}                       // a failed mirror must never break a render
}

/* Change one setting and tell whoever is listening. Setting a value it already
   holds notifies nobody, so a slider that fires `input` on every pixel of the
   same value costs nothing. */
function setSetting(name, value) {
  if (settings[name] === value) return false;
  settings[name] = value;
  mirrorSettings();
  const kind = settingKind(name);
  settingListeners.forEach(fn => fn(name, kind));
  return true;
}

function setSettings(patch) {
  const changed = Object.keys(patch).filter(n => setSetting(n, patch[n]));
  return changed.length > 0;
}

function onSettingChange(fn) { settingListeners.push(fn); }

function resetSettings(names) {
  const which = names || Object.keys(SETTING_DEFAULTS);
  setSettings(Object.fromEntries(which.map(n => [n, SETTING_DEFAULTS[n]])));
}

/* The query string for an endpoint that reads a build. One place builds it, so
   a tab cannot accidentally send a different parameter set than the state line
   shows. */
function buildQuery(extra) {
  const q = Object.assign({}, extra || {});
  for (const n of BUILD_SETTINGS.concat(READ_SETTINGS))
    if (!(n in q)) q[n] = settings[n];
  return Object.keys(q).sort()
    .map(n => `${n}=${encodeURIComponent(q[n])}`).join("&");
}

function settingsSummary() {
  return `k=${settings.k} · m_T=${mtPct(settings.mt)}% · win=${settings.win}d`
    + ` · prom=${settings.prom}`
    + ` · ${settings.window === "post" ? "post burn-in" : "whole record"}`;
}
