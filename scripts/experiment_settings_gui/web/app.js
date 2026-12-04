"use strict";
// Every value is validated and derived by the server, through the pipeline's
// own code (experiment_settings.py, impact_long_shedders_config.py); nothing
// here decides whether a file is valid.

const $ = (id) => document.getElementById(id);
const SVGNS = "http://www.w3.org/2000/svg";
const mk = (ns) => (tag, attrs = {}, ...kids) => {
  const n = ns ? document.createElementNS(ns, tag) : document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === "class") n.setAttribute("class", v);
    else if (k.startsWith("on")) n.addEventListener(k.slice(2), v);
    else if (v !== null && v !== undefined && v !== false) n.setAttribute(k, v);
  }
  for (const k of kids.flat()) if (k !== null && k !== undefined) n.append(k);
  return n;
};
const el = mk(null), sv = mk(SVGNS);
const fmt = (v) => typeof v === "number" ? v.toLocaleString("en-US", {maximumFractionDigits: 6}) : String(v);

let S = null;              // the settings being edited
let snapshot = "";         // JSON of S as last loaded or saved
let loadedFrom = "";       // file S was loaded from
let nameTouched = false;   // the user typed a file name
let timer = null;
let seq = 0;
let lastTimeline = null;
let logY = true;

// [path, label, kind, hint]. kind: text | int | int? | num | str? | bool | select:a,b
const TABS = [
  {id: "population", title: "Population settings", short: "Population", note: "cal_2 and the experiment phase", fields: [
    ["population.population_size", "Population size N", "int", "Hosts in the initial population."],
    ["population.infected_individuals_at_start", "Infected at start", "int", "Below N. cal_1 too, unless set there."],
    ["population.R", "R", "num", "Reproduction number of standard hosts (before the R switch, if one is set)."],
    ["population.IH_virus_emergence_rate", "IH_virus_emergence_rate", "num", "Intra-host virus emergence rate (kv in output directory names)."],
    ["population.final_time", "Simulated window (days)", "int", "final_time: the experiment phase's window. cal_2 calibrates over the same one."],
  ], derived: "population"},
  {id: "scenarios", title: "Long-shedder scenarios", short: "Scenarios", note: "one experiment-phase group each; scenarios are never pooled", custom: "scenarios"},
  {id: "rswitch", title: "R switch", short: "R switch", note: "R switch: cal_2 and every scenario; long-shedder onset and R_long switch: per long-shedder scenario", fields: [
    ["population.R_after_switch", "R after the switch", "num?", "R_after_switch: standard hosts' R once cumulative infections reach the threshold. Empty: no switch. Applies to cal_2 and every scenario, control included."],
    ["population.R_switch_threshold", "R switch threshold", "int?", "R_switch_threshold: cumulative infections (hosts ever infected, the starting infected included) at which R becomes R_after_switch. Set together with it."],
  ], custom: "switch"},
  {id: "cal1", title: "Calibration long (cal_1)", short: "cal_1 long", note: "long shedders alone: 100% long-shedder population, NSR_long swept", fields: [
    ["cal_1.R", "R", "num", "Reproduction number in the cal_1 population."],
    ["cal_1.infected_individuals_at_start", "Infected at start", "int?", "Starting infected in cal_1, all long shedders. Empty: the Population value. Population size is always the Population one."],
    ["cal_1.final_time", "Base window (days)", "int", "A cohort whose infections need more gets a whole multiple of it."],
    ["cal_1.min_cycles", "Minimum infection cycles", "int", "Complete long-shedder infections each cohort's window must fit."],
    ["cal_1.nsr_long.min", "NSR_long, lowest", "num", "Per-day mutation rate of long shedders, lowest sweep point. Every group without its own range below."],
    ["cal_1.nsr_long.max", "NSR_long, highest", "num", "Keep the sweep to one order of magnitude: the fit's model does not follow the curve over two."],
    ["cal_1.nsr_long.steps", "Sweep points", "int", "Geometrically spaced."],
    ["targets.osr_long", "OSR target, long shedders", "num", "Substitutions per site per year: the intra-host clock cal_1 calibrates NSR_long to."],
  ], custom: "cal1", derived: "cal_1"},
  {id: "cal2", title: "Calibration global (cal_2)", short: "cal_2 global", note: "standard hosts alone: 0% long shedders, NSR swept", fields: [
    ["cal_2.nsr_std.min", "NSR, lowest", "num", "Per-day mutation rate of standard hosts, lowest sweep point."],
    ["cal_2.nsr_std.max", "NSR, highest", "num", "One order of magnitude, as for cal_1."],
    ["cal_2.nsr_std.steps", "Sweep points", "int", "Geometrically spaced."],
    ["targets.osr_std", "OSR target, standard", "num", "Substitutions per site per year: the global root-to-tip clock cal_2 calibrates NSR to."],
  ], derived: "cal_2"},
  {id: "runs", title: "Runs (seeds) and SLURM", short: "Runs & SLURM", note: "seeds per point, consensus mode, Slurm resources per task", fields: [
    ["seeds.cal", "Seeds per calibration sweep point", "int", "cal_1 and cal_2."],
    ["seeds.exp", "Seeds per scenario", "int", "Experiment phase."],
    ["consensus", "Consensus mode", "select:distribution,argmax", "How a lineage's distance from the population consensus is measured. One mode per run: a calibration does not transfer between modes."],
    ["slurm.mem", "Memory", "str", "cal_1 and the experiment phase, e.g. 3G."],
    ["slurm.mem_cal2", "Memory, cal_2", "str?", "Empty: same as Memory."],
    ["slurm.time", "Walltime", "str?", "D-HH:MM:SS. Empty: the pipeline default (SIMPLICITY_SLURM_TIME, 05:00:00)."],
  ]},
];

const SCEN_COLS = [
  ["name", "Name", "str", "Letters and digits joined by single underscores."],
  ["long_shedders_ratio", "Prevalence (fraction)", "num", "long_shedders_ratio: the fraction of hosts who are long shedders. 0 makes the scenario a control."],
  ["inf_duration_long", "Shedding duration (d)", "num?", "inf_duration_long. Null for a control."],
  ["R_long", "R_long", "num?", "Long shedders' reproduction number (before an R_long switch). Null for a control."],
  ["susceptibility_long", "susceptibility_long", "num", "How much more or less likely a long shedder is to catch an infection."],
];
const SWITCH_COLS = [
  ["long_shedder_onset", "Long-shedder onset (d)", "num", "long_shedder_onset: 0 assigns long shedders at creation. Above 0, every host is standard until that day, when hosts not yet infected get the type at the prevalence. 0 for a control."],
  ["long_shedder_onset_at_switch", "Onset at R switch", "bool", "long_shedder_onset_at_switch: the onset happens when cumulative infections reach R_switch_threshold instead of on a day. Needs the R switch set; the onset day is then unused. Off for a control."],
  ["R_long_after_switch", "R_long after the switch", "num?", "R_long_after_switch: long shedders' R once cumulative infections reach R_long_switch_threshold. Empty: no switch. Null for a control."],
  ["R_long_switch_threshold", "R_long switch threshold", "int?", "R_long_switch_threshold: cumulative infections at which R_long becomes R_long_after_switch. Null for a control."],
];
const LONG_ONLY = ["inf_duration_long", "R_long", "long_shedder_onset", "long_shedder_onset_at_switch", "R_long_after_switch", "R_long_switch_threshold"];
const SCEN_KEYS = [...SCEN_COLS, ...SWITCH_COLS].map(c => c[0]).sort((a, b) => b.length - a.length);
const SWITCH_KEYS = SWITCH_COLS.map(c => c[0]);

const get = (o, path) => path.split(".").reduce((a, k) => a == null ? a : a[k], o);
const set = (o, path, v) => {
  const ks = path.split("."), last = ks.pop();
  ks.reduce((a, k) => a[k], o)[last] = v;
};
function parse(kind, raw) {
  const t = raw.trim();
  if (kind === "text") return raw;
  if (t === "") return kind.endsWith("?") ? null : "";
  if (kind.startsWith("str")) return t;
  const n = Number(t);
  return Number.isNaN(n) ? t : n;           // a non-number goes through, for the server to name
}
const show = (v) => v === null || v === undefined ? "" : String(v);

function input(path, kind, hint, obj = S, onchange = changed) {
  const id = "f_" + path.replace(/\W/g, "_");
  let n;
  if (kind.startsWith("select:")) {
    n = el("select", {id}, kind.slice(7).split(",").map(o => el("option", {value: o}, o)));
    n.value = get(obj, path);
    n.addEventListener("change", () => { set(obj, path, n.value); onchange(); });
  } else if (kind === "bool") {
    n = el("input", {id, type: "checkbox"});
    n.checked = get(obj, path) === true;
    n.addEventListener("change", () => { set(obj, path, n.checked); onchange(); });
  } else if (kind === "text") {
    n = el("textarea", {id, rows: 1});
    n.value = show(get(obj, path));
    n.addEventListener("input", () => { set(obj, path, parse(kind, n.value)); onchange(); });
  } else {
    n = el("input", {id, type: "text", spellcheck: "false", autocomplete: "off",
                     inputmode: kind.startsWith("str") ? null : "decimal",
                     placeholder: kind.endsWith("?") ? "null" : null});
    n.value = show(get(obj, path));
    n.addEventListener("input", () => { set(obj, path, parse(kind, n.value)); onchange(); });
  }
  n.dataset.path = path;
  if (hint) n.title = hint;
  return n;
}

// --- tabs -------------------------------------------------------------------
function tabOf(path, msg = "") {
  if (!path) return null;
  const [top, a, b] = path.split(".");
  if (top === "population") return ["R_after_switch", "R_switch_threshold"].includes(a) ? "rswitch" : "population";
  if (top === "scenarios") {
    const key = b ?? SCEN_KEYS.find(k => msg.includes(k));
    return SWITCH_KEYS.includes(key) ? "rswitch" : "scenarios";
  }
  if (top === "cal_1") return "cal1";
  if (top === "cal_2") return "cal2";
  if (top === "targets") return a === "osr_long" ? "cal1" : "cal2";
  if (["seeds", "slurm", "consensus"].includes(top)) return "runs";
  if (top === "auto_calibration") return "cal1";
  return null;
}
const currentTab = () => document.querySelector(".tab[aria-selected=true]")?.dataset.tab;

function showTab(id, push = true) {
  if (!TABS.some(t => t.id === id)) id = TABS[0].id;
  document.querySelectorAll(".tab").forEach(b => {
    const on = b.dataset.tab === id;
    b.setAttribute("aria-selected", on); b.tabIndex = on ? 0 : -1;
  });
  document.querySelectorAll(".pane").forEach(p => { p.hidden = p.dataset.tab !== id; });
  $("form").scrollTop = 0;
  if (push && location.hash !== "#" + id) history.replaceState(null, "", location.pathname + location.search + "#" + id);
  if (id === "rswitch") drawTimeline();
}

function renderTabs() {
  $("tabs").replaceChildren(...TABS.map(t => el("button", {type: "button", class: "tab", role: "tab",
    "data-tab": t.id, "aria-controls": "pane_" + t.id, onclick: () => showTab(t.id)},
    el("span", {class: "full"}, t.title), el("span", {class: "short", "aria-hidden": "true"}, t.short),
    el("span", {class: "badges", id: "badge_" + t.id}))));
  $("tabs").addEventListener("keydown", (e) => {
    if (!["ArrowLeft", "ArrowRight"].includes(e.key)) return;
    const ids = TABS.map(t => t.id), i = ids.indexOf(currentTab());
    const next = ids[(i + (e.key === "ArrowRight" ? 1 : ids.length - 1)) % ids.length];
    showTab(next); document.querySelector(`.tab[data-tab="${next}"]`).focus();
  });
}

function setBadges(byTab) {
  for (const t of TABS) {
    const c = byTab[t.id] || {err: 0, warn: 0}, b = $("badge_" + t.id);
    b.replaceChildren(...(c.err ? [el("span", {class: "badge err", title: `${c.err} error${c.err > 1 ? "s" : ""}`}, c.err)] : []),
                      ...(c.warn ? [el("span", {class: "badge warn", title: `${c.warn} to look at`}, c.warn)] : []));
    b.parentElement.setAttribute("aria-label", t.title + (c.err ? `, ${c.err} errors` : "") + (c.warn ? `, ${c.warn} warnings` : ""));
  }
}

function goTo(path, msg) {
  const tab = tabOf(path, msg);
  if (tab) showTab(tab);
  let n = document.querySelector(`[data-path="${path}"]`);
  if (!n && path?.startsWith("scenarios.")) {
    const key = SCEN_KEYS.find(k => msg.includes(k));
    n = document.querySelector(`[data-path="${path}.${key}"]`) || document.querySelector(`[data-path^="${path}."]`);
  }
  if (!n && path) n = document.querySelector(`[data-path^="${path}."]`);
  if (n) { n.scrollIntoView({block: "nearest"}); n.focus(); }
}

// --- form -------------------------------------------------------------------
function rows(fields) {
  return el("div", {class: "rows"}, fields.flatMap(([path, label, kind, hint]) => {
    const n = input(path, kind, hint);
    return [el("label", {for: n.id}, label), el("div", {}, n), el("span", {class: "note", title: hint}, hint)];
  }));
}

function renderForm() {
  const desc = input("description", "text", "What this configuration is for. Kept in the file.");
  $("descslot").replaceChildren($("descslot").firstElementChild, desc);
  const form = $("form");
  form.replaceChildren();
  for (const t of TABS) {
    const pane = el("section", {class: "pane", id: "pane_" + t.id, "data-tab": t.id, role: "tabpanel"},
      el("header", {}, el("h2", {}, t.title), t.note ? el("p", {}, t.note) : null));
    if (t.fields) pane.append(rows(t.fields));
    if (t.custom === "scenarios") pane.append(scenarioTable());
    if (t.custom === "cal1") pane.append(autoBlock(), groupTable());
    if (t.custom === "switch") pane.append(switchTable(), el("div", {class: "card", id: "tlcard"},
      el("div", {class: "tl-head"}, el("h3", {}, "Timeline"), el("span", {class: "sp"}),
        el("button", {type: "button", class: "small", id: "logbtn", onclick: () => { logY = !logY; drawTimeline(); }})),
      el("div", {id: "timeline"})));
    if (t.derived) pane.append(el("div", {class: "derived", id: "d_" + t.derived}));
    form.append(pane);
  }
}

function scenarioTable() {
  const wrap = el("div", {id: "scen"});
  const head = el("tr", {}, SCEN_COLS.map(([, label, , hint]) => el("th", {title: hint}, label)),
                  el("th", {title: "tau_3_long: shedding duration minus the other infection phases"}, "tau_3_long (d)"),
                  el("th", {title: "round(N × prevalence); 0 under an onset (a day, or the R switch), the type being assigned then"}, "Long shedders at start"), el("th"));
  const body = el("tbody");
  S.scenarios.forEach((x, i) => {
    const ctrl = x.long_shedders_ratio === 0;
    const tr = el("tr", {class: ctrl ? "ctrl" : ""});
    for (const [k, , kind, hint] of SCEN_COLS) {
      const n = input(`scenarios.${i}.${k}`, kind, hint, S, () => {
        const wasCtrl = ctrl, isCtrl = x.long_shedders_ratio === 0;
        if (k === "long_shedders_ratio" && wasCtrl !== isCtrl) {
          if (isCtrl) { x.inf_duration_long = null; x.R_long = null; x.long_shedder_onset = 0.0;
                        x.long_shedder_onset_at_switch = false;
                        x.R_long_after_switch = null; x.R_long_switch_threshold = null; }
          else { x.inf_duration_long = x.inf_duration_long ?? 63.0;
                 x.R_long = x.R_long ?? S.population.R;
                 x.R_long_after_switch = x.R_long_after_switch ?? S.population.R_after_switch ?? null;
                 x.R_long_switch_threshold = x.R_long_switch_threshold ?? S.population.R_switch_threshold ?? null; }
          rerenderScenarios(`scenarios.${i}.long_shedders_ratio`);
        }
        changed();
      });
      if (ctrl && LONG_ONLY.includes(k)) n.disabled = true;
      tr.append(el("td", {}, n));
    }
    tr.append(el("td", {class: "num", id: `d_tau_${i}`}), el("td", {class: "num", id: `d_long_${i}`}),
              el("td", {}, el("button", {type: "button", class: "x", title: `Remove ${x.name}`, "aria-label": `Remove ${x.name}`,
                 onclick: () => { S.scenarios.splice(i, 1); rerenderScenarios(); changed(); }}, "×")));
    body.append(tr);
  });
  wrap.append(el("div", {class: "tablewrap"}, el("table", {}, el("thead", {}, head), body)),
    el("p", {}, el("button", {type: "button", onclick: () => {
      S.scenarios.push({name: `scenario_${S.scenarios.length + 1}`, inf_duration_long: 63.0,
                        long_shedders_ratio: 0.01, R_long: S.population.R, susceptibility_long: 1.0,
                        long_shedder_onset: 0.0, long_shedder_onset_at_switch: false,
                        R_long_after_switch: S.population.R_after_switch ?? null,
                        R_long_switch_threshold: S.population.R_switch_threshold ?? null});
      rerenderScenarios(); changed();
    }}, "+ Add scenario")),
    el("small", {class: "block"}, "Scenarios sharing a shedding duration and R_long share one cal_1 cohort. Onset and R_long switch are set in the R switch tab."));
  return wrap;
}

function switchTable() {
  const wrap = el("div", {id: "sw"});
  const head = el("tr", {}, el("th", {}, "Scenario"),
                  SWITCH_COLS.map(([, label, , hint]) => el("th", {title: hint}, label)),
                  el("th", {title: "From the timeline projection below (deterministic mean-field), not a simulation"}, "Projected"));
  const body = el("tbody");
  S.scenarios.forEach((x, i) => {
    const ctrl = x.long_shedders_ratio === 0;
    const tr = el("tr", {class: ctrl ? "ctrl" : ""},
      el("td", {class: "nm"}, el("span", {class: "swatch", style: `background:${color(i)}`}), el("span", {"data-swname": i}, x.name)));
    for (const [k, , kind, hint] of SWITCH_COLS) {
      const n = k !== "long_shedder_onset_at_switch" ? input(`scenarios.${i}.${k}`, kind, hint)
        : input(`scenarios.${i}.${k}`, kind, hint, S, () => {
            if (x.long_shedder_onset_at_switch) x.long_shedder_onset = 0.0;
            $("sw").replaceWith(switchTable());
            changed();
          });
      if (ctrl || (k === "long_shedder_onset" && x.long_shedder_onset_at_switch)) n.disabled = true;
      tr.append(el("td", {class: kind === "bool" ? "ck" : ""}, n));
    }
    tr.append(el("td", {class: "proj", id: `d_proj_${i}`}));
    body.append(tr);
  });
  wrap.append(el("div", {class: "tablewrap"}, el("table", {}, el("thead", {}, head), body)),
    el("small", {class: "block"}, "Control rows are greyed out: no long shedders. Scenarios are added, removed and named in the Long-shedder scenarios tab."));
  return wrap;
}

// --- auto calibration and per-group NSR_long ranges (cal_1 tab) ---------------
const AUTO_FIELDS = [
  ["max_loops", "loops", "int", "auto_calibration.max_loops: range-finder loops per group, at most; a group stops once its OSR tuning window is confirmed."],
  ["steps", "sweep points", "int", "auto_calibration.steps: sweep points per loop, at least 5."],
  ["seeds", "seeds", "int", "auto_calibration.seeds: seeds per sweep point in a loop (low sims)."],
  ["wide_orders", "loop 1 width", "num", "auto_calibration.wide_orders: orders of magnitude loop 1 spans, centred on each group's range."],
];
function autoBlock() {
  const a = S.auto_calibration;
  const on = input("auto_calibration.enabled", "bool",
    "Auto calibration, cal_1 and cal_2. Off: manual calibration, every range swept as given.",
    S, () => { $("auto").replaceWith(autoBlock()); changed(); });
  return el("div", {id: "auto", class: "auto"},
    el("div", {class: "autorow"}, el("label", {class: "inline", for: on.id}, on, el("b", {}, "Auto calibration"), "cal_1 and cal_2"),
      AUTO_FIELDS.map(([k, label, kind, hint]) => {
        const n = input(`auto_calibration.${k}`, kind, hint);
        n.disabled = !a.enabled;
        return el("label", {class: "inline", title: hint}, label, n);
      })),
    el("small", {class: "block"}, a.enabled
      ? "Before each sweep every group runs its own range-finder loops at low sims, from its range below widened to the loop 1 width; its sweep is then one order of magnitude centred on its OSR tuning window, with its sweep points. Loops, plots and recap: <run>_auto_calibration_#<stamp>."
      : "Manual calibration: each group sweeps its range below as given."));
}

let groupLabels = [];
const sameGroup = (a, b) => { const x = a.split("+").sort().join("+"), y = b.split("+").sort().join("+"); return x === y; };
const RANGE_COLS = [["min", "NSR_long, lowest", "num"], ["max", "highest", "num"], ["steps", "sweep points", "int"]];
function groupTable() {
  const own = (S.cal_1.nsr_long_groups ??= {});
  const keyOf = (l) => Object.keys(own).find(k => sameGroup(l, k));
  const stale = Object.keys(own).filter(k => !groupLabels.some(l => sameGroup(l, k)));
  const rows = [...groupLabels.map(l => [l, true]), ...stale.map(k => [k, false])];
  const body = el("tbody", {}, rows.map(([label, live]) => {
    const tr = el("tr", {}, el("td", {class: "nm"}, label, live ? null : el("span", {class: "badtxt"}, "  no such group")));
    const xcell = el("td");
    const xbutton = () => xcell.replaceChildren(el("button", {type: "button", class: "x",
      title: live ? `Sweep cal_1.nsr_long for ${label}` : `Remove ${label}`, "aria-label": `Remove the range of ${label}`,
      onclick: () => { delete own[keyOf(label)]; $("grp").replaceWith(groupTable()); changed(); }}, "×"));
    for (const [k, , kind] of RANGE_COLS) {
      const key = keyOf(label);
      const n = el("input", {type: "text", spellcheck: "false", autocomplete: "off", inputmode: "decimal",
                             placeholder: show(S.cal_1.nsr_long[k]), "data-k": k,
                             "data-path": `cal_1.nsr_long_groups.${label}.${k}`,
                             title: "Empty: cal_1.nsr_long. Typing gives the group its own range."});
      n.value = key ? show(own[key][k]) : "";
      n.addEventListener("input", () => {
        let kk = keyOf(label);
        if (!kk) {
          kk = label; own[kk] = {...S.cal_1.nsr_long};
          tr.querySelectorAll("input").forEach(x => { if (x !== n) x.value = show(own[kk][x.dataset.k]); });
          xbutton();
        }
        own[kk][k] = n.value.trim() === "" ? S.cal_1.nsr_long[k] : parse(kind, n.value);
        changed();
      });
      tr.append(el("td", {}, n));
    }
    if (keyOf(label)) xbutton();
    tr.append(xcell);
    return tr;
  }));
  return el("div", {id: "grp"},
    el("h3", {}, "NSR_long range per group"),
    groupLabels.length || stale.length
      ? el("div", {class: "tablewrap"}, el("table", {}, el("thead", {}, el("tr", {},
          el("th", {title: "cal_1 group: long-shedder scenarios sharing shedding duration and R_long"}, "group"),
          RANGE_COLS.map(([, h]) => el("th", {}, h)), el("th"))), body))
      : el("p", {class: "muted"}, "No long-shedder scenario, so cal_1 has no group."),
    el("small", {class: "block"}, "cal_1.nsr_long_groups: each group is fitted alone and sweeps its own range. Empty: the NSR_long range above. With auto calibration, the range loop 1 starts from."));
}

function rerenderScenarios(focusPath) {
  $("scen").replaceWith(scenarioTable());
  $("sw").replaceWith(switchTable());
  if (focusPath) document.querySelector(`[data-path="${focusPath}"]`)?.focus();
}

function changed() {
  document.querySelectorAll("[data-swname]").forEach(n => { n.textContent = S.scenarios[+n.dataset.swname]?.name ?? ""; });
  document.querySelectorAll("#grp input[data-k]").forEach(n => { n.placeholder = show(S.cal_1.nsr_long[n.dataset.k]); });
  $("dirty").hidden = JSON.stringify(S) === snapshot;
  $("json").textContent = JSON.stringify(S, null, 2);
  suggestName();
  clearTimeout(timer);
  timer = setTimeout(check, 200);
}

function suggestName() {
  if (nameTouched) return;
  const n = S.population.population_size, t = S.population.final_time;
  const auto = `impact_long_shedders_N${n}_T${t}.json`;
  $("fname").value = loadedFrom && JSON.stringify(S) === snapshot ? loadedFrom : auto;
}

/* relative to the page, so the suite (figures_gui/server.py) can serve it under /settings/ */
async function api(path, body) {
  const r = await fetch(path.replace(/^\//, ""), body === undefined ? {} :
    {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify(body)});
  let data = {};
  try { data = await r.json(); } catch { data = {error: `HTTP ${r.status}`}; }
  return {ok: r.ok, status: r.status, data};
}

const ERR_PATH = /^(?:scenarios\[(\d+)\](?: '[^']*')?(?:\.(\w+))?|([a-z_0-9]+(?:\.[a-z_A-Z0-9]+)*))[:\s]/;
function pathOf(msg) {
  const m = msg.match(ERR_PATH);
  if (!m) return null;
  if (m[1] !== undefined) return m[2] ? `scenarios.${m[1]}.${m[2]}` : `scenarios.${m[1]}`;
  return m[3];
}

function msgList(cls, items) {
  const title = (id) => TABS.find(t => t.id === id)?.title;
  return el("ul", {class: "msgs " + cls}, items.map(([text, path]) => {
    const tab = tabOf(path, text);
    const go = () => goTo(path, text);
    return el("li", path ? {class: "go", tabindex: 0, role: "button", title: "Go to the field",
                            onclick: go, onkeydown: (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); go(); } }} : {},
              text, tab ? el("span", {class: "where"}, `  → ${title(tab)}`) : null);
  }));
}

async function check() {
  const mine = ++seq;
  const {data} = await api("/api/check", {settings: S});
  if (mine !== seq) return;                       // a newer edit is already being checked
  if (data.groups && data.groups.join("|") !== groupLabels.join("|")) {
    groupLabels = data.groups;
    $("grp")?.replaceWith(groupTable());
  }
  document.querySelectorAll(".bad").forEach(n => { n.classList.remove("bad"); });
  const box = $("check");
  box.replaceChildren();
  const errs = data.errors || [data.error || "no answer from the server"];
  const byTab = {};
  const count = (path, msg, kind) => { const t = tabOf(path, msg); if (t) (byTab[t] ??= {err: 0, warn: 0})[kind]++; };
  $("check-card").className = "card " + (errs.length ? "has-err" : data.derived?.warnings.length ? "has-warn" : "ok");
  if (errs.length) {
    const items = errs.map(e => [e, pathOf(e)]);
    box.append(el("p", {class: "lead err"}, `${errs.length} error${errs.length > 1 ? "s" : ""}: the pipeline would refuse this file`),
               msgList("err", items));
    for (const [e, p] of items) {
      count(p, e, "err");
      if (!p) continue;
      document.querySelectorAll(`[data-path="${p}"], [data-path^="${p}."]`).forEach(n => {
        n.classList.add("bad"); n.title = e;
      });
    }
    setBadges(byTab);
    renderDerived(null);
    return;
  }
  const w = data.derived.warnings, wp = data.derived.warning_paths || [];
  const items = w.map((x, i) => [x, wp[i] ?? pathOf(x)]);
  items.forEach(([x, p]) => count(p, x, "warn"));
  box.append(el("p", {class: "lead okt"}, "Valid: the pipeline would accept this file."));
  if (w.length) box.append(el("p", {class: "lead warn"}, `${w.length} to look at`), msgList("warn", items));
  setBadges(byTab);
  renderDerived(data.derived);
}

function kv(rows) {
  return el("dl", {class: "kv"}, rows.flatMap(([k, v]) => [el("dt", {}, k), el("dd", {}, v)]));
}

function renderDerived(d) {
  const clear = (id) => { const n = $(id); if (n) n.replaceChildren(); return n; };
  const pop = clear("d_population"), c1 = clear("d_cal_1"), c2 = clear("d_cal_2"), sims = $("sims");
  const auto = S.auto_calibration?.enabled === true;
  S.scenarios.forEach((_, i) => { for (const k of ["tau", "long", "proj"]) { const n = $(`d_${k}_${i}`); if (n) n.textContent = ""; } });
  lastTimeline = d ? d.timeline : null;
  drawTimeline();
  if (!d) { sims.replaceChildren(el("p", {class: "muted"}, "Fix the errors to see the counts.")); return; }
  pop.append(kv([
    ["Reservoir", `${fmt(d.reservoir)} individuals (100 × N)`],
    ["Infected at start", `${d.infected_at_start_pct.toFixed(2)}% of N`],
  ]));
  d.scenarios.forEach((r, i) => {
    const t = $(`d_tau_${i}`), l = $(`d_long_${i}`);
    if (t) { t.textContent = S.scenarios[i].long_shedders_ratio > 0 ? fmt(r.tau_3_long) : "—";
             t.classList.toggle("badtxt", S.scenarios[i].long_shedders_ratio > 0 && r.tau_3_long <= 0); }
    if (l) { l.textContent = fmt(r.initial_long);
             l.classList.toggle("badtxt", S.scenarios[i].long_shedders_ratio > 0 && !(S.scenarios[i].long_shedder_onset > 0)
                                          && !S.scenarios[i].long_shedder_onset_at_switch
                                          && r.initial_long === 0); }
  });
  d.timeline.scenarios.forEach((r, i) => {
    const n = $(`d_proj_${i}`);
    if (!n || S.scenarios[i].long_shedders_ratio === 0) return;
    const day = (v) => v === null ? "never" : `≈ day ${Math.round(v)}`;
    n.textContent = `onset ${day(r.onset_day)}` + (r.long_threshold !== null ? ` · R_long switch ${day(r.long_switch_day)}` : "");
  });
  c1.append(
    el("h3", {}, `${d.cohorts.length} cohort${d.cohorts.length === 1 ? "" : "s"}`),
    d.cohorts.length ? el("div", {class: "tablewrap"}, el("table", {class: "mini"},
      el("thead", {}, el("tr", {}, ["group", "tau_3_long (d)", "R_long", "window (d)",
                                    auto ? "loop 1 (auto)" : "NSR_long sweep"].map(h => el("th", {}, h)))),
      el("tbody", {}, d.cohorts.map(c => el("tr", {},
        el("td", {}, el("code", {}, c.group)), el("td", {class: "num"}, fmt(c.tau_3_long)),
        el("td", {class: "num"}, fmt(c.R_long)), el("td", {class: "num"}, fmt(c.final_time)),
        el("td", {class: "num", title: c.grid.map(fmt).join(" · ")},
           auto ? `${c.loop1[0].toExponential(2)} .. ${c.loop1[1].toExponential(2)}`
                : `${fmt(c.grid[0])} .. ${fmt(c.grid[c.grid.length - 1])} × ${c.steps}${c.own ? "  (own)" : ""}`))))))
      : el("p", {class: "muted"}, "No long-shedder scenario, so cal_1 has nothing to calibrate."),
    kv([[auto ? "Sweep" : "NSR_long sweep (cal_1.nsr_long)", auto
          ? "one order of magnitude centred on each group's OSR tuning window, its own sweep points"
          : d.nsr_long_grid.map(fmt).join(" · ")]]));
  c2.append(kv([["Window", `${fmt(d.cal2_final_time)} d, the experiment phase's`],
                ["NSR sweep", d.nsr_std_grid.map(fmt).join(" · ")],
                ["Calibration", auto
                  ? `auto (set on the cal_1 tab): loop 1 ${d.nsr_std_loop1[0].toExponential(2)} .. ${d.nsr_std_loop1[1].toExponential(2)}; the sweep is then one order of magnitude centred on the OSR tuning window, ${S.cal_2.nsr_std.steps} points`
                  : "manual: the sweep above, as given"]]));
  const s = d.simulations, a = S.auto_calibration, per = `${a.max_loops} loops × ${a.steps} points × ${a.seeds} seeds`;
  sims.replaceChildren(kv([
    ["cal_1", `${fmt(s.cal_1)}  (${d.cohorts.length} cohorts × ${d.cohorts.map(c => c.steps).join("/") || 0} points × ${S.seeds.cal} seeds)`],
    ["cal_2", `${fmt(s.cal_2)}  (${S.cal_2.nsr_std.steps} points × ${S.seeds.cal} seeds)`],
    ...(auto ? [["auto, cal_1", `≤ ${fmt(s.auto_cal_1)}  (${d.cohorts.length} groups × ${per})`],
                ["auto, cal_2", `≤ ${fmt(s.auto_cal_2)}  (${per})`]] : []),
    ["experiment", `${fmt(s.exp)}  (${S.scenarios.length} scenarios × ${S.seeds.exp} seeds)`],
    ["total", (auto ? "≤ " : "") + fmt(s.total)],
  ]));
}

// --- timeline -----------------------------------------------------------------
const color = (i) => S?.scenarios[i]?.long_shedders_ratio > 0 ? `var(--s${(i % 8) + 1})` : "var(--s0)";

function niceStep(span, target) {
  const raw = span / target, p = 10 ** Math.floor(Math.log10(raw));
  return [1, 2, 2.5, 5, 10].map(m => m * p).find(s => s >= raw);
}
function interp(r, day) {
  const {t, c} = r;
  if (day > t[t.length - 1]) return null;
  let j = t.findIndex(v => v >= day);
  if (j <= 0) return c[0];
  return c[j - 1] + (c[j] - c[j - 1]) * (day - t[j - 1]) / (t[j] - t[j - 1]);
}

function drawTimeline() {
  const box = $("timeline");
  if (!box || box.offsetParent === null) return;      // hidden tab: drawn when shown
  $("logbtn").textContent = logY ? "y: log" : "y: linear";
  $("logbtn").title = "Switch the y axis between log and linear";
  const tl = lastTimeline;
  if (!tl) { box.replaceChildren(el("p", {class: "muted"}, "Fix the errors to see the timeline.")); return; }
  const W = Math.max(box.clientWidth, 420), T = tl.final_time;
  const scen = tl.scenarios.map((r, i) => ({...r, i})).filter(r => S.scenarios[r.i]?.long_shedders_ratio > 0);
  const L = 116, R = 18, top = 34, laneH = 18, lanes = scen.length;
  const form = $("form"), room = form.clientHeight - (box.getBoundingClientRect().top - form.getBoundingClientRect().top) - 16;
  const H = Math.round(Math.max(130, Math.min(240, room - top - 44 - lanes * laneH - 8)));
  const bottom = top + H, laneTop = bottom + 44, total = laneTop + lanes * laneH + 4;
  const curves = [{name: "standard hosts only (control)", r: tl.standard, col: "var(--s0)"},
                  ...scen.map(r => ({name: r.name, r, col: color(r.i)}))];
  let ymax = Math.max(...curves.map(c => Math.max(...c.r.c)), tl.threshold ?? 0) * 1.08;
  const ymin = Math.max(1, Math.min(...curves.map(c => c.r.c[0])) / 1.5);
  const x = (d) => L + (W - L - R) * d / T;
  let y, yt;
  if (logY) {
    const a = Math.log10(ymin), b = Math.log10(ymax);
    y = (v) => bottom - H * (Math.log10(Math.max(v, ymin)) - a) / (b - a);
    yt = []; for (let e = Math.ceil(a); e <= b; e++) yt.push(10 ** e);
  } else {
    const st = niceStep(ymax, 5); ymax = Math.ceil(ymax / st) * st;
    y = (v) => bottom - H * v / ymax;
    yt = []; for (let v = 0; v <= ymax + 1e-9; v += st) yt.push(v);
  }
  const g = [];
  g.push(sv("text", {x: L, y: 12, class: "cap"}, "Projection (deterministic mean-field), not a simulation — with few starting infected a real run can start later."));
  g.push(sv("text", {x: L, y: 25, class: "cap"}, "Same rates as the simulator, long shedders included; dashed: R_switch_threshold."));
  for (const v of yt) g.push(sv("line", {x1: L, x2: W - R, y1: y(v), y2: y(v), class: "grid"}),
                             sv("text", {x: L - 6, y: y(v) + 3, "text-anchor": "end", class: "num"}, fmt(v)));
  const xs = niceStep(T, 8);
  for (let d = 0; d <= T + 1e-9; d += xs) {
    if (T - d < xs * 0.35 && d !== T && d !== 0) continue;
    g.push(sv("line", {x1: x(d), x2: x(d), y1: bottom, y2: bottom + 4, class: "axis"}),
           sv("text", {x: x(d), y: bottom + 15, "text-anchor": "middle", class: "num"}, fmt(d)));
  }
  g.push(sv("line", {x1: x(T), x2: x(T), y1: top, y2: laneTop + lanes * laneH, class: "ft"}),
         sv("text", {x: x(T) - 4, y: top + H * 0.62, "text-anchor": "end", class: "num"}, `final_time ${fmt(T)} d`));
  g.push(sv("line", {x1: L, x2: W - R, y1: bottom, y2: bottom, class: "axis"}),
         sv("text", {x: 6, y: top + 4, class: "cap"}, "cumulative"), sv("text", {x: 6, y: top + 16, class: "cap"}, "infections"));
  if (tl.threshold !== null) {
    g.push(sv("line", {x1: L, x2: W - R, y1: y(tl.threshold), y2: y(tl.threshold), class: "thr"}),
           sv("text", {x: W - R - 4, y: y(tl.threshold) - 4, "text-anchor": "end"}, `R_switch_threshold ${fmt(tl.threshold)}`));
    const sd = tl.standard.switch_day;
    if (sd !== null) g.push(sv("line", {x1: x(sd), x2: x(sd), y1: top, y2: laneTop + lanes * laneH, class: "sw"}),
                            sv("text", {x: x(sd) + 4, y: top + 10, fill: "var(--accent)", style: "fill:var(--accent)"}, `R switch ≈ day ${Math.round(sd)}`));
    else g.push(sv("text", {x: (L + W - R) / 2, y: top + H / 2, "text-anchor": "middle", class: "big"},
                   `R_switch_threshold not reached by final_time in the projection`));
  }
  for (const c of curves) {
    const pts = c.r.t.map((d, k) => `${x(d).toFixed(1)},${y(c.r.c[k]).toFixed(1)}`);
    g.push(sv("path", {d: "M" + pts.join("L"), class: "curve", stroke: c.col, style: `stroke:${c.col}`}));
    if (c.r.end) g.push(sv("text", {x: x(c.r.end.day), y: y(c.r.c[c.r.c.length - 1]) + 4, "text-anchor": "middle",
                                    style: `fill:${c.col};font-size:13px;font-weight:700`}, "×",
                           sv("title", {}, `${c.name}: ${c.r.end.reason} on day ${c.r.end.day} — a run ends there`)));
  }
  // lanes: when long shedders exist, per scenario
  g.push(sv("text", {x: L, y: laneTop - 9, class: "cap"}, "Long shedders present (bar) · ◆ onset · ▲ R_long switch · × a run ends (hover for details)"));
  scen.forEach((r, k) => {
    const cy = laneTop + k * laneH + laneH / 2, col = color(r.i);
    g.push(sv("text", {x: L - 8, y: cy + 4, "text-anchor": "end"}, r.name.length > 15 ? r.name.slice(0, 14) + "…" : r.name, sv("title", {}, r.name)),
           sv("line", {x1: L, x2: W - R, y1: cy, y2: cy, class: "track"}));
    const end = r.end ? r.end.day : T;
    if (r.onset_day !== null && r.onset_day < end)
      g.push(sv("rect", {x: x(r.onset_day), y: cy - 4, width: Math.max(x(end) - x(r.onset_day), 1), height: 8, rx: 2,
                         style: `fill:${col};opacity:.45`}));
    if (r.onset_day !== null) {
      const lbl = r.at_switch ? "onset at the R switch" : `onset day ${fmt(r.onset)}`;
      g.push(sv("path", {d: `M${x(r.onset_day)},${cy - 6}l5,6l-5,6l-5,-6z`, style: `fill:${col};stroke:var(--panel);stroke-width:1.5`},
                sv("title", {}, `${r.name}: ${lbl}${r.at_switch ? ` (≈ day ${Math.round(r.onset_day)})` : ""}`)));
    } else g.push(sv("text", {x: x(T) - 4, y: cy + 4, "text-anchor": "end", class: "cap"}, r.at_switch ? "onset never: threshold not reached" : "no onset before final_time"));
    if (r.long_switch_day !== null)
      g.push(sv("path", {d: `M${x(r.long_switch_day)},${cy - 6}l6,11h-12z`, style: `fill:var(--ink-2);stroke:var(--panel);stroke-width:1.5`},
                sv("title", {}, `${r.name}: R_long switch at ${fmt(r.long_threshold)} cumulative infections, ≈ day ${Math.round(r.long_switch_day)}`)));
    if (r.end) g.push(sv("text", {x: x(r.end.day), y: cy + 4, "text-anchor": "middle", style: "fill:var(--ink-2);font-weight:700"}, "×",
                         sv("title", {}, `${r.name}: ${r.end.reason} on day ${r.end.day}`)));
  });
  if (!scen.length) g.push(sv("text", {x: L, y: laneTop + 6, class: "cap"}, "No long-shedder scenario."));
  const cross = sv("line", {y1: top, y2: bottom, class: "cross", visibility: "hidden"});
  const hit = sv("rect", {x: L, y: top, width: W - L - R, height: H, fill: "transparent"});
  const svg = sv("svg", {viewBox: `0 0 ${W} ${total}`, width: W, height: total, role: "img",
                         "aria-label": "Projected cumulative infections over days, with the R switch threshold and each scenario's long-shedder onset"},
                 g, cross, hit);
  const tip = $("tip");
  hit.addEventListener("mousemove", (e) => {
    const rect = svg.getBoundingClientRect(), px = (e.clientX - rect.left) * W / rect.width;
    const day = Math.min(T, Math.max(0, (px - L) / (W - L - R) * T));
    cross.setAttribute("x1", x(day)); cross.setAttribute("x2", x(day)); cross.setAttribute("visibility", "visible");
    tip.replaceChildren(el("b", {}, `day ${Math.round(day)}`), ...curves.map(c => {
      const v = interp(c.r, day);
      return el("div", {class: "r"}, el("span", {}, el("span", {class: "swatch", style: `background:${c.col}`}), c.name),
                el("span", {}, v === null ? "ended" : fmt(Math.round(v))));
    }));
    tip.hidden = false;
    tip.style.left = Math.min(e.clientX + 14, innerWidth - tip.offsetWidth - 8) + "px";
    tip.style.top = (e.clientY + 14) + "px";
  });
  hit.addEventListener("mouseleave", () => { tip.hidden = true; cross.setAttribute("visibility", "hidden"); });
  box.replaceChildren(svg);
}

// --- files ------------------------------------------------------------------
async function loadFiles(select) {
  const {data} = await api("/api/files");
  $("dir").textContent = data.dir + "/";
  $("dir2").textContent = data.dir + "/";
  const sel = $("files");
  sel.replaceChildren(...data.files.map(f => el("option", {value: f.name, title: f.description || f.error || ""},
    f.name + (f.name === data.default ? "  (default)" : "") + (f.valid ? "" : "  — invalid"))));
  sel.value = select || data.default;
  return data;
}

async function loadFile(name) {
  const {ok, data} = await api(`/api/file?name=${encodeURIComponent(name)}`);
  if (!ok) { alert(data.error); return; }
  S = data.settings;
  snapshot = JSON.stringify(S);
  loadedFrom = name;
  nameTouched = false;
  $("files").value = name;
  $("saved").replaceChildren();
  const tab = currentTab() || location.hash.slice(1);
  renderForm();
  showTab(tab, false);
  changed();
}

async function save() {
  const name = $("fname").value.trim();
  const {ok, status, data} = await api("/api/save", {name, settings: S, overwrite: $("overwrite").checked});
  const out = $("saved");
  if (!ok) {
    out.replaceChildren(el("p", {class: "err"}, data.error),
      ...(data.errors ? [el("ul", {class: "msgs err"}, data.errors.map(e => el("li", {}, e)))] : []));
    if (status === 409) $("overwrite").focus();
    return;
  }
  snapshot = JSON.stringify(S);
  loadedFrom = name;
  nameTouched = false;
  $("overwrite").checked = false;
  changed();
  await loadFiles(name);
  const cmd = el("code", {class: "cmd"}, data.command);
  out.replaceChildren(el("p", {class: "okt"}, "Saved ", el("code", {}, data.saved)),
    el("p", {class: "muted"}, "Launch it on the HPC login node, inside tmux. The experiment is named by the minute it starts:"), cmd,
    el("button", {type: "button", onclick: (e) => {
      navigator.clipboard?.writeText(data.command).then(() => { e.target.textContent = "Copied"; });
    }}, "Copy command"));
}

$("load").addEventListener("click", () => {
  if ($("dirty").hidden || confirm("Discard unsaved changes?")) loadFile($("files").value);
});
$("fname").addEventListener("input", () => { nameTouched = true; });
$("save").addEventListener("click", save);
window.addEventListener("beforeunload", (e) => { if (!$("dirty").hidden) e.preventDefault(); });
window.addEventListener("hashchange", () => showTab(location.hash.slice(1), false));
let rz = null;
window.addEventListener("resize", () => { clearTimeout(rz); rz = setTimeout(drawTimeline, 120); });

renderTabs();
const wanted = new URLSearchParams(location.search).get("file");
loadFiles(wanted).then(d => loadFile(d.files.some(f => f.name === wanted) ? wanted : d.default));
