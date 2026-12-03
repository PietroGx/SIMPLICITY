/* Studio settings: named sets of EVERY setting, every tab's, saved and loaded
   from the header (top right). Stored by server.py in
   figures_gui/studio_settings.json, so every experiment and every browser
   sees the same sets. Not the saved data settings (presets.js): those hold only
   the data rules and the HPC warms them; these hold the views too. */

const stEsc = v => String(v).replace(/[&<>"]/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"})[c]);
let studioSets = {};

async function studioSetsLoad() {
  try { const r = await fetch("/api/studio_sets", {cache: "no-store"}); studioSets = r.ok ? await r.json() : {}; }
  catch (e) { studioSets = {}; }
  return studioSets;
}
async function studioSetsPost(name, values) {
  const r = await fetch("/api/studio_sets", {method: "POST", headers: {"Content-Type": "application/json"},
    body: JSON.stringify({name, settings: values})});
  const d = await r.json();
  if (!r.ok) throw new Error(d.error || `HTTP ${r.status}`);
  studioSets = d;
}

/* every key the studio knows: a set from an older studio loads what it has, and
   a setting added since it was saved takes its default */
function studioSetPatch(saved) {
  const s = migrateSettings(Object.assign({}, saved));
  const patch = Object.fromEntries(Object.keys(SETTING_DEFAULTS).map(k => [k, k in s ? s[k] : SETTING_DEFAULTS[k]]));
  if (!SD_KERNELS.some(([k]) => k === patch.sdKernel)) patch.sdKernel = SETTING_DEFAULTS.sdKernel;
  COLOUR_SCOPES.forEach(sc => { const k = colourKey(sc, "cladePal");
    if (!CLADE_PALETTES.some(([v]) => v === patch[k])) patch[k] = "okabe"; });
  return patch;
}
const studioSetMatch = () => Object.keys(studioSets).sort().find(n => {
  const p = studioSetPatch(studioSets[n]);
  return Object.keys(p).every(k => String(p[k]) === String(settings[k]));
});

/* through setSettings, so every tab hears it; the clade last, since a new seed
   clears it; the build parameters snapped to this studio's grid, as at boot;
   then every rail rebuilt and every tab redrawn */
function studioSetApply(saved) {
  const patch = studioSetPatch(saved), clade = patch.clade;
  delete patch.clade;
  setSettings(patch);
  snapBuildSettings();
  setSetting("clade", clade);
  tabs.forEach(t => { t.railBuilt = false; staleTabs.add(t.id); });
  const t = tabById(activeTabId);
  if (t) renderTab(t);
}

function studioSetsMount(nav) {
  const el = document.createElement("span");
  el.className = "stsets";
  el.innerHTML = `<button type="button" class="st-open" aria-expanded="false"
      title="Save or load every setting of every tab">Studio settings ▾</button>
    <div class="st-menu" hidden></div>`;
  nav.append(el);
  const btn = el.querySelector(".st-open"), menu = el.querySelector(".st-menu");
  const fail = e => alert(`Could not save: ${e.message}`);
  const close = () => { menu.hidden = true; btn.setAttribute("aria-expanded", "false"); };
  const paint = () => {
    const names = Object.keys(studioSets).sort(), m = studioSetMatch();
    menu.innerHTML = `<div class="st-h">Saved studio settings</div>
      ${names.length ? `<div class="st-list">${names.map(n => `<div class="st-row${n === m ? " cur" : ""}">
          <button type="button" class="st-load" data-n="${stEsc(n)}" title="Load every setting of this set">${stEsc(n)}</button>
          ${n === m ? `<span class="st-tag">in force</span>` : ""}
          <button type="button" class="st-del" data-n="${stEsc(n)}" title="Delete this set">×</button></div>`).join("")}</div>`
        : `<div class="st-none">None saved yet.</div>`}
      <button type="button" class="st-save">Save current settings…</button>
      <div class="st-hint">A set holds every setting of every tab: data rules, views,
        colouring, the simulation shown. Shared by every experiment
        (figures_gui/studio_settings.json).</div>`;
  };
  btn.addEventListener("click", ev => {
    ev.stopPropagation();
    if (!menu.hidden) return close();
    menu.hidden = false; btn.setAttribute("aria-expanded", "true");
    menu.innerHTML = `<div class="st-none">loading…</div>`;
    studioSetsLoad().then(paint);
  });
  menu.addEventListener("click", ev => {
    ev.stopPropagation();
    const b = ev.target.closest && ev.target.closest("button");
    if (!b) return;
    const n = b.dataset.n;
    if (b.classList.contains("st-load") && studioSets[n]) { studioSetApply(studioSets[n]); close(); }
    else if (b.classList.contains("st-del") && confirm(`Delete the saved studio settings "${n}"?`))
      studioSetsPost(n, null).then(paint, fail);
    else if (b.classList.contains("st-save")) {
      const name = (prompt("Save every studio setting as:", studioSetMatch() || "") || "").trim();
      if (!name || (studioSets[name] && !confirm(`Replace the saved "${name}"?`))) return;
      studioSetsPost(name, Object.assign({}, settings)).then(paint, fail);
    }
  });
  if (typeof document.addEventListener !== "function") return;
  document.addEventListener("click", () => { if (!menu.hidden) close(); });
  document.addEventListener("keydown", ev => { if (ev.key === "Escape" && !menu.hidden) close(); });
}
