/* Which experiment this page shows, and the header's picker (top right).

   The server serves every experiment with a store under Data/figures
   (/api/experiments) and reads the one each request names (api.js apiUrl). The
   page picks one at boot: the URL's ?exp=, else the one last picked in this
   browser, else the server's --stamp. Picking another reloads the page on the
   same tab with ?exp= set, so nothing drawn from the old experiment survives,
   and two browser tabs can each show their own. */

const STUDIO_EXP_KEY = "studioExp";
let studioExps = {default: "", code: "", experiments: []};

async function studioExpBoot() {
  try {
    const r = await fetch("/api/experiments", {cache: "no-store"});
    if (r.ok) studioExps = await r.json();
  } catch (e) { /* no list: every request goes without exp, to the server's default */ }
  const tags = (studioExps.experiments || []).map(x => x.tag);
  const asked = new URLSearchParams(location.search).get("exp");
  let last = "";
  try { last = localStorage.getItem(STUDIO_EXP_KEY) || ""; } catch (e) {}
  const pick = [asked, last, studioExps.default].find(t => t && tags.includes(t)) || "";
  if (asked && asked !== pick) console.warn(`no studio store for experiment ${asked}; showing ${pick}`);
  STUDIO_EXP = pick;
  if (!pick) return pick;
  try { localStorage.setItem(STUDIO_EXP_KEY, pick); } catch (e) {}
  const q = new URLSearchParams(location.search);
  q.set("exp", pick);
  history.replaceState(null, "", location.pathname + "?" + q + location.hash);
  settingsUseExperiment(pick);
  return pick;
}

const studioExpRow = () => (studioExps.experiments || []).find(x => x.tag === STUDIO_EXP);

function studioExpSwitch(tag) {
  if (!tag || tag === STUDIO_EXP) return;
  try { localStorage.setItem(STUDIO_EXP_KEY, tag); } catch (e) {}
  const q = new URLSearchParams(location.search);
  q.set("exp", tag);
  location.assign(location.pathname + "?" + q + location.hash);
}

function studioExpMount(nav) {
  const rows = studioExps.experiments || [];
  if (!rows.length) return;
  const code = studioExps.code || "";
  const opt = x => `<option value="${stEsc(x.tag)}"${x.tag === STUDIO_EXP ? " selected" : ""}`
    + ` title="${stEsc(x.store)}: ${x.builds_current} of ${x.builds} clade builds at ${stEsc(code)}">`
    + `${stEsc(x.label)}${x.builds_current ? "" : " · no current builds"}</option>`;
  const el = document.createElement("span");
  el.className = "expsel";
  el.innerHTML = `<label for="expPick">Experiment</label>
    <select id="expPick" title="The experiment every tab reads. Clade builds at ${stEsc(code)}, the hash this checkout computes, are the ones it can use.">${rows.map(opt).join("")}</select>`;
  nav.append(el);
  const sel = el.querySelector("select");
  if (sel && sel.addEventListener) sel.addEventListener("change", () => studioExpSwitch(sel.value));
  const row = studioExpRow();
  if (row && typeof document.title === "string") document.title = `Studio · ${row.label}`;
}
