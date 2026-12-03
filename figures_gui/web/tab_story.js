/* Storyline: the paper's main message per figure, written here, beside the
   figure as last drawn. A message saves to the server as it is typed and a
   drawing when it is made, both under Data/figures/storyline/ (not in git).
   A drawing goes through the Export tab's capture (exCapture), at screen
   density, so it is the figure tab as its settings stand at that moment. */

const ST_MM = 183, ST_SCALE = 1.5;          // Export's two-column layout, 1.5 px per CSS px
let stData = null, stBusy = false;
const stPending = new Map();                // figure id -> {timer, text}

async function stLoad() {
  if (stData) return stData;
  try { const r = await fetch("/api/storyline", {cache: "no-store"}); stData = r.ok ? await r.json() : null; }
  catch (e) { stData = null; }
  return stData = stData || {messages: {}, images: {}};
}

async function stPost(body, keepalive) {
  const r = await fetch(apiUrl("/api/storyline"), {method: "POST", keepalive: !!keepalive,
    headers: {"Content-Type": "application/json"}, body: JSON.stringify(body)});
  const d = await r.json().catch(() => ({error: `HTTP ${r.status}`}));
  if (!r.ok) throw new Error(d.error || `HTTP ${r.status}`);
  return stData = d;
}

const stFigs = () => exFigures().filter(t => settings.stSupp || t.group === "figures");
const stImgUrl = id => `/api/storyline_img?id=${id}&v=${encodeURIComponent((stData.images[id] || {}).at || "")}`;
const stRules = () => [settingsSummary(), presetMatch() ? `set "${presetMatch()}"` : ""].filter(Boolean).join(" · ");
const stRow = id => document.querySelector(`#story_main .strow[data-id="${id}"]`);

function stSay(id, s) { const el = stRow(id)?.querySelector(".stsave"); if (el) el.textContent = s; }

async function stFlush(id, keepalive) {
  const p = stPending.get(id);
  if (!p) return;
  clearTimeout(p.timer);
  stPending.delete(id);
  try {
    await stPost({id, text: p.text}, keepalive);
    stSay(id, `saved ${new Date().toTimeString().slice(0, 5)}`);
  } catch (e) { stSay(id, `not saved: ${e.message}`); }
}
window.addEventListener("pagehide", () => [...stPending.keys()].forEach(id => stFlush(id, true)));

function stFigHtml(t) {
  const im = stData.images[t.id];
  return im
    ? `<a href="${stImgUrl(t.id)}" target="_blank" rel="noopener"><img src="${stImgUrl(t.id)}" alt="${presetEsc(tabHeading(t))}"></a>
       <div class="stmeta">drawn ${im.at}${im.exp ? ` from ${presetEsc(im.exp)}` : ""}${im.rules ? ` · ${presetEsc(im.rules)}` : ""}</div>`
    : `<div class="stnone">not drawn yet</div>`;
}

async function stDraw(ids, say) {
  if (stBusy) return;
  stBusy = true;
  document.querySelectorAll("#story_main button, #story_rail button").forEach(b => b.disabled = true);
  const dpi = ST_SCALE * exLayoutPx(ST_MM) * 25.4 / ST_MM;
  try {
    for (const id of ids) {
      const t = tabById(id);
      say(`drawing ${tabHeading(t)}…`);
      const cv = await exCapture(t, ST_MM, dpi);
      const png = cv.toDataURL("image/png"), rules = stRules();
      let src;
      try { await stPost({id, png, rules}); src = null; }
      catch (e) {                                   // not saved: show it anyway, for this visit
        stData.images[id] = {at: new Date().toISOString().slice(0, 16).replace("T", " ") + " (not saved)", rules};
        src = png;
        say(`${tabHeading(t)}: drawing not saved, ${e.message}`);
      }
      const box = stRow(id)?.querySelector(".stfigbox"), btn = stRow(id)?.querySelector(".stdraw");
      if (btn) btn.textContent = "Redraw figure";
      if (box) {
        box.innerHTML = stFigHtml(t);
        if (src) box.querySelector("img").src = src;
      }
    }
    say(`drew ${ids.length} figure${ids.length > 1 ? "s" : ""}.`);
  } catch (e) {
    say(`drawing failed: ${e.message}`);
  } finally {
    stBusy = false;
    document.querySelectorAll("#story_main button, #story_rail button").forEach(b => b.disabled = false);
  }
}

function stCopy(say) {
  const text = stFigs().map(t => `${tabHeading(t)}\n${(stPending.get(t.id) || {}).text ?? stData.messages[t.id] ?? ""}`.trim())
    .join("\n\n");
  navigator.clipboard.writeText(text).then(() => say("storyline copied as text."),
    e => say(`could not copy: ${e.message}`));
}

function storyRail(rail) {
  const say = s => { const el = document.getElementById("st_log"); if (el) el.textContent = s; };
  const draw = document.createElement("div");
  draw.className = "ctl";
  draw.innerHTML = `<button class="wide prim" id="st_all">Draw every figure</button>
    <div class="hint">Each figure tab is drawn as its settings stand now, one after the other:
      the studio flips through them while it works.</div>
    <button class="wide" id="st_copy">Copy the storyline as text</button>
    <div class="hint" id="st_log"></div>`;
  draw.querySelector("#st_all").onclick = () => stDraw(stFigs().map(t => t.id), say);
  draw.querySelector("#st_copy").onclick = () => stCopy(say);
  rail.append(card("Storyline", [
    checkControl({setting: "stSupp", label: "Supplementary figures"}),
    draw,
  ]));
}

async function renderStory(main) {
  await stLoad();
  const figs = stFigs();
  main.innerHTML = figs.map(t => `<div class="plot strow" data-id="${t.id}">
      <div class="stmsg">
        <h3><a href="#${t.id}">${tabHeading(t)}</a></h3>
        <div class="stlede">${t.lede || ""}</div>
        <textarea rows="4" placeholder="The main message of ${presetEsc(tabHeading(t))}…">${presetEsc(
          (stPending.get(t.id) || {}).text ?? stData.messages[t.id] ?? "")}</textarea>
        <div class="strowfoot"><span class="stsave"></span>
          <button type="button" class="stdraw">${stData.images[t.id] ? "Redraw" : "Draw"} figure</button></div>
      </div>
      <div class="stfigbox">${stFigHtml(t)}</div></div>`).join("");
  const grow = ta => { ta.style.height = "auto"; ta.style.height = ta.scrollHeight + 2 + "px"; };
  main.querySelectorAll(".strow").forEach(row => {
    const id = row.dataset.id, ta = row.querySelector("textarea");
    grow(ta);
    ta.addEventListener("input", () => {
      grow(ta);
      const p = stPending.get(id) || {};
      clearTimeout(p.timer);
      stPending.set(id, {text: ta.value, timer: setTimeout(() => stFlush(id), 700)});
      stSay(id, "editing…");
    });
    ta.addEventListener("blur", () => stFlush(id));
    row.querySelector(".stdraw").onclick = () => stDraw([id], s => stSay(id, s));
    row.querySelector("h3 a").onclick = ev => { ev.preventDefault(); showTab(id); };
  });
}

registerTab({
  id: "story", group: "tools", title: "Storyline", viewId: "viewStory",
  lede: "The main message of each figure, beside the figure. Write the message here; "
      + "it saves as you type. Draw a figure to put its current state next to it.",
  rail: storyRail,
  render: renderStory,
  rerenderOn: ["view"],
});
