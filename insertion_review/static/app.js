// Insertion review SPA: routing (#/list, #/locus/<id>), review widget, keyboard shortcuts, prefetch.

import { h, fmtInt, fmtNum, initTooltip, debounce, elementKey } from "./util.js";
import * as api from "./api.js";
import { renderTreePage } from "./treeview.js";
import { header, site400, window40k, clipCard, discordant, annotationTable, somaticTable } from "./views.js";

const $main = document.getElementById("main");
const $nav = document.getElementById("nav");
const $status = document.getElementById("status");

const state = {
  meta: null,
  route: null,          // {view:"list"|"locus", id, filters}
  locus: null,          // current locus JSON
  token: 0,             // stale-response guard
  collapse: lsGet("ir-collapse") === "1",
  advance: lsGet("ir-advance") === "1",
  listSel: 0, listRows: [], listTotal: 0,
};

function lsGet(k) { try { return localStorage.getItem(k); } catch { return null; } }
function lsSet(k, v) { try { localStorage.setItem(k, v); } catch { /* ignore */ } }

// ------------------------------------------------------------------ routing
function parseHash() {
  const raw = location.hash.replace(/^#\/?/, "");
  const [path, qs] = raw.split("?");
  const p = new URLSearchParams(qs || "");
  const filters = {};
  for (const k of ["q", "cls", "call", "min_carriers", "reviewed", "somatic", "sort"]) if (p.get(k)) filters[k] = p.get(k);
  const offset = +(p.get("offset") || 0);
  if (path.startsWith("locus/")) return { view: "locus", id: decodeURIComponent(path.slice(6)), filters };
  if (path === "tree") return { view: "tree", filters };
  return { view: "list", filters, offset };
}
export function go(view, id, filters, offset) {
  const qs = api.filterQS(filters || {});
  const extra = view === "list" && offset ? (qs ? "&" : "") + `offset=${offset}` : "";
  location.hash = view === "locus" ? `#/locus/${encodeURIComponent(id)}${qs ? "?" + qs : ""}` : `#/list${qs || extra ? "?" + qs + extra : ""}`;
}

function setStatus(text, cls = "") { $status.textContent = text; $status.className = cls; }

async function route() {
  state.route = parseHash();
  if (state.route.view === "locus") await showLocus(state.route.id, state.route.filters);
  else if (state.route.view === "tree") await showTree();
  else await showList(state.route.filters, state.route.offset || 0);
}

// ------------------------------------------------------------------ nav bar
function renderNav() {
  const r = state.route || {};
  const L = state.locus;
  const isLocus = r.view === "locus";
  $nav.replaceChildren(...[
    h("a", { href: "/", class: "brand", "data-tip": "all patients" }, "insertion review"),
    h("a", { class: "navlink", href: `#/list${api.filterQS(r.filters || {}) ? "?" + api.filterQS(r.filters || {}) : ""}`, "data-tip": "this patient's loci" }, "loci"),
    h("span", { class: "muted" }, state.meta ? `${state.meta.patient} · ${state.meta.assembly} · ${fmtInt(state.meta.n_loci)} loci` : ""),
    api.isFixture() ? h("span", { class: "pill warn", "data-tip": window.__apiError ? `API error: ${window.__apiError}` : "?fixture=1" }, "FIXTURE MODE") : null,
    activeFilterChips(r.filters || {}),
    h("a", { class: "navlink", href: "#/tree", "data-tip": "phylogeny with the reviewed insertions + TP53 clades (t)" }, "tree"),
    api.isFixture() ? null : h("a", { class: "navlink", href: "api/reviews.tsv", download: "", "data-tip": "TSV of verdicts + reviewer annotations, with the pipeline columns" }, "export"),
    state.meta?.somatic ? h("a", { class: "navlink", href: "#/list?somatic=all", "data-tip": "only the loci of <P>.somatic.xlsx (s)" }, `somatic (${state.meta.somatic.n})`) : null,
    h("span", { class: "spacer" }),
    isLocus ? [
      h("button", { class: "navbtn", disabled: !L?.prev_id, onclick: () => nav(-1), "data-tip": "previous locus (k / ←)" }, "◀ prev"),
      h("button", { class: "navbtn", disabled: !L?.next_id, onclick: () => nav(1), "data-tip": "next locus (j / →)" }, "next ▶"),
      h("label", { class: "chk", "data-tip": "collapse transcripts to genes (g)" }, h("input", { type: "checkbox", checked: state.collapse, onchange: (e) => setCollapse(e.target.checked) }), "genes"),
      h("label", { class: "chk", "data-tip": "jump to the next locus after a verdict key (1/2/3)" }, h("input", { type: "checkbox", checked: state.advance, onchange: (e) => { state.advance = e.target.checked; lsSet("ir-advance", state.advance ? "1" : "0"); } }), "auto-advance"),
    ] : null,
    h("button", { class: "navbtn", onclick: toggleHelp, "data-tip": "keyboard shortcuts (?)" }, "?"),
  ].flat().filter(Boolean));
}
function activeFilterChips(f) {
  const ks = Object.entries(f).filter(([, v]) => v);
  if (!ks.length) return null;
  return h("span", { class: "chips" }, ks.map(([k, v]) => h("span", { class: "chip" }, `${k}=${v}`)));
}

// ------------------------------------------------------------------ tree view
async function showTree() {
  ++state.token;
  state.locus = null;
  renderNav();
  // keep the reviewed-only filter so prev/next on the opened locus walks the reviewed loci
  await renderTreePage($main, (id) => go("locus", id, { reviewed: "yes" }), setStatus);
}

// ------------------------------------------------------------------ list view
async function showList(filters, offset) {
  const tok = ++state.token;
  state.locus = null;
  renderNav();
  const limit = 100;
  const form = listForm(filters);
  const tableHost = h("div", { class: "loading-host" }, h("div", { class: "loading" }, h("span", { class: "spinner" }), " loading loci…"));
  $main.replaceChildren(h("section", { class: "card" }, form, tableHost));
  setStatus("loading list…", "busy");
  let res;
  try { res = await api.getLoci(filters, offset, limit); }
  catch (e) { if (tok === state.token) { tableHost.replaceChildren(errorBox(e)); setStatus("error", "err"); } return; }
  if (tok !== state.token) return;
  state.listRows = res.rows || []; state.listTotal = res.total || 0; state.listSel = 0;
  const pager = () => h("div", { class: "pager" },
    h("button", { disabled: offset <= 0, onclick: () => go("list", null, filters, Math.max(0, offset - limit)) }, "◀"),
    h("span", {}, res.total ? `${fmtInt(offset + 1)}–${fmtInt(Math.min(offset + limit, res.total))} of ${fmtInt(res.total)}` : "no matching loci"),
    h("button", { disabled: offset + limit >= res.total, onclick: () => go("list", null, filters, offset + limit) }, "▶"));
  const showTier = state.listRows.some((r) => r.tier);
  const tbl = h("table", { class: "tbl list" },
    h("thead", {}, h("tr", {}, [showTier ? "tier" : null, "locus", "class", "element", "conclusion", "kind", "gap", "TPRT", "score", "joint best", "carriers", "review"].filter(Boolean).map((x) => h("th", {}, x)))),
    h("tbody", {}, state.listRows.map((r, i) => {
      const v = r.review?.verdict || "";
      return h("tr", { class: i === 0 ? "sel" : "", dataset: { i }, onclick: () => go("locus", r.id, filters) },
        showTier ? h("td", {}, r.tier ? h("span", { class: `pill tier tier-${r.tier}`, "data-tip": r.tier_note || "" }, r.tier, r.tier_note ? " *" : "") : "") : null,
        h("td", { class: "mono" }, h("a", { href: `#/locus/${encodeURIComponent(r.id)}${api.filterQS(filters) ? "?" + api.filterQS(filters) : ""}` }, r.id)),
        h("td", {}, r.annotation_override
          ? [h("span", { class: `pill cls el-${elementKey(r.annotation_override.class)} override`,
              "data-tip": `reviewer class (pipeline: ${r.class || "?"})${r.annotation_override.note ? " — " + r.annotation_override.note : ""}` }, "✎ ", r.annotation_override.class),
            h("span", { class: "orig-cls", "data-tip": "pipeline class" }, r.class || "?")]
          : h("span", { class: `pill cls el-${elementKey(r.class)}` }, r.class || "?")),
        h("td", {}, r.element || ""), h("td", { class: "concl-cell" }, r.conclusion || ""), h("td", {}, r.kind || ""),
        h("td", { class: "num" }, fmtNum(r.gap)), h("td", {}, r.tprt_call ? h("span", { class: `pill call call-${r.tprt_call}` }, r.tprt_call) : ""),
        h("td", { class: "num" }, fmtNum(r.tprt_score, 1)), h("td", {}, r.joint_best || ""), h("td", { class: "num" }, fmtNum(r.n_carriers)),
        h("td", {}, v ? h("span", { class: `pill verdict v-${v}`, "data-tip": r.review?.note || "" }, v) : ""));
    })));
  tableHost.replaceChildren(pager(), tbl, pager());
  setStatus(`${fmtInt(res.total)} loci`);
  if (state.listRows[0]) api.prefetch(state.listRows[0].id, filters);
}

function listForm(f) {
  const meta = state.meta || { classes: [], calls: [] };
  const sel = (name, opts, cur) => h("select", { name }, h("option", { value: "" }, "any"),
    opts.map((o) => (Array.isArray(o) ? h("option", { value: o[0], selected: cur === o[0] }, o[1]) : h("option", { value: o, selected: cur === o }, o))));
  const form = h("form", { class: "filters", onsubmit: (e) => {
    e.preventDefault();
    const fd = new FormData(form), nf = {};
    for (const [k, v] of fd.entries()) if (String(v).trim()) nf[k] = String(v).trim();
    go("list", null, nf, 0);
  } },
    h("label", {}, "search ", h("input", { name: "q", type: "search", value: f.q || "", placeholder: "locus id, gene, conclusion…", size: 28 })),
    h("label", {}, "class ", sel("cls", meta.classes || [], f.cls)),
    h("label", {}, "TPRT call ", sel("call", meta.calls || [], f.call)),
    h("label", {}, "reviewed ", sel("reviewed", [["yes", "reviewed"], ["no", "not reviewed"], ["TP", "TP"], ["FP", "FP"], ["unsure", "unsure"]], f.reviewed)),
    meta.somatic ? h("label", { "data-tip": "rows of <P>.somatic.xlsx; default order = the xlsx order" }, "somatic ",
      sel("somatic", [["all", `all tiers (${meta.somatic.n})`], ...Object.entries(meta.somatic.tiers).map(([t, n]) => [t, `tier ${t} (${n})`])], f.somatic)) : null,
    h("label", {}, "min carriers ", h("input", { name: "min_carriers", type: "number", min: 0, value: f.min_carriers || "", style: { width: "5em" } })),
    h("label", {}, "sort ", h("select", { name: "sort" }, [["order", f.somatic ? "xlsx order" : "genome order"], ["position", "position"], ["tier", "tier"], ["carriers", "carriers ↓"], ["tprt", "TPRT score ↓"]].map(([v, t]) => h("option", { value: v, selected: (f.sort || "order") === v }, t)))),
    h("button", { type: "submit" }, "apply"),
    h("button", { type: "button", onclick: () => go("list", null, {}, 0) }, "reset"));
  return form;
}

function moveListSel(d) {
  const rows = $main.querySelectorAll("table.list tbody tr");
  if (!rows.length) return;
  rows[state.listSel]?.classList.remove("sel");
  state.listSel = Math.max(0, Math.min(rows.length - 1, state.listSel + d));
  rows[state.listSel].classList.add("sel");
  rows[state.listSel].scrollIntoView({ block: "nearest" });
  const r = state.listRows[state.listSel];
  if (r) api.prefetch(r.id, state.route.filters);
}

// ------------------------------------------------------------------ locus view
async function showLocus(id, filters) {
  const tok = ++state.token;
  renderNav();
  // keep the previous page visible but dimmed while loading (fast perceived navigation)
  const overlay = h("div", { class: "overlay" }, h("div", { class: "loading" }, h("span", { class: "spinner" }), ` loading ${id}…`));
  if ($main.querySelector(".locus")) { $main.classList.add("dim"); $main.append(overlay); }
  else $main.replaceChildren(h("div", { class: "card" }, h("div", { class: "loading" }, h("span", { class: "spinner" }), ` loading ${id}…`)));
  setStatus(`loading ${id}…`, "busy");
  const t0 = performance.now();
  let L;
  try { L = await api.getLocus(id, filters); }
  catch (e) {
    if (tok !== state.token) return;
    $main.classList.remove("dim");
    $main.replaceChildren(errorBox(e, id));
    setStatus("error", "err");
    return;
  }
  if (tok !== state.token) return;
  state.locus = L;
  renderLocus();
  setStatus(`loaded in ${Math.round(performance.now() - t0)} ms${L.timings?.total_ms ? ` (server ${L.timings.total_ms} ms)` : ""}`);
  // prefetch neighbours
  api.prefetch(L.next_id, filters);
  api.prefetch(L.prev_id, filters);
}

function contentWidth() {
  return Math.max(360, ($main.clientWidth || window.innerWidth) - 34);
}

function renderLocus() {
  const L = state.locus; if (!L) return;
  const scroll = window.scrollY;
  const sameLocus = $main.dataset.locus === L.id;
  $main.classList.remove("dim");
  const w = contentWidth();
  const clips = L.clips || [];
  const byS = { R: clips.find((c) => c.side === "R"), L: clips.find((c) => c.side === "L") };
  const toc = h("nav", { class: "toc" },
    [["site", "site 400 bp"], ["win40k", "40 kb"], ...clips.map((c) => [`clip-${c.side}`, `clip ${c.side}`]), ["disc", "discordant"], ["annot", "annotation"]]
      .map(([a, t]) => h("a", { href: "javascript:void 0", onclick: () => document.getElementById(a)?.scrollIntoView({ behavior: "smooth", block: "start" }) }, t)));
  const page = h("div", { class: "locus" },
    h("div", { class: "card headcard" }, header(L, state.meta), reviewWidget(L), annotationWidget(L), toc),
    site400(L),
    window40k(L, w, state.collapse),
    // R (5') first, then L (3'), then anything unexpected
    [byS.R, byS.L, ...clips.filter((c) => c.side !== "R" && c.side !== "L")].filter(Boolean)
      .map((c) => clipCard(L, c, c.side === "R" ? byS.L : byS.R, w - 2, state.collapse)),
    clips.length ? null : h("section", { class: "card" }, h("h2", {}, "Clips"), h("span", { class: "na" }, "no clips")),
    discordant(L),
    somaticTable(L),
    annotationTable(L));
  $main.replaceChildren(page);
  $main.dataset.locus = L.id;
  document.title = `${L.id} · insertion review`;
  renderNav();
  if (sameLocus) window.scrollTo(0, scroll); else window.scrollTo(0, 0);
}

// ------------------------------------------------------------------ review widget
function reviewWidget(L) {
  const rv = L.review || { verdict: "", note: "" };
  const note = h("textarea", { id: "note", rows: 2, placeholder: "note (n to focus, Ctrl+Enter to save)" }, rv.note || "");
  const msg = h("span", { class: "rv-msg muted small" }, rv.verdict ? `saved: ${rv.verdict}` : "not reviewed");
  const btn = (v, key, cls) => h("button", { class: `rv rv-${cls} ${rv.verdict === v ? "on" : ""}`, dataset: { v }, onclick: () => saveReview(v), "data-tip": `${v} (key ${key})` }, `${key} ${v}`);
  note.addEventListener("keydown", (e) => {
    if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) { e.preventDefault(); saveReview(currentVerdict()); note.blur(); }
    if (e.key === "Escape") note.blur();
  });
  note.addEventListener("change", () => saveReview(currentVerdict(), { quiet: true }));
  return h("div", { class: "review", id: "review" },
    h("div", { class: "rv-btns" }, btn("TP", "1", "tp"), btn("FP", "2", "fp"), btn("unsure", "3", "un"),
      h("button", { class: "rv rv-clear", onclick: () => saveReview(""), "data-tip": "clear verdict (0)" }, "0 clear")),
    note, msg);
}
function currentVerdict() { return state.locus?.review?.verdict || ""; }

async function saveReview(verdict, { quiet = false, advance = false } = {}) {
  const L = state.locus; if (!L) return;
  const note = document.getElementById("note")?.value ?? L.review?.note ?? "";
  const msg = document.querySelector(".rv-msg");
  if (msg) { msg.textContent = "saving…"; msg.className = "rv-msg small busy"; }
  try {
    await api.postReview(L.id, verdict, note);
    L.review = { verdict, note };
    document.querySelectorAll(".review .rv[data-v]").forEach((b) => b.classList.toggle("on", b.dataset.v === verdict));
    if (msg) { msg.textContent = verdict ? `saved: ${verdict}` : (quiet ? "note saved" : "verdict cleared"); msg.className = "rv-msg small ok"; }
    setStatus(`review saved for ${L.id}`, "ok");
    if (advance && state.advance && L.next_id) setTimeout(() => nav(1), 150);
  } catch (e) {
    if (msg) { msg.textContent = `save FAILED: ${e.message}`; msg.className = "rv-msg small err"; }
    setStatus("review save failed", "err");
  }
}

// ------------------------------------------------------------------ reviewer annotation override
// The pipeline annotation is shown read-only; the reviewer class/note are stored in the run's
// .review/<P>.reviews.sqlite (POST api/annotation/<id>) and never touch the pipeline files.
const OTHER = "__other__";
function annotationWidget(L) {
  const a = L.annotation || {}, so = L.somatic || {};
  const ov = L.annotation_override || { class: "", note: "", updated: null };
  const pipeCls = a.class || so.element_class || "?";
  const known = state.meta?.annotation_classes || state.meta?.classes || [];
  const isOther = !!ov.class && !known.includes(ov.class);
  const sel = h("select", { id: "ao-class", "data-tip": "reviewer class (overrides the pipeline class in the list, tree and export)" },
    h("option", { value: "" }, "— pipeline class —"),
    known.map((c) => h("option", { value: c, selected: ov.class === c }, c)),
    h("option", { value: OTHER, selected: isOther }, "other (free text)…"));
  const free = h("input", { type: "text", id: "ao-free", placeholder: "free-text class", value: isOther ? ov.class : "", size: 18, maxlength: 100,
    style: { display: isOther ? "" : "none" } });
  sel.addEventListener("change", () => { free.style.display = sel.value === OTHER ? "" : "none"; if (sel.value === OTHER) free.focus(); });
  const note = h("textarea", { id: "ao-note", rows: 1, placeholder: "annotation note (why the class is different)" }, ov.note || "");
  const msg = h("span", { class: "ao-msg muted small" }, ov.class || ov.note ? `saved ${fmtStamp(ov.updated)}` : "no override");
  const save = () => {
    const cls = sel.value === OTHER ? free.value.trim() : sel.value;
    if (sel.value === OTHER && !cls) { msg.textContent = "type a class first"; msg.className = "ao-msg small err"; return; }
    saveAnnotation(cls, note.value, msg);
  };
  free.addEventListener("keydown", (e) => { if (e.key === "Enter") { e.preventDefault(); save(); } });
  note.addEventListener("keydown", (e) => { if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) { e.preventDefault(); save(); } });
  return h("div", { class: "annot-ov", id: "annot-ov" },
    h("div", { class: "ao-pipe" }, h("span", { class: "muted" }, "pipeline: "),
      h("span", { class: `pill cls el-${elementKey(pipeCls)}` }, pipeCls),
      a.conclusion || so.conclusion ? h("span", { class: "muted small", "data-tip": a.conclusion || so.conclusion }, " ",
        String(a.conclusion || so.conclusion).slice(0, 48), String(a.conclusion || so.conclusion).length > 48 ? "…" : "") : null),
    h("div", { class: "ao-row" }, h("span", { class: "muted" }, "reviewer: "), sel, free,
      h("button", { class: "rv", onclick: save, "data-tip": "save the reviewer annotation" }, "save"),
      h("button", { class: "rv rv-clear", onclick: () => saveAnnotation("", "", msg), "data-tip": "remove the override (back to the pipeline class)" }, "clear")),
    note, msg);
}
function fmtStamp(t) { return t ? String(t).replace("T", " ").replace(/\.\d+Z$/, " UTC") : ""; }

async function saveAnnotation(cls, note, msg) {
  const L = state.locus; if (!L) return;
  msg.textContent = "saving…"; msg.className = "ao-msg small busy";
  try {
    const cur = await api.postAnnotation(L.id, cls, note, L.annotation_override?.updated ?? null);
    L.annotation_override = cur;
    setStatus(cls || note ? `annotation saved for ${L.id}` : `annotation cleared for ${L.id}`, "ok");
    renderLocus();
    const m = document.querySelector(".ao-msg");
    if (m) { m.textContent = cls || note ? `saved ${fmtStamp(cur.updated)}` : "override cleared"; m.className = "ao-msg small ok"; }
  } catch (e) {
    if (e.status === 409 && e.current) {
      // another tab saved first: show the stored state and say this edit was NOT applied
      L.annotation_override = e.current;
      renderLocus();
      const m = document.querySelector(".ao-msg");
      if (m) { m.textContent = `NOT saved: changed in another tab (now "${e.current.class || "none"}") — re-apply if needed`; m.className = "ao-msg small err"; }
    } else { msg.textContent = `save FAILED: ${e.message}`; msg.className = "ao-msg small err"; }
    setStatus("annotation save failed", "err");
  }
}

// ------------------------------------------------------------------ misc
function nav(d) {
  const L = state.locus; if (!L) return;
  const id = d > 0 ? L.next_id : L.prev_id;
  if (id) go("locus", id, state.route.filters);
}
function setCollapse(v) { state.collapse = v; lsSet("ir-collapse", v ? "1" : "0"); renderLocus(); }

function errorBox(e, id) {
  return h("div", { class: "card errbox" }, h("h2", {}, "Error"),
    h("div", {}, id ? `could not load ${id}: ` : "", String(e.message || e)),
    h("div", { class: "muted small" }, "j/k still navigate if a neighbour is known; l = back to list"));
}

const HELP = [["j / →", "next locus"], ["k / ←", "previous locus"], ["1 / 2 / 3", "verdict TP / FP / unsure"], ["0", "clear verdict"],
  ["n", "focus note (Ctrl+Enter saves)"], ["g", "collapse transcripts to genes"], ["l", "back to list"], ["s", "somatic-xlsx loci only"], ["t", "phylogeny with reviewed insertions"],
  ["list: j / k, Enter", "move selection, open"], ["?", "toggle this help"]];
function toggleHelp() {
  const ex = document.getElementById("help");
  if (ex) { ex.remove(); return; }
  document.body.append(h("div", { id: "help", class: "help", onclick: (e) => { if (e.target.id === "help") e.currentTarget.remove(); } },
    h("div", { class: "card" }, h("h2", {}, "Keyboard shortcuts"),
      h("table", { class: "tbl" }, h("tbody", {}, HELP.map(([k, v]) => h("tr", {}, h("th", { class: "mono" }, k), h("td", {}, v))))),
      h("div", { class: "muted small" }, "Directions: all strands are hs1 strands; clip/mate sequences are hs1-site-forward. ",
        "R clip = 5′ junction (upstream flank → insert), L clip = 3′ junction (insert → downstream flank)."))));
}

document.addEventListener("keydown", (e) => {
  const t = e.target;
  if (t && (t.tagName === "INPUT" || t.tagName === "TEXTAREA" || t.tagName === "SELECT" || t.isContentEditable)) return;
  if (e.ctrlKey || e.metaKey || e.altKey) return;
  const r = state.route || {};
  const k = e.key;
  if (k === "?") { toggleHelp(); return; }
  if (k === "Escape") { document.getElementById("help")?.remove(); return; }
  if (k === "t") { location.hash = "#/tree"; return; }
  if (r.view === "tree") { if (k === "l") go("list", null, {}, 0); else if (k === "s" && state.meta?.somatic) go("list", null, { somatic: "all" }, 0); return; }
  if (r.view === "list") {
    if (k === "j" || k === "ArrowDown") { e.preventDefault(); moveListSel(1); }
    else if (k === "k" || k === "ArrowUp") { e.preventDefault(); moveListSel(-1); }
    else if (k === "Enter") { const row = state.listRows[state.listSel]; if (row) go("locus", row.id, r.filters); }
    else if (k === "/") { e.preventDefault(); $main.querySelector("input[name=q]")?.focus(); }
    return;
  }
  if (k === "j" || k === "ArrowRight") { e.preventDefault(); nav(1); }
  else if (k === "k" || k === "ArrowLeft") { e.preventDefault(); nav(-1); }
  else if (k === "1") saveReview("TP", { advance: true });
  else if (k === "2") saveReview("FP", { advance: true });
  else if (k === "3") saveReview("unsure", { advance: true });
  else if (k === "0") saveReview("");
  else if (k === "n") { e.preventDefault(); document.getElementById("note")?.focus(); }
  else if (k === "g") setCollapse(!state.collapse);
  else if (k === "l") go("list", null, r.filters, 0);
  else if (k === "s" && state.meta?.somatic) go("list", null, { somatic: "all" }, 0);
});

let lastW = 0;
window.addEventListener("resize", debounce(() => {
  const w = contentWidth();
  if (state.route?.view === "locus" && state.locus && Math.abs(w - lastW) > 20) { lastW = w; renderLocus(); }
}, 200));

// ------------------------------------------------------------------ boot
(async function boot() {
  initTooltip();
  const tb = document.getElementById("topbar");
  new ResizeObserver(() => document.documentElement.style.setProperty("--topbar-h", tb.offsetHeight + "px")).observe(tb);
  setStatus("connecting…", "busy");
  try { state.meta = await api.init(); }
  catch (e) { $main.replaceChildren(errorBox(e)); setStatus("no API and no fixture", "err"); return; }
  lastW = contentWidth();
  window.addEventListener("hashchange", route);
  if (!location.hash || location.hash === "#" || location.hash === "#/") {
    // fixture mode lands on the fixture locus; otherwise on the list
    if (api.isFixture()) { const r = await api.getLoci({}, 0, 1); history.replaceState(null, "", `#/locus/${encodeURIComponent(r.rows[0].id)}`); }
    else history.replaceState(null, "", "#/list");
  }
  route();
})();
