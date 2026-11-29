// Insertion review SPA: routing (#/list, #/locus/<id>), review widget, keyboard shortcuts, prefetch.

import { h, fmtInt, fmtNum, initTooltip, debounce, elementKey, verdictPill } from "./util.js";
import * as api from "./api.js";
import { renderTreePage } from "./treeview.js";
import { header, site400, window40k, clipCard, discordant, annotationTable, somaticTable } from "./views.js";
import { reconstructPage } from "./reconstruct.js";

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
  if (path.startsWith("locus/")) return { view: "locus", id: decodeURIComponent(path.slice(6)), filters, queue: p.get("queue") || null };
  if (path.startsWith("reconstruct/")) return { view: "reconstruct", id: decodeURIComponent(path.slice(12)), filters, queue: p.get("queue") || null };
  if (path === "tree") return { view: "tree", filters };
  return { view: "list", filters, offset };
}
export function go(view, id, filters, offset) {
  const qs = api.filterQS(filters || {});
  const extra = view === "list" && offset ? (qs ? "&" : "") + `offset=${offset}` : "";
  const one = view === "locus" || view === "reconstruct";
  const q = one && state.route?.queue ? (qs ? "&" : "") + `queue=${encodeURIComponent(state.route.queue)}` : "";
  location.hash = one ? `#/${view}/${encodeURIComponent(id)}${qs || q ? "?" + qs + q : ""}` : `#/list${qs || extra ? "?" + qs + extra : ""}`;
}

function setStatus(text, cls = "") { $status.textContent = text; $status.className = cls; }

async function route() {
  state.route = parseHash();
  if (state.route.view === "locus") await showLocus(state.route.id, state.route.filters);
  else if (state.route.view === "reconstruct") await showReconstruct(state.route.id, state.route.filters);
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
    h("a", { class: "navlink", href: "/", "data-tip": "back to the run overview" }, "← all runs"),
    h("a", { class: "navlink", href: "/somatic", "data-tip": "second sign-off of the first-pass TP LINE / ALU / SVA calls of every patient run" }, "secondary review"),
    h("a", { class: "navlink", href: `#/list${api.filterQS(r.filters || {}) ? "?" + api.filterQS(r.filters || {}) : ""}`, "data-tip": "this patient's loci" }, "loci"),
    h("span", { class: "muted" }, state.meta ? `${state.meta.patient} · ${state.meta.assembly} · ${fmtInt(state.meta.n_loci)} somatic loci` : ""),
    api.isFixture() ? h("span", { class: "pill warn", "data-tip": window.__apiError ? `API error: ${window.__apiError}` : "?fixture=1" }, "FIXTURE MODE") : null,
    activeFilterChips(r.filters || {}),
    h("a", { class: "navlink", href: "#/tree", "data-tip": "phylogeny with the reviewed insertions + TP53 clades (t)" }, "tree"),
    api.isFixture() ? null : h("a", { class: "navlink", href: "api/reviews.tsv", download: "", "data-tip": "TSV of verdicts + reviewer annotations, with the pipeline columns" }, "export"),
    h("span", { class: "spacer" }),
    isLocus ? [
      h("button", { class: "navbtn", disabled: !neighbour(-1), onclick: () => nav(-1), "data-tip": `previous locus${r.queue ? " in the cross-patient queue" : ""} (k / ←)` }, "◀ prev"),
      h("button", { class: "navbtn", disabled: !neighbour(1), onclick: () => nav(1), "data-tip": `next locus${r.queue ? " in the cross-patient queue" : ""} (j / →)` }, "next ▶"),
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
        h("td", {}, v ? (() => { const vp = verdictPill(r.review); return h("span", { class: `pill verdict ${vp.cls}`, "data-tip": vp.tip }, vp.text); })() : ""));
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
    meta.somatic ? h("label", { "data-tip": "only somatic loci are listed (rows of <P>.somatic.xlsx); narrow to a tier" }, "tier ",
      sel("somatic", [...Object.entries(meta.somatic.tiers).map(([t, n]) => [t, `tier ${t} (${n})`])], f.somatic)) : null,
    h("label", {}, "min carriers ", h("input", { name: "min_carriers", type: "number", min: 0, value: f.min_carriers || "", style: { width: "5em" } })),
    h("label", {}, "sort ", h("select", { name: "sort" }, [["order", "xlsx order"], ["position", "position"], ["tier", "tier"], ["carriers", "carriers ↓"], ["tprt", "TPRT score ↓"]].map(([v, t]) => h("option", { value: v, selected: (f.sort || "order") === v }, t)))),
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
  if (state.route.queue) lsSet("ir-queue-last", JSON.stringify({ key: runKey(), id: L.id }));
  renderLocus();
  setStatus(`loaded in ${Math.round(performance.now() - t0)} ms${L.timings?.total_ms ? ` (server ${L.timings.total_ms} ms)` : ""}`);
  // prefetch neighbours
  for (const d of [1, -1]) { const nb = neighbour(d); if (nb && nb.key === runKey()) api.prefetch(nb.id, filters); }
}

// ------------------------------------------------------------------ insert reconstruction (somatic review)
async function showReconstruct(id, filters) {
  const tok = ++state.token;
  renderNav();
  $main.replaceChildren(h("div", { class: "card" }, h("div", { class: "loading" }, h("span", { class: "spinner" }), ` reconstructing the insert of ${id}…`)));
  setStatus(`reconstructing ${id}…`, "busy");
  const t0 = performance.now();
  let L, R;
  try { [L, R] = await Promise.all([api.getLocus(id, filters), api.getReconstruction(id)]); }
  catch (e) {
    if (tok !== state.token) return;
    $main.replaceChildren(errorBox(e, id));
    setStatus("error", "err");
    return;
  }
  if (tok !== state.token) return;
  state.locus = L;
  state.recon = R;
  if (state.route.queue) lsSet("ir-queue-last", JSON.stringify({ key: runKey(), id: L.id }));
  renderRecon();
  setStatus(`reconstructed in ${Math.round(performance.now() - t0)} ms${R.timings?.total_ms ? ` (server ${R.timings.total_ms} ms)` : ""}`);
}

function locusHref(view, id) {
  const qs = api.filterQS(state.route?.filters || {});
  const q = state.route?.queue ? `${qs ? "&" : ""}queue=${encodeURIComponent(state.route.queue)}` : "";
  return `#/${view}/${encodeURIComponent(id)}${qs || q ? "?" + qs + q : ""}`;
}

function renderRecon() {
  const L = state.locus, R = state.recon;
  if (!L || !R || R.id !== L.id) return;
  const scroll = window.scrollY, same = $main.dataset.recon === R.id;
  const w = contentWidth();
  const page = h("div", { class: "locus recon" },
    h("div", { class: "card headcard" }, header(L, state.meta), reviewWidget(L), queueBar(),
      h("nav", { class: "toc" },
        h("a", { href: locusHref("locus", L.id), "data-tip": "back to the locus page (r)" }, "◀ locus page"),
        ...[["rc-summary", "summary"], ["rc-structure", "structure"], ["rc-reads", "reads"], ["rc-bases", "bases"], ["rc-segments", "segments"], ["rc-pairs", "mates"], ["rc-contigs", "contigs"]]
          .map(([id, t]) => h("a", { href: "javascript:void 0", onclick: () => document.getElementById(id)?.scrollIntoView({ behavior: "smooth", block: "start" }) }, t)))),
    reconstructPage(R, w - 2, state.reconOpts || (state.reconOpts = {})));
  $main.replaceChildren(page);
  $main.dataset.recon = R.id;
  $main.dataset.locus = "";
  document.title = `${L.id} · reconstruction`;
  renderNav();
  window.scrollTo(0, same ? scroll : 0);
}

function contentWidth() {
  return Math.max(360, ($main.clientWidth || window.innerWidth) - 34);
}

function renderLocus() {
  if (state.route?.view === "reconstruct") return renderRecon();
  const L = state.locus; if (!L) return;
  const scroll = window.scrollY;
  const sameLocus = $main.dataset.locus === L.id;
  $main.classList.remove("dim");
  const w = contentWidth();
  const clips = L.clips || [];
  const byS = { R: clips.find((c) => c.side === "R"), L: clips.find((c) => c.side === "L") };
  const clipOr = (side) => byS[side] ? clipCard(L, byS[side], side === "R" ? byS.L : byS.R, w - 2, state.collapse)
    : h("section", { class: "card", id: `clip-${side}` }, h("h2", {}, `Clip ${side}`), h("span", { class: "na" }, `no ${side} clip (one-sided locus?)`));
  const GROUPS = [
    ["grp-site", "1", "Insertion site / context", "400 bp site (hs1 +) and the 40 kb genomic neighbourhood",
      [site400(L), window40k(L, w, state.collapse)]],
    ["grp-R", "2", "Right clip · R · 5′ junction", "upstream flank → insert: junction reads, genome hit, RTE fit, discordant pairs + mates anchored on this side",
      [clipOr("R"), discordant(L, "R")]],
    ["grp-L", "3", "Left clip · L · 3′ junction", "insert → downstream flank: junction reads, genome hit, RTE fit, discordant pairs + mates anchored on this side",
      [clipOr("L"), discordant(L, "L")]],
    ["grp-other", "4", "Other information", "somatic table row, pipeline annotation columns",
      [somaticTable(L) || h("section", { class: "card", id: "somatic" }, h("h2", {}, "Somatic table"), h("span", { class: "na" }, "not in this run's somatic xlsx")),
        ...clips.filter((c) => c.side !== "R" && c.side !== "L").map((c) => clipCard(L, c, null, w - 2, state.collapse)),
        discordant(L, null), annotationTable(L)]],
  ];
  const toc = h("nav", { class: "toc" },
    GROUPS.map(([id, n, t]) => h("a", { href: "javascript:void 0", onclick: () => document.getElementById(id)?.scrollIntoView({ behavior: "smooth", block: "start" }) }, `${n} ${t.split(" · ")[0]}`)));
  const page = h("div", { class: "locus" },
    h("div", { class: "card headcard" }, header(L, state.meta), reviewWidget(L), annotationWidget(L), queueBar(),
      L.somatic ? h("div", { class: "rc-link" }, h("a", { class: "rv", href: locusHref("reconstruct", L.id),
        "data-tip": "somatic review: reconstruct the inserted sequence vs L1HS/L1PA2/L1PA3/AluY/SVA, inversions, duplications, transductions, mate matching (r)" },
        "🧬 reconstruct insert ▸")) : null,
      toc),
    GROUPS.map(([id, n, t, sub, body]) => h("div", { class: `group ${id}`, id },
      h("div", { class: "group-h" }, h("span", { class: "group-n" }, n), h("span", { class: "group-t" }, t), h("span", { class: "group-sub muted small" }, sub)),
      body.filter(Boolean))));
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
    h("div", { class: "rv-btns" }, rv.second_required ? h("span", { class: "rv-lab muted small" }, "1st") : null,
      btn("TP", "1", "tp"), btn("FP", "2", "fp"), btn("unsure", "3", "un"),
      h("button", { class: "rv rv-clear", onclick: () => saveReview(""), "data-tip": "clear verdict (0)" }, "0 clear")),
    note, msg, secondWidget(L));
}
function currentVerdict() { return state.locus?.review?.verdict || ""; }

// ---- second sign-off: a first-pass TP on a LINE / ALU / SVA call is a genuine TP only once it is
// signed off TP a second time (review.second_required / review.final come from the server).
/** true when the verdict keys (1/2/3/0) act on the SECOND sign-off: opened from the secondary review queue */
function secondMode() { return state.route?.queue === "somatic" && !!state.locus?.review?.second_required; }
const FINAL_TXT = { TP: "genuine TP ✓✓", pending: "awaiting second sign-off", FP: "rejected at second review", unsure: "unsure at second review" };
function secondWidget(L) {
  const rv = L.review || {};
  if (!rv.second_required) return null;
  const on = secondMode(), f = rv.final || "pending";
  const note = h("textarea", { id: "note2", rows: 1, placeholder: "second-review note" }, rv.note2 || "");
  const btn = (v, key, cls) => h("button", { class: `rv rv-${cls} ${rv.verdict2 === v ? "on" : ""}`, onclick: () => saveReview2(v),
    "data-tip": on ? `second sign-off: ${v} (key ${key})` : `second sign-off: ${v}` }, on ? `${key} ${v}` : v);
  note.addEventListener("keydown", (e) => {
    if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) { e.preventDefault(); note.blur(); }
    if (e.key === "Escape") note.blur();
  });
  note.addEventListener("change", () => saveReview2(state.locus?.review?.verdict2 || "", { quiet: true }));
  return h("div", { class: `review2 ${on ? "active" : ""}`, id: "review2" },
    h("div", { class: "rv-btns" }, h("span", { class: "rv-lab small", "data-tip": "LINE / ALU / SVA: only TP at the first review AND TP at this second sign-off is a genuine true positive" }, "2nd"),
      btn("TP", "1", "tp"), btn("FP", "2", "fp"), btn("unsure", "3", "un"),
      h("button", { class: "rv rv-clear", onclick: () => saveReview2(""), "data-tip": on ? "clear the second sign-off (0)" : "clear the second sign-off" }, on ? "0 clear" : "clear"),
      h("span", { class: `pill verdict v-${f}`, id: "rv2-final" }, FINAL_TXT[f] || f)),
    note, h("span", { class: "rv2-msg muted small" }, on ? "keys 1 / 2 / 3 / 0 set the second sign-off" : ""));
}
/** redraw the review widget from state.locus.review (keeps a focused first-review note intact) */
function redrawReview() {
  const old = document.getElementById("review"); if (!old || !state.locus) return;
  old.replaceWith(reviewWidget(state.locus));
}
async function saveReview2(verdict, { quiet = false, advance = false } = {}) {
  const L = state.locus; if (!L || !L.review?.second_required) return;
  const note = document.getElementById("note2")?.value ?? L.review.note2 ?? "";
  const say = (t, c) => { const m = document.querySelector(".rv2-msg"); if (m) { m.textContent = t; m.className = `rv2-msg small ${c}`; } };
  say("saving…", "busy");
  try {
    L.review = await api.postReview2(L.id, verdict, note);
    redrawReview();
    say(verdict ? `second sign-off saved: ${verdict}` : (quiet ? "note saved" : "second sign-off cleared"), "ok");
    setStatus(`second sign-off saved for ${L.id}`, "ok");
    if (advance && state.advance && neighbour(1)) setTimeout(() => nav(1), 150);
  } catch (e) {
    say(`save FAILED: ${e.message}`, "err");
    setStatus("second sign-off save failed", "err");
  }
}

async function saveReview(verdict, { quiet = false, advance = false } = {}) {
  const L = state.locus; if (!L) return;
  const note = document.getElementById("note")?.value ?? L.review?.note ?? "";
  let msg = document.querySelector(".rv-msg");
  if (msg) { msg.textContent = "saving…"; msg.className = "rv-msg small busy"; }
  try {
    const had2 = L.review?.verdict2 || "";
    const r = await api.postReview(L.id, verdict, note);
    L.review = r.review || { verdict, note };
    document.querySelectorAll(".review .rv[data-v]").forEach((b) => b.classList.toggle("on", b.dataset.v === verdict));
    // the second sign-off block appears / goes with a TP on a LINE / ALU / SVA call (not while typing a note)
    if (!quiet) { redrawReview(); msg = document.querySelector(".rv-msg"); }
    if (had2 && !L.review.verdict2) { const m2 = document.querySelector(".rv2-msg"); if (m2) { m2.textContent = `first verdict changed: second sign-off (${had2}) withdrawn`; m2.className = "rv2-msg small err"; } }
    if (msg) { msg.textContent = verdict ? `saved: ${verdict}` : (quiet ? "note saved" : "verdict cleared"); msg.className = "rv-msg small ok"; }
    setStatus(`review saved for ${L.id}`, "ok");
    if (advance && state.advance && neighbour(1)) setTimeout(() => nav(1), 150);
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
    const { review: rv, ...ov } = cur;
    L.annotation_override = ov;
    if (rv) L.review = rv;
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
  const nb = neighbour(d);
  if (!nb) return;
  if (nb.key && nb.key !== runKey()) openInRun(nb);
  else go(state.route?.view === "reconstruct" ? "reconstruct" : "locus", nb.id, state.route.filters);
}
/** jump to a locus of another patient run, loading that run first (its /p/<key>/ would otherwise bounce to /) */
async function openInRun(nb) {
  for (let n = 0; ; n++) {
    let p;
    try { p = await (await fetch(`/api/patients/${encodeURIComponent(nb.key)}/open`, { method: "POST" })).json(); }
    catch (e) { setStatus(`cannot open ${nb.key}: ${e.message || e}`, "err"); return; }
    if (p.state === "ready") break;
    if (p.state === "error") { setStatus(`${nb.key}: ${p.error}`, "err"); return; }
    setStatus(`loading run ${nb.key}… (${n}s)`, "busy");
    await new Promise((res) => setTimeout(res, 1000));
  }
  const view = state.route?.view === "reconstruct" ? "reconstruct" : "locus";
  location.href = `/p/${encodeURIComponent(nb.key)}/#/${view}/${encodeURIComponent(nb.id)}?queue=${encodeURIComponent(state.route.queue)}`;
}

// ------------------------------------------------------------------ cross-patient review queue
// /somatic stores the loci it lists (in its order) in localStorage "ir-queue"; a locus page opened with
// ?queue=<name> walks that list with prev/next, crossing into other patient runs.
function runKey() { const m = location.pathname.match(/^\/p\/([^/]+)\//); return m ? decodeURIComponent(m[1]) : null; }
function queueItems() {
  if (!state.route?.queue) return null;
  try { const q = JSON.parse(lsGet("ir-queue") || "null"); return q && q.name === state.route.queue ? q.items : null; } catch { return null; }
}
function queuePos() {
  const items = queueItems(), L = state.locus;
  if (!items || !L) return null;
  const k = runKey(), i = items.findIndex((x) => x.key === k && x.id === L.id);
  return i < 0 ? null : { items, i };
}
/** {key, id} of the previous (d<0) / next (d>0) locus: the queue when one is active, else the run's filtered list */
function neighbour(d) {
  const L = state.locus; if (!L) return null;
  if (state.route?.queue) {
    const qp = queuePos();
    if (!qp) return null;
    return qp.items[qp.i + (d > 0 ? 1 : -1)] || null;
  }
  const id = d > 0 ? L.next_id : L.prev_id;
  return id ? { key: runKey(), id } : null;
}
function queueBar() {
  if (!state.route?.queue) return null;
  const qp = queuePos();
  return h("div", { class: "queuebar" },
    h("a", { href: "/somatic", "data-tip": "back to the cross-patient list" }, "◀ secondary review"),
    qp ? h("span", {}, ` · ${fmtInt(qp.i + 1)} / ${fmtInt(qp.items.length)} in the queue (prev/next cross patient runs)`)
      : h("span", { class: "warn-txt" }, " · this locus is not in the stored queue — reopen it from the secondary review list"));
}
function setCollapse(v) { state.collapse = v; lsSet("ir-collapse", v ? "1" : "0"); renderLocus(); }

function errorBox(e, id) {
  return h("div", { class: "card errbox" }, h("h2", {}, "Error"),
    h("div", {}, id ? `could not load ${id}: ` : "", String(e.message || e)),
    h("div", { class: "muted small" }, "j/k still navigate if a neighbour is known; l = back to list"));
}

const HELP = [["j / →", "next locus"], ["k / ←", "previous locus"], ["1 / 2 / 3", "verdict TP / FP / unsure (opened from the secondary review: the SECOND sign-off)"], ["0", "clear verdict"],
  ["n", "focus note (Ctrl+Enter saves)"], ["g", "collapse transcripts to genes"], ["l", "back to list"], ["s", "somatic-xlsx loci only"], ["t", "phylogeny with reviewed insertions"], ["r", "insert reconstruction ⇄ locus page (somatic loci)"],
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
  else if ("1230".includes(k) && k.length === 1) {
    const v = { 1: "TP", 2: "FP", 3: "unsure", 0: "" }[k];
    (secondMode() ? saveReview2 : saveReview)(v, { advance: k !== "0" });
  }
  else if (k === "n") { e.preventDefault(); document.getElementById(secondMode() ? "note2" : "note")?.focus(); }
  else if (k === "g") setCollapse(!state.collapse);
  else if (k === "l") { if (r.queue) location.href = "/somatic"; else go("list", null, r.filters, 0); }
  else if (k === "s" && state.meta?.somatic) go("list", null, { somatic: "all" }, 0);
  else if (k === "r" && state.locus) {
    if (r.view === "reconstruct") location.hash = locusHref("locus", state.locus.id);
    else if (state.locus.somatic) location.hash = locusHref("reconstruct", state.locus.id);
  }
});

let lastW = 0;
window.addEventListener("resize", debounce(() => {
  const w = contentWidth();
  if ((state.route?.view === "locus" || state.route?.view === "reconstruct") && state.locus && Math.abs(w - lastW) > 20) { lastW = w; renderLocus(); }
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
