// Data layer: talks to the Flask API, or serves fixture_locus.json in fixture mode
// (?fixture=1, or automatically when /api/meta is unreachable).

const LRU_MAX = 24;
const cache = new Map();          // key -> Promise<locus>
let fixtureMode = new URLSearchParams(location.search).has("fixture");
let fixture = null, fakeRows = null;
const fakeReviews = new Map();
const fakeAnnotations = new Map(); // fixture mode only: id -> {class, note, updated} (not persisted)

export const isFixture = () => fixtureMode;

export function filterQS(f) {
  const p = new URLSearchParams();
  for (const k of ["q", "cls", "call", "min_carriers", "reviewed", "somatic", "sort"]) if (f[k] != null && f[k] !== "") p.set(k, f[k]);
  return p.toString();
}

async function getJSON(url, opts = {}) {
  const ctl = new AbortController();
  const t = setTimeout(() => ctl.abort(), opts.timeout || 60000);
  try {
    const r = await fetch(url, { ...opts, signal: ctl.signal });
    if (!r.ok) {
      let msg = `${r.status} ${r.statusText}`;
      try { const j = await r.json(); if (j.error) msg += `: ${j.error}`; } catch { /* not json */ }
      throw Object.assign(new Error(msg), { status: r.status });
    }
    return await r.json();
  } finally { clearTimeout(t); }
}

/** Decide mode once at start-up. Returns meta. */
export async function init() {
  if (!fixtureMode) {
    try { return await getJSON("api/meta", { timeout: 4000 }); }
    catch (e) {
      console.warn("API unreachable, switching to fixture mode", e);
      fixtureMode = true;
      window.__apiError = String(e.message || e);
    }
  }
  await loadFixture();
  return {
    patient: fixture.patient, assembly: fixture.discovery?.assembly || "?", n_loci: fakeRows.length,
    classes: [...new Set(fakeRows.map((r) => r.class))].sort(),
    calls: [...new Set(fakeRows.map((r) => r.tprt_call))].sort(),
  };
}

// ------------------------------------------------------------------ fixture emulation
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
async function loadFixture() {
  if (fixture) return;
  const r = await fetch("fixture_locus.json");
  fixture = await r.json();
  try { for (const [k, v] of Object.entries(JSON.parse(localStorage.getItem("ir-fixture-reviews") || "{}"))) fakeReviews.set(k, v); } catch { /* ignore */ }
  // a deterministic fake list so list view / paging / prev-next can be exercised
  const classes = ["L1", "Alu", "SVA", "ERV", "unknown (unmapped complex insertion)", "artefact"];
  const calls = ["TPRT", "LIKELY_TPRT", "UNCERTAIN", "NOT_TPRT"];
  const kinds = ["TSD", "TSD", "TSD", "BLUNT", "DELETION", "ONE_SIDED"];
  let seed = 11; const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647);
  fakeRows = [];
  for (let i = 0; i < 237; i++) {
    const c = i === 0 ? "L1" : classes[Math.floor(rnd() * classes.length)];
    const kind = i === 0 ? "TSD" : kinds[Math.floor(rnd() * kinds.length)];
    const gap = i === 0 ? fixture.discovery.gap : kind === "TSD" ? 5 + Math.floor(rnd() * 15) : kind === "DELETION" ? -Math.floor(rnd() * 30) - 1 : 0;
    const chr = 1 + Math.floor(i / 11);
    const st = 100000 + Math.floor(rnd() * 9e7);
    const id = i === 0 ? fixture.id : `chr${chr > 22 ? "X" : chr}:${st}-${st + Math.max(gap, 0)}`;
    fakeRows.push({
      id, class: c, conclusion: i === 0 ? fixture.annotation.conclusion : `${c} insertion`, kind, gap,
      tprt_call: i === 0 ? "TPRT" : calls[Math.floor(rnd() * calls.length)], tprt_score: i === 0 ? fixture.annotation.tprt_score : +(rnd() * 10).toFixed(1),
      joint_best: rnd() < 0.3 ? "ROOT" : `clade_${Math.floor(rnd() * 300)}`, n_carriers: Math.floor(rnd() * 117),
      element: c === "L1" ? "L1HS" : c === "Alu" ? "AluYa5" : c === "SVA" ? "SVA_E" : "",
      review: null,
    });
  }
}
function fakeFilter(f) {
  const q = (f.q || "").toLowerCase();
  let rows = fakeRows.map((r) => ({ ...r, review: fakeReviews.get(r.id) || null,
    annotation_override: fakeAnnotations.get(r.id)?.class ? fakeAnnotations.get(r.id) : null }));
  if (q) rows = rows.filter((r) => (r.id + " " + r.conclusion + " " + r.element).toLowerCase().includes(q));
  if (f.cls) rows = rows.filter((r) => r.class === f.cls);
  if (f.call) rows = rows.filter((r) => r.tprt_call === f.call);
  if (f.min_carriers) rows = rows.filter((r) => r.n_carriers >= +f.min_carriers);
  if (f.reviewed === "yes") rows = rows.filter((r) => r.review && r.review.verdict);
  if (f.reviewed === "no") rows = rows.filter((r) => !(r.review && r.review.verdict));
  if (["TP", "FP", "unsure"].includes(f.reviewed)) rows = rows.filter((r) => r.review?.verdict === f.reviewed);
  if (f.sort === "carriers") rows.sort((a, b) => b.n_carriers - a.n_carriers);
  if (f.sort === "tprt") rows.sort((a, b) => b.tprt_score - a.tprt_score);
  return rows;
}

/** reshape the fixture so other locus kinds / null paths get exercised in fixture mode */
function fixtureVariant(L, row, i) {
  const v = L.view400;
  L.discovery.kind = row.kind; L.discovery.gap = row.gap;
  if (row.kind === "DELETION") {
    v.highlights = [{ start: L.lift.start, end: L.lift.start - row.gap, type: "DELETION", label: `deletion ${-row.gap} bp` }];
    L.lift.end = L.lift.start; L.lift.start = L.lift.start - row.gap;
    v.junctions[0].flank_end = L.lift.end; v.junctions[1].flank_start = L.lift.start;
  } else if (row.kind === "BLUNT") {
    v.highlights = [{ start: L.lift.start, end: L.lift.start, type: "BREAKPOINT", label: "blunt" }];
    L.lift.end = L.lift.start; v.junctions[0].flank_end = L.lift.start;
  } else if (row.kind === "ONE_SIDED") {
    L.discovery.one_sided_token = "polyA_" + L.discovery.end; v.highlights = [];
    v.junctions = v.junctions.filter((j) => j.side === "R");
    L.clips = L.clips.filter((c) => c.side === "R");
    L.discordant_pairs = L.discordant_pairs.filter((p) => p.side === "R");
  }
  if (i % 4 === 3) { // lift trouble + no RTE fits
    L.lift.ok = false; L.lift.note = "breakpoints lift 212 bp apart"; L.lift.strand = "-";
    for (const c of L.clips) c.rte = null;
  }
  if (i % 5 === 4) { L.lift = null; L.view400 = null; L.view40k = null; L.clips = []; L.discordant_pairs = []; L.clip_mates = []; L.genotype = null; }
}

// ------------------------------------------------------------------ public API
export async function getLoci(f, offset = 0, limit = 100) {
  if (fixtureMode) {
    await sleep(150);
    const rows = fakeFilter(f);
    return { total: rows.length, rows: rows.slice(offset, offset + limit) };
  }
  const qs = filterQS(f);
  return getJSON(`api/loci?${qs}${qs ? "&" : ""}offset=${offset}&limit=${limit}`);
}

async function fetchLocus(id, f) {
  if (fixtureMode) {
    await sleep(700); // emulate backend latency so loading states are visible
    const rows = fakeFilter(f);
    let i = rows.findIndex((r) => r.id === id);
    const L = structuredClone(fixture);
    if (i < 0 && id !== fixture.id) throw Object.assign(new Error(`404 locus ${id} not in fixture list`), { status: 404 });
    const row = i >= 0 ? rows[i] : null;
    L.id = id;
    if (row) { L.annotation.class = row.class; L.annotation.tprt_call = row.tprt_call; L.annotation.tprt_score = row.tprt_score; }
    L.index = i; L.total = rows.length;
    L.prev_id = i > 0 ? rows[i - 1].id : null;
    L.next_id = i >= 0 && i < rows.length - 1 ? rows[i + 1].id : null;
    L.review = fakeReviews.get(id) || { verdict: "", note: "" };
    L.annotation_override = fakeAnnotations.get(id) || { class: "", note: "", updated: null };
    if (row) fixtureVariant(L, row, i);
    return L;
  }
  const qs = filterQS(f);
  return getJSON(`api/locus/${encodeURIComponent(id)}${qs ? "?" + qs : ""}`);
}

/** Cached locus fetch (also used for prefetch). */
export function getLocus(id, f) {
  const key = id + "?" + filterQS(f);
  if (cache.has(key)) {
    const p = cache.get(key); cache.delete(key); cache.set(key, p); // LRU bump
    return p;
  }
  const p = fetchLocus(id, f);
  p.catch(() => cache.delete(key));
  cache.set(key, p);
  while (cache.size > LRU_MAX) cache.delete(cache.keys().next().value);
  return p;
}
const rcache = new Map();          // id -> Promise<reconstruction>
/** insert reconstruction (somatic review tool), api/reconstruct/<id> */
export function getReconstruction(id) {
  if (rcache.has(id)) return rcache.get(id);
  const p = getJSON(`api/reconstruct/${encodeURIComponent(id)}`, { timeout: 180000 });
  p.catch(() => rcache.delete(id));
  rcache.set(id, p);
  while (rcache.size > 8) rcache.delete(rcache.keys().next().value);
  return p;
}
export function prefetch(id, f) { if (id) getLocus(id, f).catch(() => {}); }

/** update cached copies after a review so going back shows the saved verdict */
function patchCache(id, review) {
  for (const [k, p] of cache) if (k.startsWith(id + "?")) cache.set(k, p.then((L) => ({ ...L, review })));
}

export async function postReview(id, verdict, note) {
  const review = { verdict, note };
  if (fixtureMode) {
    await sleep(120);
    fakeReviews.set(id, review);
    try { localStorage.setItem("ir-fixture-reviews", JSON.stringify(Object.fromEntries(fakeReviews))); } catch { /* ignore */ }
    patchCache(id, review);
    return { ok: true };
  }
  const r = await getJSON(`api/review/${encodeURIComponent(id)}`, {
    method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(review), timeout: 15000,
  });
  patchCache(id, r.review || review);
  return r;
}

/** Second sign-off (first-pass TP on a LINE / ALU / SVA call). Returns the stored review state. */
export async function postReview2(id, verdict, note) {
  if (fixtureMode) throw new Error("no second sign-off in fixture mode");
  const r = await getJSON(`api/review2/${encodeURIComponent(id)}`, {
    method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ verdict, note }), timeout: 15000,
  });
  patchCache(id, r.review);
  return r.review;
}

/** Reviewer annotation override (class + note; both "" clears). baseUpdated = the "updated" the page
 *  loaded: the server answers 409 (err.status) with err.current when another tab saved in between. */
export async function postAnnotation(id, cls, note, baseUpdated) {
  let cur;
  if (fixtureMode) {
    await sleep(120);
    cur = { class: cls, note, updated: new Date().toISOString() };
    fakeAnnotations.set(id, cur);
  } else {
    const r = await fetch(`api/annotation/${encodeURIComponent(id)}`, {
      method: "POST", headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ class: cls, note, base_updated: baseUpdated ?? null }),
    });
    let j = {};
    try { j = await r.json(); } catch { /* not json */ }
    if (!r.ok) throw Object.assign(new Error(`${r.status}: ${j.error || r.statusText}`), { status: r.status, current: j.current });
    cur = j.annotation_override;
    // the class decides whether a second sign-off is needed: the server re-derives the review state
    if (j.review) { patchCache(id, j.review); cur = { ...cur, review: j.review }; }
  }
  { const { review: _r, ...ov } = cur;
    for (const [k, p] of cache) if (k.startsWith(id + "?")) cache.set(k, p.then((L) => ({ ...L, annotation_override: ov }))); }
  return cur;
}
