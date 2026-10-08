// SVG genome-browser tracks: ruler, markers, hit arrows, RepeatMasker, transcripts.
// All coordinates are hs1, 0-based half-open, drawn on the hs1 + strand (left → right).

import { s, h, fmtInt, fmtLen, fmtPct, niceStep, pack, repeatKey, strandSym, isNum } from "./util.js";

const GUTTER = 84;     // left label gutter
const MR = 10;         // right margin

/**
 * opts: {contig, start, end, width, rmsk, transcripts, collapse,
 *        markers: [{start, end, label, kind: "site"|"centre"}],
 *        hits: [{...hit, colour: "this"|"other"|"mate", label}] }
 */
export function genomeTracks(opts) {
  const W = Math.max(360, Math.floor(opts.width || 1000));
  const { start, end } = opts;
  const span = Math.max(1, end - start);
  const plotW = W - GUTTER - MR;
  const x = (p) => GUTTER + ((p - start) / span) * plotW;
  const clampX = (p) => Math.min(W - MR, Math.max(GUTTER, x(p)));
  const g = s("g");
  let y = 0;

  // ---- ruler
  y = ruler(g, { start, end, x, W, contig: opts.contig, y });

  // ---- hits
  const hits = (opts.hits || []).filter((d) => isNum(d.start) && isNum(d.end));
  if (opts.hits) {
    y += 4;
    const order = { this: 0, other: 1, mate: 2, cmate: 3 };
    hits.sort((a, b) => (order[a.colour] ?? 3) - (order[b.colour] ?? 3) || a.start - b.start);
    // pack on pixel extent so tiny hits do not overdraw
    const pk = pack(hits, (d) => x(d.start), (d) => Math.max(x(d.end), x(d.start) + 9), 3, 12);
    const rowH = 11, n = Math.max(1, pk.n);
    label(g, "clip / mate hits", y + 8);
    if (!hits.length) g.append(s("text", { x: GUTTER + 4, y: y + 9, class: "trk-empty" }, "no hits in window"));
    hits.forEach((d, i) => {
      const yy = y + pk.rows[i] * rowH;
      g.append(arrow(clampX(d.start), clampX(d.end), yy + 1, rowH - 3, d.strand, `hit hit-${d.colour}`, hitTip(d)));
    });
    y += n * rowH + 4;
  }

  // ---- RepeatMasker
  y += 4;
  y = rmskTrack(g, opts.rmsk || [], { x, clampX, y, start, end });

  // ---- transcripts
  y += 6;
  y = txTrack(g, opts.transcripts || [], { x, clampX, y, start, end, W, collapse: opts.collapse });

  const H = y + 6;
  // ---- markers (vertical, drawn on top over the whole height)
  const mk = s("g");
  for (const m of opts.markers || []) {
    if (!isNum(m.start)) continue;
    const e = isNum(m.end) ? m.end : m.start;
    if (e < start || m.start > end) continue;
    const x0 = clampX(m.start), x1 = Math.max(clampX(e), x0 + 1.5);
    const cls = `marker marker-${m.kind || "site"}`;
    mk.append(s("rect", { x: x0 - 0.5, y: 14, width: x1 - x0 + 1, height: H - 14, class: cls, "data-tip": m.label || "" }));
    if (m.kind !== "centre") {
      const cx = (x0 + x1) / 2;
      mk.append(s("path", { d: `M${cx - 5},14 L${cx + 5},14 L${cx},21 Z`, class: "marker-head", "data-tip": m.label || "" }));
    }
  }
  const svg = s("svg", { width: W, height: H, viewBox: `0 0 ${W} ${H}`, class: "tracks" }, g, mk);
  return svg;
}

function label(g, text, y) {
  g.append(s("text", { x: 4, y, class: "trk-label" }, text));
}

function ruler(g, { start, end, x, W, contig, y }) {
  const span = end - start;
  const step = niceStep(span, Math.max(4, Math.floor((W - GUTTER) / 110)));
  g.append(s("text", { x: 4, y: y + 10, class: "trk-label" }, contig || ""));
  g.append(s("line", { x1: x(start), x2: x(end), y1: y + 13, y2: y + 13, class: "ruler-line" }));
  for (let p = Math.ceil(start / step) * step; p <= end; p += step) {
    const xx = x(p);
    g.append(s("line", { x1: xx, x2: xx, y1: y + 9, y2: y + 13, class: "ruler-tick" }));
    const lab = fmtInt(p), half = lab.length * 2.8;
    if (xx - half >= GUTTER - 4 && xx + half <= W - 2) g.append(s("text", { x: xx, y: y + 7, class: "ruler-txt", "text-anchor": "middle" }, lab));
  }
  g.append(s("text", { x: W - MR, y: y + 24, class: "ruler-span", "text-anchor": "end" }, `${fmtLen(span)} window · hs1 + strand →`));
  return y + 26;
}

/** box with a pointed end in the strand direction and chevrons inside */
function arrow(x0, x1, y, hgt, strand, cls, tip) {
  const w = Math.max(1, x1 - x0);
  const head = Math.min(5, w * 0.5);
  let d;
  if (strand === "+") d = `M${x0},${y} H${x1 - head} L${x1},${y + hgt / 2} L${x1 - head},${y + hgt} H${x0} Z`;
  else if (strand === "-") d = `M${x1},${y} H${x0 + head} L${x0},${y + hgt / 2} L${x0 + head},${y + hgt} H${x1} Z`;
  else d = `M${x0},${y} H${x1} V${y + hgt} H${x0} Z`;
  const grp = s("g", { class: cls, "data-tip": tip });
  grp.append(s("path", { d }));
  if (w > 16 && (strand === "+" || strand === "-")) grp.append(chevrons(x0 + 3, x1 - head - 2, y + hgt / 2, Math.min(3, hgt / 2 - 1), strand, "chev-in"));
  return grp;
}

/** row of chevrons > > > (or < < <) between x0..x1 centred on y */
function chevrons(x0, x1, y, r, strand, cls, every = 12) {
  if (x1 - x0 < 6) return s("g");
  let d = "";
  for (let xx = x0 + every / 2; xx < x1 - 2; xx += every) {
    d += strand === "+" ? `M${xx - r},${y - r} L${xx},${y} L${xx - r},${y + r} ` : `M${xx + r},${y - r} L${xx},${y} L${xx + r},${y + r} `;
  }
  return s("path", { d, class: cls });
}

function rmskTip(r) {
  const len = r.end - r.start;
  const cons = isNum(r.rep_start) ? `\nconsensus ${r.rep_start}-${r.rep_end}${isNum(r.rep_left) ? ` (left ${r.rep_left})` : ""}` : "";
  return `${r.name}  [${r.class}${r.family && r.family !== r.class ? "/" + r.family : ""}]\n` +
    `strand ${strandSym(r.strand)} (${r.strand === "-" ? "element runs right→left on hs1" : "element runs left→right on hs1"})\n` +
    `${fmtInt(r.start)}-${fmtInt(r.end)} (${fmtLen(len)})\ndiv ${isNum(r.div) ? r.div + "%" : "–"}${cons}`;
}

function rmskTrack(g, rmsk, { x, clampX, y, start, end }) {
  const items = rmsk.filter((r) => r.end > start && r.start < end);
  label(g, "RepeatMasker", y + 9);
  if (!items.length) {
    g.append(s("text", { x: GUTTER + 4, y: y + 9, class: "trk-empty" }, "no repeats"));
    return y + 14;
  }
  const pk = pack(items, (r) => clampX(r.start), (r) => clampX(r.end) + 1, 1, 4);
  const rowH = 13;
  items.forEach((r, i) => {
    const yy = y + pk.rows[i] * rowH;
    const x0 = clampX(r.start), x1 = Math.max(clampX(r.end), x0 + 1);
    const grp = arrow(x0, x1, yy, rowH - 3, r.strand, `rmsk rc-${repeatKey(r)}`, rmskTip(r));
    const nm = String(r.name);
    if (x1 - x0 > nm.length * 5.6 + 18) {
      grp.append(s("text", { x: (x0 + x1) / 2, y: yy + rowH - 5.5, class: "rmsk-name", "text-anchor": "middle" }, nm));
    }
    g.append(grp);
  });
  return y + pk.n * rowH + 2;
}

/** merge transcripts per gene (union of exons, widest CDS) */
function collapseGenes(txs) {
  const by = new Map();
  for (const t of txs) {
    const k = (t.gene || t.id) + "|" + t.strand;
    if (!by.has(k)) by.set(k, { id: [], gene: t.gene || t.id, strand: t.strand, start: t.start, end: t.end, exons: [], cds: null, biotype: t.biotype });
    const G = by.get(k);
    G.id.push(t.id);
    G.start = Math.min(G.start, t.start); G.end = Math.max(G.end, t.end);
    G.exons.push(...(t.exons || []));
    if (t.cds) G.cds = G.cds ? [Math.min(G.cds[0], t.cds[0]), Math.max(G.cds[1], t.cds[1])] : [...t.cds];
  }
  for (const G of by.values()) {
    const ex = G.exons.slice().sort((a, b) => a[0] - b[0]), m = [];
    for (const e of ex) { if (m.length && e[0] <= m[m.length - 1][1]) m[m.length - 1][1] = Math.max(m[m.length - 1][1], e[1]); else m.push([...e]); }
    G.exons = m; G.n = G.id.length; G.id = G.id.join(", ");
  }
  return [...by.values()];
}

function txTip(t, collapsed) {
  const ex = t.exons || [];
  return `${t.gene || "?"}  ${collapsed ? `(${t.n} transcript${t.n > 1 ? "s" : ""}: ${t.id})` : t.id}\n` +
    `strand ${strandSym(t.strand)} (${t.strand === "-" ? "transcribed right→left" : "transcribed left→right"}) · ${t.biotype || ""}\n` +
    `${fmtInt(t.start)}-${fmtInt(t.end)} (${fmtLen(t.end - t.start)}) · ${ex.length} exon${ex.length === 1 ? "" : "s"}` +
    (t.cds ? `\nCDS ${fmtInt(t.cds[0])}-${fmtInt(t.cds[1])}` : "\nnon-coding");
}

function txTrack(g, txs0, { x, clampX, y, start, end, W, collapse }) {
  let txs = txs0.filter((t) => t.end > start && t.start < end);
  if (collapse) txs = collapseGenes(txs);
  label(g, collapse ? "genes" : "transcripts", y + 9);
  if (!txs.length) {
    g.append(s("text", { x: GUTTER + 4, y: y + 9, class: "trk-empty" }, "no transcripts"));
    return y + 14;
  }
  const lab = (t) => (collapse ? `${t.gene}${t.n > 1 ? ` (${t.n})` : ""}` : `${t.gene} ${t.id}`);
  // reserve label width in the packing (label drawn right-aligned at transcript start, or above if no room)
  const pk = pack(txs, (t) => clampX(t.start), (t) => Math.max(clampX(t.end), clampX(t.start) + lab(t).length * 6) + 6, 0, 30);
  const rowH = 27;
  txs.forEach((t, i) => {
    const yy = y + pk.rows[i] * rowH, mid = yy + 18;
    const grp = s("g", { class: `tx tx-${t.cds ? "coding" : "nc"}`, "data-tip": txTip(t, collapse) });
    const x0 = clampX(t.start), x1 = clampX(t.end);
    grp.append(s("rect", { x: x0, y: yy, width: Math.max(1, x1 - x0), height: rowH - 2, class: "tx-hit" }));
    grp.append(s("line", { x1: x0, x2: x1, y1: mid, y2: mid, class: "tx-intron" }));
    grp.append(chevrons(x0, x1, mid, 3, t.strand, "tx-chev", 16));
    for (const [es, ee] of t.exons || []) {
      if (ee < start || es > end) continue;
      const ex0 = clampX(es), ex1 = Math.max(clampX(ee), ex0 + 1);
      grp.append(s("rect", { x: ex0, y: mid - 4, width: ex1 - ex0, height: 8, class: "tx-utr" }));
      if (t.cds) {
        const cs = Math.max(es, t.cds[0]), ce = Math.min(ee, t.cds[1]);
        if (ce > cs) {
          const c0 = clampX(cs), c1 = Math.max(clampX(ce), c0 + 1);
          grp.append(s("rect", { x: c0, y: mid - 7, width: c1 - c0, height: 14, class: "tx-cds" }));
        }
      }
    }
    const arrowTxt = t.strand === "-" ? "← " : "";
    const arrowTxtR = t.strand === "+" ? " →" : "";
    grp.append(s("text", { x: x0 + 1, y: yy + 8, class: "tx-name" }, `${arrowTxt}${lab(t)}${arrowTxtR}`));
    g.append(grp);
  });
  return y + pk.n * rowH;
}

function hitTip(d) {
  const who = d.label || d.query || "hit";
  return `${who}${d.sample ? `  ${d.sample}` : ""}${d.frag ? ` frag ${d.frag}` : ""}\n` +
    `${fmtInt(d.start)}-${fmtInt(d.end)} strand ${strandSym(d.strand)} ` +
    `(${d.strand === "-" ? "query reverse-complemented vs hs1 +" : "query same direction as hs1 +"})\n` +
    `identity ${fmtPct(d.identity)} · score ${d.score ?? "–"}` +
    (isNum(d.second_best_score) ? ` (2nd ${d.second_best_score})` : "") +
    (isNum(d.q_start) ? `\nquery ${d.q_start}-${d.q_end} of ${d.qlen ?? "?"}` : "");
}

/** legend of repeat colour keys */
export function repeatLegend(keys) {
  return h("div", { class: "legend" },
    keys.map(([k, lab]) => h("span", { class: "lg" }, h("i", { class: `sw rc-${k}` }), lab)));
}

/**
 * Schematic of an RTE (consensus coordinates) with landmarks and the aligned interval.
 * rte: {ref_start, ref_end, ref_len, strand, landmarks:[{name,start,end}], name}
 */
export function elementSchematic(rte, { width = 600, clipLabel = "clip" } = {}) {
  const W = Math.max(320, width), L = rte.ref_len || Math.max(rte.ref_end || 0, ...(rte.landmarks || []).map((l) => l.end || 0), 1);
  const ml = 30, mr = 40, pw = W - ml - mr;
  const x = (p) => ml + (p / L) * pw;
  const g = s("g");
  const major = [], minor = [];
  for (const lm of rte.landmarks || []) {
    const isMinor = /_EN|_RT|DIAGNOSTIC|SIGNAL|BOX|HEXAMER|LINKER/i.test(lm.name) && !/MONOMER/i.test(lm.name);
    (isMinor ? minor : major).push(lm);
  }
  const by = 22;
  // backbone
  g.append(s("text", { x: ml - 4, y: by + 9, class: "el-end", "text-anchor": "end" }, "5′"));
  g.append(s("text", { x: W - mr + 4, y: by + 9, class: "el-end" }, "3′"));
  g.append(s("rect", { x: x(0), y: by, width: pw, height: 12, class: "el-body", "data-tip": `${rte.name || ""} consensus 1-${L} (sense, 5′→3′)` }));
  // poly-A cap
  g.append(s("path", { d: `M${x(L)},${by + 2} h10 l6,4 l-6,4 h-10 Z`, class: "el-polya", "data-tip": "poly-A tail (not in consensus)" }));
  major.forEach((lm, i) => {
    const x0 = x(lm.start), x1 = Math.max(x(lm.end), x0 + 1);
    g.append(s("rect", { x: x0, y: by, width: x1 - x0, height: 12, class: `el-lm el-lm-${i % 4}`, "data-tip": `${lm.name} ${lm.start + 1}-${lm.end}` }));
    if (x1 - x0 > lm.name.length * 5.5 + 4) g.append(s("text", { x: (x0 + x1) / 2, y: by + 9, class: "el-lm-txt", "text-anchor": "middle" }, lm.name));
  });
  const pkm = pack(minor, (l) => x(l.start), (l) => Math.max(x(l.end), x(l.start) + 3) + l.name.length * 5.2 + 4, 0, 3);
  minor.forEach((lm, i) => {
    const yy = by + 16 + pkm.rows[i] * 11;
    const x0 = x(lm.start), x1 = Math.max(x(lm.end), x0 + 2);
    g.append(s("rect", { x: x0, y: yy, width: x1 - x0, height: 5, class: "el-minor", "data-tip": `${lm.name} ${lm.start + 1}-${lm.end}` }));
    g.append(s("text", { x: x1 + 2, y: yy + 5, class: "el-minor-txt" }, lm.name));
  });
  let yb = by + 16 + Math.max(0, pkm.n) * 11 + 4;
  // aligned interval
  if (isNum(rte.ref_start) && isNum(rte.ref_end)) {
    const x0 = x(rte.ref_start), x1 = Math.max(x(rte.ref_end), x0 + 3);
    g.append(s("rect", { x: x0, y: by - 4, width: x1 - x0, height: 20, class: "el-aln-box" }));
    const a = arrow(x0, x1, yb, 10, rte.strand === "-" ? "-" : "+", "el-aln",
      `${clipLabel} aligned to consensus ${rte.ref_start + 1}-${rte.ref_end} of ${L}\n` +
      (rte.strand === "-" ? "clip read along hs1 + runs 3′→5′ on the element (antisense)" : "clip read along hs1 + runs 5′→3′ on the element (sense)"));
    g.append(a);
    const lt = `${clipLabel}: ${rte.ref_start + 1}–${rte.ref_end}  (${rte.strand === "-" ? "← antisense" : "sense →"})`;
    const tx = Math.min(Math.max(x0, ml), W - mr - lt.length * 6);
    g.append(s("text", { x: tx, y: yb + 22, class: "el-aln-txt" }, lt));
    yb += 28;
  }
  g.append(s("text", { x: ml, y: 12, class: "el-title" }, `${rte.name || "element"} · ${L.toLocaleString("en-US")} bp consensus`));
  return s("svg", { width: W, height: yb + 4, viewBox: `0 0 ${W} ${yb + 4}`, class: "schematic" }, g);
}
