// Insert reconstruction page (somatic review tool): #/reconstruct/<id>, JSON from api/reconstruct/<id>
// (insertion_review/reconstruct.py). Everything is drawn along the reconstructed ALLELE, hs1-site-forward:
// upstream flank | insert | downstream flank. Element strand "-" = the element is antisense along hs1 +.

import { h, s, fmtInt, fmtPct, fmtNum, isNum, copyBtn, pack, tipFn } from "./util.js";
import { alignmentText } from "./views.js";

const FAMCOL = { L1: "var(--c-L1)", Alu: "var(--c-Alu)", SVA: "var(--c-SVA)" };
const famOf = (name) => (/^L1/i.test(name || "") ? "L1" : /^ALU/i.test(name || "") ? "Alu" : /^SVA/i.test(name || "") ? "SVA" : "other");
const SEGCOL = { flank: "var(--c-simple)", polyA: "#000", unmatched: "var(--bad)", genomic: "var(--c-ERV)", local: "var(--c-LTR)", gap: "var(--muted)" };
const segColor = (sg) => (sg.type === "element" ? FAMCOL[famOf(sg.element)] || "var(--c-other)" : SEGCOL[sg.type] || "var(--c-other)");
const ROLECOL = { CLIP: "var(--h-this)", DISC: "var(--h-other)", MATE: "var(--h-mate)", POLYA: "var(--ok)", SPAN: "var(--c-simple)" };
const BASECOL = { A: "#2f9e44", C: "#1c7ed6", G: "#e8890c", T: "#e03131", N: "#868e96" };
const PAIR_TXT = {
  ok: "pair consistent with the model (both reads +, span ≤ 1.2 kb)",
  too_far: "both reads on the model but the fragment would be longer than 1.2 kb",
  wrong_orientation: "a read of the pair aligns to the model on − : same-strand pair (inversion / fold-back?)",
  mate_off_model: "mate does not fit the reconstructed allele",
  anchor_off_model: "anchor read does not fit the model (beyond the 600 bp flank?)",
};
const na = (t = "n/a") => h("span", { class: "na" }, t);
const kv = (k, v) => h("div", { class: "kv" }, h("span", { class: "k" }, k), h("span", { class: "v" }, v ?? na()));

/** piecewise x scale: each flank gets a fixed share of the width, the insert the rest */
function xScale(R, W, left = 70, right = 12) {
  const n = R.model.len, [a, b] = R.model.insert;
  const pw = W - left - right;
  const ins = Math.max(1, b - a);
  const wf = Math.min(0.16 * pw, pw * 0.5 * (a / (a + ins)) + 40);
  const x = (p) => {
    if (p <= a) return left + (a ? (p / a) * wf : 0);
    if (p <= b) return left + wf + ((p - a) / ins) * (pw - 2 * wf);
    return left + pw - wf + ((p - b) / Math.max(1, n - b)) * wf;
  };
  x.inv = (px) => {
    const q = px - left;
    if (q <= wf) return (q / wf) * a;
    if (q <= pw - wf) return a + ((q - wf) / (pw - 2 * wf)) * ins;
    return b + ((q - (pw - wf)) / wf) * (n - b);
  };
  x.left = left; x.right = left + pw;
  return x;
}

const insPos = (R, p) => p - R.model.insert[0];          // 0 = first inserted base
function posTxt(R, p) {
  const [a, b] = R.model.insert;
  if (p < a) return `upstream flank −${a - p} (hs1 ${fmtInt(R.lift.end - (a - p))})`;
  if (p >= b) return `downstream flank +${p - b + 1} (hs1 ${fmtInt(R.lift.start + (p - b))})`;
  return `insert bp ${insPos(R, p) + 1}`;
}

// ------------------------------------------------------------------ page
export function reconstructPage(R, width, opts = {}) {
  if (R.error) return [h("section", { class: "card" }, h("h2", {}, "Reconstruction"), na(R.error))];
  return [
    summaryCard(R),
    h("section", { class: "card", id: "rc-structure" }, h("h2", {}, "Structure of the reconstructed allele"),
      structureLegend(), structureSvg(R, width)),
    readsCard(R, width, opts),
    basesCard(R, opts),
    segmentsCard(R),
    pairsCard(R),
    contigsCard(R),
  ];
}

function elementPill(el) {
  if (!el) return h("span", { class: "pill bad" }, "no young-element match");
  return h("span", { class: `pill cls el-${famOf(el.name)}` }, `${el.name} ${el.strand === "-" ? "(− antisense)" : "(+ sense)"}`);
}

function summaryCard(R) {
  const el = R.element, c = R.contigs || {};
  const strandHelp = !el ? null : el.strand === "-"
    ? "The element is antisense along hs1 +: the R (upstream) junction is the element's 3′ end / poly-A (seen as poly-T), the L (downstream) junction its 5′ end."
    : "The element is sense along hs1 +: the R (upstream) junction is the element's 5′ end, the L (downstream) junction its 3′ end / poly-A.";
  const ctg = (side) => {
    const x = c[side]; if (!x) return na(`no ${side} clip`);
    return h("span", {}, `${fmtInt(x.len)} bp (clip ${fmtInt(x.clip_len)}${x.trimmed ? ` − ${x.trimmed} unsupported` : ""} + ${fmtInt(x.extended)} extended by reads; ${x.reads} reads)`,
      x.closed ? h("span", { class: "pill ok" }, " reached the far flank") : null,
      ...(x.readthrough || []).map((t) => h("span", {
        class: "pill warn",
        "data-tip": t.anchored === false
          ? `no read spans the poly-${t.base} from the junction; ${t.reads} of ${t.crossing} read(s) that start inside it leave it with ` +
            `the same tail, which reaches the ${t.guide.element} 3′ end — joined inside the run, so its ${t.run} bp length is a lower bound`
          : `the reads crossing the poly-${t.base} disagree after it (sequencing after a long homopolymer is noisy): ` +
            `${t.crossing} crossing read(s) in ${t.competing + 1} tail(s); the contig continues with the tail ` +
            (t.guide ? `that matches the ${t.guide.element} consensus` : "carried by the read majority"),
      }, ` ${t.anchored === false ? "joined across" : "read through"} the poly-${t.base}: ${t.tail_len} bp from ${t.reads}/${t.crossing} reads` +
        (t.guide ? ` (${t.guide.element} ${t.guide.cons[0] + 1}-${t.guide.cons[1]}, ${Math.round(t.guide.identity * 100)}%)` : ""))));
  };
  const evIcon = { inversion: "⇄", duplication: "⧉", rearrangement: "↺", deletion: "✂", transduction: "⇢", truncation5: "◁", full5: "◀", end3: "▷",
    polyA: "A", tsd: "⊓", deletion_site: "⊔", unresolved: "?", conflict: "⚠", filler: "∗", second_element: "+", no_element: "∅" };
  const evCls = { inversion: "ev-sv", duplication: "ev-sv", rearrangement: "ev-sv", deletion: "ev-sv", transduction: "ev-td", conflict: "ev-bad",
    unresolved: "ev-warn", filler: "ev-warn", second_element: "ev-td", no_element: "ev-bad" };
  const nOk = (R.pairs || []).filter((p) => p.status === "ok").length;
  const pairsTxt = `${nOk} / ${(R.pairs || []).length} pairs consistent`;
  return h("section", { class: "card", id: "rc-summary" },
    h("h2", {}, "Insert reconstruction ", elementPill(el), " ",
      h("span", { class: "muted small" }, `${R.families?.join(" · ")} consensus library`)),
    strandHelp ? h("div", { class: "muted small" }, strandHelp) : null,
    h("div", { class: "lhead-grid" },
      kv("allele model", `${fmtInt(R.model.len)} bp = ${R.model.flank} bp flank + ${fmtInt(R.model.insert[1] - R.model.insert[0])} bp insert + ${R.model.flank} bp flank`),
      kv("R contig (5′ of allele)", ctg("R")),
      kv("L contig (3′ of allele)", ctg("L")),
      kv("insert", c.merged ? h("span", { class: "pill ok" }, `fully reconstructed — ${c.how}`)
        : h("span", { class: "pill warn", "data-tip": "the middle is consensus-inferred (hatched) or an N gap" }, "not closed: middle inferred")),
      kv("reads / pairs", `${(R.reads || []).filter((r) => r.place).length} / ${(R.reads || []).length} reads placed · ${pairsTxt}`),
      c.polished || R.model.polished ? kv("polished", [c.polished ? `${c.polished} contig bases corrected by the read majority` : null,
        R.model.polished ? `${R.model.polished} consensus-inferred bases replaced by read bases` : null].filter(Boolean).join(" · ")) : null,
      kv("timing", `${R.timings?.total_ms ?? "?"} ms${R.timings?.cached ? " (cached)" : ""}`)),
    h("ul", { class: "rc-events" }, (R.events || []).map((e) =>
      h("li", { class: evCls[e.type] || "" }, h("span", { class: "ev-ic" }, evIcon[e.type] || "•"), e.text))),
    (R.diagnostics || []).length ? h("div", { class: "small" }, h("b", {}, "diagnostic sites: "),
      R.diagnostics.map((d) => h("span", { class: `pill ${d.base === d.cons ? "" : "warn"}`, "data-tip": d.note },
        `${R.element.name} ${d.site}: ${d.base}${d.observed ? "" : " (consensus — not read-supported)"}`))) : null,
    altTable(R));
}

function altTable(R) {
  const alts = R.alternatives || [];
  if (!alts.length) return null;
  return h("details", { class: "small" }, h("summary", {}, "element choice (chain score per consensus)"),
    h("table", { class: "tbl small" }, h("tr", {}, h("th", {}, "consensus"), h("th", {}, "chain score"), h("th", {}, "aligned bp")),
      alts.map((a, i) => h("tr", { class: i === 0 ? "sel" : "" }, h("td", {}, a.name), h("td", {}, a.score), h("td", {}, a.aligned)))),
    (R.secondary_elements || []).length ? h("div", {}, "second element(s) in unexplained pieces: ", R.secondary_elements.join(", ")) : null);
}

function structureLegend() {
  const it = (col, t, extra = {}) => h("span", { class: "lg" }, h("span", { class: "sw", style: { background: col, ...extra } }), t);
  return h("div", { class: "legend small" },
    it("var(--c-simple)", "hs1 flank"), it("var(--c-L1)", "L1"), it("var(--c-Alu)", "Alu"), it("var(--c-SVA)", "SVA"),
    it("repeating-linear-gradient(45deg, var(--c-L1) 0 3px, transparent 3px 6px)", "consensus-inferred (not observed)"),
    it("#000", "poly-A/T"), it("var(--bad)", "unmatched"), it("var(--c-ERV)", "genome elsewhere"), it("var(--c-LTR)", "near the site"),
    h("span", { class: "muted" }, " · chevrons = element 5′→3′ (poly-A →, poly-T ←) · crossed ribbons = antisense"));
}

// ------------------------------------------------------------------ structure svg
function structureSvg(R, W) {
  const x = xScale(R, W);
  const segs = R.segments || [];
  const el = R.element;
  const yS = 26, hS = 18, yC = 118, hC = 12;
  const svg = s("svg", { width: W, height: el ? 182 : 70, class: "rc-svg" });
  const defs = s("defs");
  for (const [fam, col] of Object.entries(FAMCOL)) {
    defs.append(s("pattern", { id: `hatch-${fam}`, width: 6, height: 6, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" },
      s("rect", { width: 3, height: 6, fill: col })));
  }
  svg.append(defs);
  modelRuler(svg, R, x, 12);
  svg.append(s("text", { x: 4, y: yS + 13, class: "rc-lab" }, "allele"));
  // TSD marks
  const tsd = R.model.tsd || {};
  if (tsd.kind === "TSD" && tsd.up) {
    for (const [a, b] of [tsd.up, tsd.down]) svg.append(s("rect", { x: x(a), y: yS - 4, width: Math.max(2, x(b) - x(a)), height: hS + 8, class: "rc-tsd", "data-tip": `TSD ${tsd.len} bp` }));
  }
  for (const sg of segs) {
    const x0 = x(sg.start), x1 = Math.max(x(sg.end), x0 + 1.5);
    const fam = famOf(sg.element);
    const inferred = sg.type === "element" && sg.observed === false;
    const fill = inferred ? `url(#hatch-${FAMCOL[fam] ? fam : "L1"})` : sg.type === "gap" ? "none" : segColor(sg);
    const r = s("rect", { x: x0, y: yS, width: x1 - x0, height: hS, fill, class: `rc-seg rc-${sg.type}${inferred ? " inferred" : ""}` });
    tipFn(r, () => segTip(R, sg));
    svg.append(r);
    if (sg.type === "element" && x1 - x0 > 14) chevrons(svg, x0, x1, yS + hS / 2, sg.strand);
    // poly-A/T: the run IS the element's 3' end, so its base gives the direction (A = sense →, T = antisense ←)
    if (sg.type === "polyA" && x1 - x0 >= 5) chevrons(svg, x0, x1, yS + hS / 2, sg.base === "T" ? "-" : "+");
    if (sg.type === "gap") svg.append(s("text", { x: (x0 + x1) / 2, y: yS + 13, "text-anchor": "middle", class: "rc-lab" }, "?"));
  }
  if (!el) return svg;
  // consensus axis
  const cx = (c) => x.left + (c / el.len) * (x.right - x.left);
  svg.append(s("text", { x: 4, y: yC + 10, class: "rc-lab" }, el.name));
  svg.append(s("rect", { x: cx(0), y: yC, width: cx(el.len) - cx(0), height: hC, class: "el-body", "data-tip": `${el.name} consensus 1-${el.len}, sense 5′→3′` }));
  svg.append(s("text", { x: cx(0) - 2, y: yC - 3, class: "rc-lab" }, "5′"));
  svg.append(s("text", { x: cx(el.len) - 10, y: yC - 3, class: "rc-lab" }, "3′"));
  const major = (el.landmarks || []).filter((l) => !/_EN|_RT|DIAGNOSTIC|SIGNAL|BOX|LINKER/i.test(l.name) || /MONOMER/i.test(l.name));
  major.forEach((lm, i) => {
    const x0 = cx(lm.start), x1 = Math.max(cx(lm.end), x0 + 1);
    svg.append(s("rect", { x: x0, y: yC, width: x1 - x0, height: hC, class: `el-lm el-lm-${i % 4}`, "data-tip": `${lm.name} ${lm.start + 1}-${lm.end}` }));
    if (x1 - x0 > lm.name.length * 5.5 + 4) svg.append(s("text", { x: (x0 + x1) / 2, y: yC + 9, class: "el-lm-txt", "text-anchor": "middle" }, lm.name));
  });
  const ticks = el.len > 2000 ? 1000 : el.len > 500 ? 250 : 50;
  for (let t = 0; t <= el.len; t += ticks) {
    svg.append(s("line", { x1: cx(t), x2: cx(t), y1: yC + hC, y2: yC + hC + 4, class: "rc-tick" }));
    svg.append(s("text", { x: cx(t), y: yC + hC + 14, "text-anchor": "middle", class: "rc-tick-txt" }, fmtInt(t)));
  }
  // ribbons: allele segment -> consensus interval (crossed for antisense)
  const y0 = yS + hS, y1 = yC;
  for (const sg of segs) {
    if (sg.type !== "element" || sg.secondary) continue;
    const a0 = x(sg.start), a1 = x(sg.end), c0 = cx(sg.cons_start), c1 = cx(sg.cons_end);
    const pts = sg.strand === "-" ? [[a0, y0], [a1, y0], [c0, y1], [c1, y1]] : [[a0, y0], [a1, y0], [c1, y1], [c0, y1]];
    const p = s("polygon", { points: pts.map((q) => q.join(",")).join(" "), class: `rc-ribbon ${sg.observed === false ? "inferred" : ""} ${sg.strand === "-" ? "anti" : ""}`,
      fill: segColor(sg) });
    tipFn(p, () => segTip(R, sg));
    svg.append(p);
  }
  // deletion / duplication marks on the consensus
  for (const e of R.events || []) {
    if (!e.cons || !["deletion", "duplication", "inversion", "rearrangement"].includes(e.type)) continue;
    const x0 = cx(e.cons[0]), x1 = Math.max(cx(e.cons[1]), x0 + 2);
    svg.append(s("rect", { x: x0, y: yC + hC + 18, width: x1 - x0, height: 5, class: `rc-ev rc-ev-${e.type}`, "data-tip": e.text }));
  }
  return svg;
}

function chevrons(svg, x0, x1, y, strand) {
  const step = 14, r = 3.5;
  const first = x1 - x0 < step ? (x0 + x1) / 2 : x0 + step / 2;    // a short segment still gets one, centred
  for (let p = first; p < x1 - 1.5; p += step) {
    const d = strand === "-" ? `M${p + r / 2},${y - r} L${p - r / 2},${y} L${p + r / 2},${y + r}` : `M${p - r / 2},${y - r} L${p + r / 2},${y} L${p - r / 2},${y + r}`;
    svg.append(s("path", { d, class: "rc-chev" }));
  }
}

function modelRuler(svg, R, x, y) {
  const [a, b] = R.model.insert, ins = b - a;
  svg.append(s("line", { x1: x(a), x2: x(a), y1: y - 6, y2: y + 160, class: "rc-junc" }));
  svg.append(s("line", { x1: x(b), x2: x(b), y1: y - 6, y2: y + 160, class: "rc-junc" }));
  svg.append(s("text", { x: x(a) - 3, y, "text-anchor": "end", class: "rc-tick-txt" }, "R junction"));
  svg.append(s("text", { x: x(b) + 3, y, class: "rc-tick-txt" }, "L junction"));
  const step = ins > 3000 ? 1000 : ins > 1200 ? 500 : ins > 400 ? 100 : 50;
  for (let t = step; t < ins; t += step) {
    if (x(a + t) - x(a) < 50 || x(b) - x(a + t) < 30) continue;
    svg.append(s("text", { x: x(a + t), y, "text-anchor": "middle", class: "rc-tick-txt" }, fmtInt(t)));
  }
}

function segTip(R, sg) {
  const len = sg.end - sg.start;
  const where = `allele ${sg.start}-${sg.end} (${len} bp; ${posTxt(R, sg.start)} → ${posTxt(R, sg.end - 1)})`;
  if (sg.type === "flank") return `${sg.label}\n${where}`;
  if (sg.type === "element") {
    return `${sg.element} ${sg.cons_start + 1}-${sg.cons_end} (${sg.strand === "-" ? "antisense ←" : "sense →"})` +
      `${sg.observed === false ? "\nINFERRED from the consensus — not covered by the junction contigs" : ""}` +
      `${sg.secondary ? "\nsecond element (best other consensus for a piece the main element does not explain)" : ""}` +
      `\nidentity ${isNum(sg.identity) ? fmtPct(sg.identity) : "?"} · ${sg.mismatches ?? "?"} mismatches · ${sg.gaps ?? "?"} gap columns\n${where}`;
  }
  if (sg.type === "polyA") return `${sg.label}\n${where}`;
  if (sg.type === "local") return `matches hs1 ${sg.hs1[0]}:${fmtInt(sg.hs1[1])}-${fmtInt(sg.hs1[2])} (${sg.strand}), ${sg.dist >= 0 ? "+" : ""}${fmtInt(sg.dist)} bp from the site, ${fmtPct(sg.identity)}\n${where}`;
  if (sg.type === "genomic") {
    const g = sg.genome_map;
    return `maps ${g.status} to ${g.contig}:${fmtInt(g.start)}-${fmtInt(g.end)} (${g.strand}) MAPQ ${g.mapq}\n${where}`;
  }
  if (sg.type === "gap") return `${sg.label}\n${where}`;
  return `unmatched: no consensus / genome placement${sg.genome_map ? ` (genome: ${sg.genome_map.status})` : ""}\n${sg.seq || ""}\n${where}`;
}

// ------------------------------------------------------------------ reads
function readsCard(R, W, opts) {
  const x = xScale(R, W);
  const reads = R.reads || [];
  const byI = new Map(reads.map((r) => [r.i, r]));
  const placedPair = new Set();
  const units = [];
  for (const p of R.pairs || []) {
    const a = byI.get(p.anchor), m = byI.get(p.mate);
    if (a?.place && m?.place) {
      units.push({ kind: "pair", p, reads: [a, m], start: Math.min(ext(a)[0], ext(m)[0]), end: Math.max(ext(a)[1], ext(m)[1]) });
      placedPair.add(a.i); placedPair.add(m.i);
    }
  }
  for (const r of reads) if (r.place && !placedPair.has(r.i)) units.push({ kind: "single", reads: [r], start: ext(r)[0], end: ext(r)[1] });
  units.sort((u, v) => u.start - v.start);
  const pk = pack(units, (u) => x(u.start), (u) => x(u.end), 3, 400);
  const RH = 7, top = 74;
  const H = top + pk.n * RH + 8;
  const svg = s("svg", { width: W, height: H, class: "rc-svg rc-reads" });
  modelRuler(svg, R, x, 12);
  // segments (thin) + coverage
  for (const sg of R.segments || []) {
    const x0 = x(sg.start), x1 = Math.max(x(sg.end), x0 + 1);
    svg.append(s("rect", { x: x0, y: 20, width: x1 - x0, height: 5, fill: sg.type === "element" && sg.observed === false ? `url(#hatch-${famOf(sg.element)})` : segColor(sg), opacity: 0.85 }));
  }
  const cov = R.coverage || [], mx = Math.max(1, ...cov);
  const pts = [];
  const step = Math.max(1, Math.floor(cov.length / (W * 1.5)));
  for (let i = 0; i < cov.length; i += step) pts.push(`${x(i)},${66 - (cov[i] / mx) * 34}`);
  if (pts.length) svg.append(s("polyline", { points: `${x(0)},66 ${pts.join(" ")} ${x(cov.length)},66`, class: "rc-cov" }));
  svg.append(s("text", { x: 4, y: 40, class: "rc-lab" }, `cov ≤${mx}`));
  for (const d of R.disagree || []) {
    svg.append(s("line", { x1: x(d.pos), x2: x(d.pos), y1: 30, y2: 68, class: "rc-dis", "data-tip": `allele ${d.pos} (${posTxt(R, d.pos)}): model ${d.model}, reads ${Object.entries(d.alt).map(([b, n]) => `${b}×${n}`).join(" ")} of ${d.cov}` }));
  }
  const g = s("g", {});
  units.forEach((u, k) => {
    const y = top + pk.rows[k] * RH;
    if (u.kind === "pair") {
      const [a, m] = u.reads;
      const [l, r] = a.place.start <= m.place.start ? [a, m] : [m, a];
      if (x(r.place.start) > x(l.place.end)) {
        g.append(s("line", { x1: x(l.place.end), x2: x(r.place.start), y1: y + 2.5, y2: y + 2.5, class: `rc-pairline st-${u.p.status}`,
          "data-tip": `${u.p.kind} pair ${u.p.sample} · ${u.p.status}${u.p.span ? ` · span ${u.p.span} bp` : ""}\n${PAIR_TXT[u.p.status] || ""}` }));
      }
    }
    for (const rd of u.reads) drawRead(g, R, x, rd, y, opts, u.kind === "pair" ? u.p : null);
  });
  svg.append(g);
  const detail = h("div", { class: "rc-readdetail", id: "rc-readdetail" }, h("span", { class: "muted small" }, "click a read for its alignment to the reconstructed allele"));
  opts.showRead = (rd) => detail.replaceChildren(readDetail(R, rd));
  const unplaced = reads.filter((r) => !r.place);
  return h("section", { class: "card", id: "rc-reads" },
    h("h2", {}, `Reads on the reconstructed allele (${reads.length - unplaced.length} placed${unplaced.length ? `, ${unplaced.length} not placed` : ""})`),
    h("div", { class: "legend small" },
      ...Object.entries({ CLIP: "junction (clip) read", DISC: "discordant anchor", MATE: "mate", POLYA: "poly-A read" }).map(([k, t]) =>
        h("span", { class: "lg" }, h("span", { class: "sw", style: { background: ROLECOL[k] } }), t)),
      h("span", { class: "lg" }, h("span", { class: "sw", style: { background: "var(--bad)" } }), "mismatch base (colour = read base A/C/G/T)"),
      h("span", { class: "lg" }, h("span", { class: "sw sw-unal" }), "unaligned read part (entire mismatch)"),
      h("span", { class: "lg" }, h("span", { class: "sw sw-minus" }), "read on − (wrong orientation)"),
      h("span", { class: "muted" }, " · line between mates: grey = consistent pair, red = not")),
    h("div", { class: "rc-readscroll" }, svg), detail);
}

function ext(r) {
  const p = r.place, [ul, ur] = unal(r);
  return [p.start - ul, p.end + ur];
}
function unal(r) {
  const p = r.place;
  return p.strand === "-" ? [r.len - p.q_end, p.q_start] : [p.q_start, r.len - p.q_end];
}

function drawRead(g, R, x, rd, y, opts, pair) {
  const p = rd.place, [ul, ur] = unal(rd);
  const x0 = x(p.start), x1 = Math.max(x(p.end), x0 + 1);
  if (ul) g.append(s("rect", { x: x(p.start - ul), y, width: Math.max(1, x0 - x(p.start - ul)), height: 5, class: "rc-unal" }));
  if (ur) g.append(s("rect", { x: x1, y, width: Math.max(1, x(p.end + ur) - x1), height: 5, class: "rc-unal" }));
  const bar = s("rect", { x: x0, y, width: x1 - x0, height: 5, fill: ROLECOL[rd.role] || "var(--c-other)", class: `rc-read ${p.strand === "-" ? "minus" : ""}` });
  tipFn(bar, () => readTip(R, rd, pair));
  bar.addEventListener("click", () => opts.showRead && opts.showRead(rd));
  g.append(bar);
  const bw = Math.max(1.2, x(p.start + 1) - x(p.start));
  for (const [pos, op, b] of p.ops) {
    if (op === "X") g.append(s("rect", { x: x(pos), y: y - 0.5, width: bw, height: 6, fill: BASECOL[b] || "var(--bad)", class: "rc-x" }));
    else if (op === "I") g.append(s("rect", { x: x(pos) - 0.6, y: y - 1, width: 1.6, height: 7, class: "rc-ins" }));
    else g.append(s("rect", { x: x(pos), y: y + 2, width: Math.max(1, x(pos + b.length) - x(pos)), height: 1.4, class: "rc-del" }));
  }
  if (p.split) {
    const sp = p.split, s0 = x(sp.start), s1 = Math.max(x(sp.end), s0 + 1);
    const sb = s("rect", { x: s0, y, width: s1 - s0, height: 5, fill: ROLECOL[rd.role], class: `rc-read split ${sp.strand === "-" ? "minus" : ""}`,
      "data-tip": `split part of ${rd.role} read ${rd.sample}: read ${sp.q_start}-${sp.q_end} → allele ${sp.start}-${sp.end} (${sp.strand}), ${fmtPct(sp.identity)}` });
    g.append(sb);
    g.append(s("line", { x1: (x0 + x1) / 2, x2: (s0 + s1) / 2, y1: y + 2.5, y2: y + 2.5, class: "rc-splitline" }));
  }
}

function readTip(R, rd, pair) {
  const p = rd.place;
  const [ul, ur] = unal(rd);
  const nx = p.ops.filter((o) => o[1] === "X").length, ni = p.ops.filter((o) => o[1] === "I").length, nd = p.ops.filter((o) => o[1] === "D").length;
  return `${rd.role} · ${rd.side} side · ${rd.sample} · r${rd.r12} · ${rd.len} bp\n` +
    `allele ${p.start}-${p.end} (${posTxt(R, p.start)} → ${posTxt(R, p.end - 1)}) on ${p.strand}\n` +
    `identity ${fmtPct(p.identity)} · ${nx} mismatches · ${ni} insertions · ${nd} deletions` +
    (ul || ur ? ` · unaligned ${ul} bp left / ${ur} bp right` : "") +
    (pair ? `\npair: ${pair.status}${pair.span ? `, span ${pair.span} bp` : ""}` : "") + "\n(click: alignment)";
}

function readDetail(R, rd) {
  const p = rd.place;
  if (!p) return na("not placed on the model");
  const [ul, ur] = unal(rd);
  return h("div", {},
    h("div", { class: "small" }, h("b", {}, `${rd.role} ${rd.sample} r${rd.r12} (${rd.side} side)`), ` → allele ${p.start}-${p.end} on ${p.strand}, identity ${fmtPct(p.identity)}`,
      ul || ur ? h("span", { class: "warn-txt" }, ` · unaligned ${ul} bp left / ${ur} bp right`) : null, " ", copyBtn(rd.seq, "copy read")),
    alignmentText(p.aln, { qName: "read", rName: "allele", rStart: p.start, qStart: p.q_start, qEnd: p.q_end, qStrand: p.strand, width: 100 }),
    p.split ? h("div", { class: "small" }, `split part: read ${p.split.q_start}-${p.split.q_end} → allele ${p.split.start}-${p.split.end} (${p.split.strand}), ${fmtPct(p.split.identity)}`) : null);
}

// ------------------------------------------------------------------ base-level view
function basesCard(R, opts) {
  const m = R.model.seq, n = m.length, [a, b] = R.model.insert;
  const showFlank = opts.flankBases ?? 40;
  const lo = Math.max(0, a - showFlank), hi = Math.min(n, b + showFlank);
  // per-position: segment, consensus base
  const segAt = new Array(n).fill(null), cons = new Array(n).fill(""), missing = new Map();
  for (const sg of R.segments || []) {
    for (let i = sg.start; i < sg.end; i++) if (!segAt[i] || sg.type === "element") segAt[i] = sg;
    if (sg.cons_track) for (let i = 0; i < sg.cons_track.length; i++) cons[sg.start + i] = sg.cons_track[i];
    for (const [k, v] of Object.entries(sg.cons_missing || {})) missing.set(+k, v);
  }
  const dis = new Map((R.disagree || []).map((d) => [d.pos, d]));
  const prov = new Array(n).fill("");
  for (const [s0, e0, k] of R.model.prov) for (let i = s0; i < e0; i++) prov[i] = k;
  const W = 100;
  const pre = h("pre", { class: "rc-bases" });
  let nmm = 0;
  for (let s0 = lo; s0 < hi; s0 += W) {
    const e0 = Math.min(hi, s0 + W);
    const lab = s0 < a ? `−${a - s0}` : s0 >= b ? `+${s0 - b + 1}` : String(s0 - a + 1);
    const row1 = [h("span", { class: "rc-pos" }, lab.padStart(6) + " ")], row2 = [h("span", { class: "rc-pos" }, "cons".padStart(6) + " ")], row3 = [h("span", { class: "rc-pos" }, "reads".padStart(6) + " ")];
    for (let i = s0; i < e0; i++) {
      const sg = segAt[i], c = cons[i], base = m[i];
      const mm = c && c !== "-" && c !== base.toUpperCase();
      if (mm) nmm++;
      const cls = ["b", `p-${prov[i]}`, sg ? `t-${sg.type}` : "", sg?.type === "element" ? `f-${famOf(sg.element)}` : "", mm ? "mm" : "", dis.has(i) ? "dis" : "", missing.has(i) ? "miss" : ""].filter(Boolean).join(" ");
      row1.push(h("span", { class: cls, dataset: { p: i } }, base));
      row2.push(h("span", { class: mm ? "cmm" : c === "-" ? "cins" : "", dataset: { p: i } }, !c ? " " : c === "-" ? "^" : mm ? c : "·"));
      row3.push(h("span", { class: dis.has(i) ? "rdis" : "", dataset: { p: i } }, dis.has(i) ? "*" : " "));
    }
    pre.append(...row1, "\n", ...row2, "\n", ...row3, "\n\n");
  }
  tipFn(pre, (e) => {
    const p = e.target?.dataset?.p; if (p == null) return null;
    const i = +p, sg = segAt[i], d = dis.get(i), c = cons[i];
    return `${posTxt(R, i)} · allele ${i} · ${m[i]}` +
      (prov[i] === "inferred" ? (m[i] === m[i].toUpperCase() ? " (inferred region, base from the reads)" : " (consensus-inferred, no read)") : "") +
      (sg ? `\n${sg.type === "element" ? `${sg.element} ${sg.strand}` : sg.type}` : "") +
      (c && c !== "-" ? `\nconsensus: ${c}${c !== m[i].toUpperCase() ? "  ← MISMATCH" : ""}` : c === "-" ? "\nbase not in the consensus (insertion)" : "") +
      (missing.has(i) ? `\nconsensus bases missing here: ${missing.get(i)}` : "") +
      (d ? `\nreads disagree: ${Object.entries(d.alt).map(([bb, k]) => `${bb}×${k}`).join(" ")} of ${d.cov}` : "");
  });
  return h("section", { class: "card", id: "rc-bases" },
    h("h2", {}, "Reconstructed sequence, base by base ", h("span", { class: "muted small" }, `insert ± ${showFlank} bp · ${nmm} mismatches vs the consensus · ${(R.disagree || []).length} read-disagreement columns`), " ",
      copyBtn(() => `>${R.id}_reconstructed_allele\n${m}`, "copy allele FASTA"), " ",
      copyBtn(() => `>${R.id}_insert\n${m.slice(a, b)}`, "copy insert")),
    h("div", { class: "legend small" },
      h("span", { class: "lg" }, h("span", { class: "b mm demo" }, "G"), "base ≠ consensus (cons row shows the consensus base)"),
      h("span", { class: "lg" }, h("span", { class: "b p-inferred demo" }, "acg"), "lower case = consensus-inferred, no read"),
      h("span", { class: "lg" }, h("span", { class: "cins demo" }, "^"), "base absent from the consensus"),
      h("span", { class: "lg" }, h("span", { class: "b miss demo" }, "T"), "consensus bases missing next to it"),
      h("span", { class: "lg" }, h("span", { class: "rdis demo" }, "*"), "≥30% of the reads disagree")),
    h("div", { class: "rc-basescroll" }, pre));
}

// ------------------------------------------------------------------ tables
function segmentsCard(R) {
  const rows = (R.segments || []).filter((sg) => sg.type !== "flank");
  return h("section", { class: "card", id: "rc-segments" }, h("h2", {}, "Segments of the insert"),
    h("table", { class: "tbl small rc-segt" },
      h("tr", {}, ["", "insert bp", "len", "type", "element / placement", "strand", "identity", "mm / gaps", ""].map((t) => h("th", {}, t))),
      rows.map((sg) => {
        const desc = sg.type === "element" ? `${sg.element} ${sg.cons_start + 1}-${sg.cons_end}${sg.observed === false ? " (inferred)" : ""}${sg.secondary ? " (2nd element)" : ""}`
          : sg.type === "genomic" ? `${sg.genome_map.contig}:${fmtInt(sg.genome_map.start)}-${fmtInt(sg.genome_map.end)} ${sg.genome_map.status} MAPQ ${sg.genome_map.mapq}`
          : sg.type === "local" ? `hs1 ${sg.hs1[0]}:${fmtInt(sg.hs1[1])}-${fmtInt(sg.hs1[2])} (${sg.dist >= 0 ? "+" : ""}${fmtInt(sg.dist)} bp from site)`
          : sg.type === "unmatched" ? h("span", { class: "mono small wrap" }, sg.seq || "") : sg.label || "";
        const aln = sg.aln ? h("details", {}, h("summary", {}, "alignment"),
          h("div", { class: "muted small" }, sg.type === "element" ? `element-sense orientation (${sg.strand === "-" ? "insert reverse-complemented" : "as on the allele"}); r = ${sg.element} consensus` : "r = hs1"),
          alignmentText(sg.aln, { qName: "ins", rName: sg.type === "element" ? "cons" : "hs1", rStart: sg.type === "element" ? sg.cons_start : sg.hs1?.[1], qStart: 0, width: 100 })) : null;
        return h("tr", {},
          h("td", {}, h("span", { class: "sw", style: { background: segColor(sg) } })),
          h("td", { class: "mono" }, `${insPos(R, sg.start) + 1}-${insPos(R, sg.end)}`),
          h("td", {}, sg.end - sg.start),
          h("td", {}, sg.type === "element" && sg.observed === false ? "element (inferred)" : sg.type),
          h("td", {}, desc),
          h("td", {}, sg.strand ? (sg.strand === "-" ? "− ←" : "+ →") : ""),
          h("td", {}, isNum(sg.identity) ? fmtPct(sg.identity) : ""),
          h("td", {}, sg.type === "element" ? `${sg.mismatches ?? "?"} / ${sg.gaps ?? "?"}` : ""),
          h("td", {}, aln));
      })));
}

function pairsCard(R) {
  const byI = new Map((R.reads || []).map((r) => [r.i, r]));
  const pairs = R.pairs || [];
  const cnt = {};
  for (const p of pairs) cnt[p.status] = (cnt[p.status] || 0) + 1;
  const where = (r) => (r?.place ? `${posTxt(R, r.place.start)} (${r.place.strand}, ${fmtPct(r.place.identity)})` : na("not placed"));
  const order = { mate_off_model: 0, wrong_orientation: 1, too_far: 2, anchor_off_model: 3, ok: 4 };
  const sorted = [...pairs].sort((a, b) => (order[a.status] ?? 9) - (order[b.status] ?? 9));
  return h("section", { class: "card", id: "rc-pairs" },
    h("h2", {}, "Mate matching ", h("span", { class: "muted small" }, Object.entries(cnt).map(([k, v]) => `${k} ${v}`).join(" · "))),
    h("div", { class: "muted small" }, "Every read is allele-forward, so a consistent pair has both reads on + within ~1.2 kb. Mates that do not fit the model are placed on the consensus and genome-wide (hs1 minimap2)."),
    h("table", { class: "tbl small rc-pairt" },
      h("tr", {}, ["status", "kind", "side", "sample", "anchor", "mate", "span", "mate elsewhere"].map((t) => h("th", {}, t))),
      sorted.map((p) => {
        const a = byI.get(p.anchor), m = byI.get(p.mate);
        const mc = p.mate_cons, mg = p.mate_genome;
        const elsewhere = [mc ? `${mc.element} ${mc.start + 1}-${mc.end} (${mc.strand}, ${fmtPct(mc.identity)})` : null,
          mg && mg.contig ? `${mg.status} ${mg.contig}:${fmtInt(mg.start)}-${fmtInt(mg.end)} (${mg.strand}) MAPQ ${mg.mapq}${mg.at_site ? " at site" : ""}` : mg ? `genome: ${mg.status}` : null].filter(Boolean).join(" · ");
        return h("tr", { class: `st-${p.status}` },
          h("td", {}, h("span", { class: `pill ${p.status === "ok" ? "ok" : p.status === "too_far" ? "warn" : "bad"}`, "data-tip": PAIR_TXT[p.status] || "" }, p.status.replace(/_/g, " "))),
          h("td", {}, p.kind), h("td", {}, p.side), h("td", { class: "mono small" }, p.sample),
          h("td", { class: "small" }, where(a)), h("td", { class: "small" }, where(m)),
          h("td", {}, p.span ?? ""), h("td", { class: "small" }, elsewhere || ""));
      })));
}

function contigsCard(R) {
  const c = R.contigs || {};
  const row = (k, sq) => sq ? h("div", {}, h("b", {}, k), ` ${sq.length} bp `, copyBtn(sq), h("div", { class: "mono small wrap" }, sq)) : null;
  return h("section", { class: "card", id: "rc-contigs" }, h("h2", {}, "Junction contigs (allele orientation)"),
    row("R contig insert (from the upstream junction):", c.r_insert), row("L contig insert (up to the downstream junction):", c.l_insert),
    c.conflict ? h("div", { class: "warn-txt" }, c.conflict) : null);
}
