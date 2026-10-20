// Section renderers for one locus page. Every function tolerates null / missing fields.

import {
  h, fmtInt, fmtPct, fmtNum, fmtSpan, fmtLen, plainSpan, strandArrow, strandSym, isNum, copyBtn,
  repeatKey, elementKey, pack, tipFn, REPEAT_KEYS,
} from "./util.js";
import { genomeTracks, repeatLegend, elementSchematic } from "./tracks.js";

const na = (txt = "n/a") => h("span", { class: "na" }, txt);
const kv = (k, v, cls) => h("div", { class: "kv " + (cls || "") }, h("span", { class: "k" }, k), h("span", { class: "v" }, v ?? na()));
const sideName = (side) => (side === "R" ? "R · 5′ junction" : side === "L" ? "L · 3′ junction" : side || "?");

export function section(id, title, ...body) {
  return h("section", { class: "card", id }, h("h2", {}, title), ...body);
}

// ------------------------------------------------------------------ header
export function header(L, meta) {
  const d = L.discovery || {}, lift = L.lift, a = L.annotation || {}, gt = L.genotype || {};
  const so = L.somatic || null;      // row of <P>.somatic.xlsx
  const cls = a.class || so?.element_class || "?";
  const ov = L.annotation_override?.class || "";      // reviewer annotation override (reviews sqlite)
  const call = a.tprt_call || so?.tprt_call || null;
  const liftTxt = !lift ? na("no hs1 lift")
    : h("span", {},
      fmtSpan(lift.contig, lift.start, lift.end), " ",
      h("span", { class: "strand", "data-tip": lift.strand === "-" ? "chain maps to hs1 − strand; views are drawn on hs1 + (sequences reverse-complemented)" : "chain maps to hs1 +" }, `(${strandSym(lift.strand)})`),
      lift.ok === false ? h("span", { class: "pill warn", "data-tip": lift.note || "" }, "lift not ok") : null,
      lift.note ? h("span", { class: "muted small" }, " ", lift.note) : null);
  const gap = d.gap;
  const kindTxt = d.kind === "TSD" ? `TSD ${gap} bp` : d.kind === "DELETION" ? `target-site deletion ${Math.abs(gap)} bp` : d.kind === "BLUNT" ? "blunt" : d.kind === "ONE_SIDED" ? `one-sided (${d.one_sided_token || "?"})` : d.kind || "?";
  return h("div", { class: "lhead" },
    h("div", { class: "lhead-row1" },
      h("h1", {}, L.id || "?", " ", copyBtn(L.id || "")),
      h("span", { class: "muted" }, `${L.patient || meta?.patient || ""}`),
      isNum(L.index) && isNum(L.total) ? h("span", { class: "muted" }, `#${fmtInt(L.index + 1)} / ${fmtInt(L.total)}`) : null,
      ov ? h("span", { class: `pill cls el-${elementKey(ov)} override`, "data-tip": `reviewer class (pipeline: ${cls})` }, "✎ ", ov) : null,
      ov ? h("span", { class: "orig-cls", "data-tip": "pipeline class (read-only)" }, cls)
        : h("span", { class: `pill cls el-${elementKey(cls)}` }, cls),
      call ? h("span", { class: `pill call call-${call}` }, call, isNum(+a.tprt_score) && a.tprt_score !== "" ? ` ${fmtNum(+a.tprt_score, 1)}` : "") : null,
      h("span", { class: "pill kind" }, kindTxt),
      so ? h("span", { class: `pill tier tier-${so.tier}`, "data-tip": so.tier_note || "row of the somatic xlsx" }, `somatic tier ${so.tier}`, so.tier_note ? ` · ${so.tier_note}` : "") : null,
    ),
    h("div", { class: "lhead-grid" },
      kv(`discovery (${d.assembly || "?"})`, d.contig ? h("span", {}, fmtSpan(d.contig, d.start, d.end), " ", copyBtn(plainSpan(d.contig, d.start, d.end))) : null),
      kv("hs1 lift", liftTxt),
      kv("conclusion", (a.conclusion || so?.conclusion) ? h("span", { class: "concl" }, a.conclusion || so.conclusion) : null, "wide"),
      so ? kv("somatic call", `${so.joint_class || "?"} · ${so.joint_best || "?"} · ${so.n_carriers ?? "?"} carrier(s)` +
        (so.treefit_v2_label ? ` · tree_fit ${so.treefit_v2_label}` : "") +
        (so.carrier_vaf_mean != null ? ` · carrier VAF ${fmtNum(+so.carrier_vaf_mean, 2)}` : ""), "wide") : null,
      kv("carriers", isNum(gt.n_carriers) ? `${gt.n_carriers}${isNum(gt.n_colonies) ? " / " + gt.n_colonies : ""} colonies` : null),
      kv("joint best", gt.joint_best || a.joint_best || null),
      gt.carriers && gt.carriers.length ? h("details", { class: "carriers wide" },
        h("summary", {}, `carrier colonies (${gt.carriers.length})`),
        h("div", { class: "mono small" }, gt.carriers.join("  ")), copyBtn(gt.carriers.join("\n"))) : null,
    ));
}

// ------------------------------------------------------------------ 400 bp site view
export function site400(L) {
  const v = L.view400;
  if (!v || !v.seq) return section("site", "Insertion site (400 bp)", na("no site sequence (lift failed?)"));
  const ROW = 100, seq = v.seq, n = seq.length;
  const RBAR_FILL = 12.5 / 10;  // .s-box font-size / .rbar label font-size (style.css)
  const hl = v.highlights || [];
  const junc = v.junctions || [];
  const cls = new Array(n).fill("");
  for (const x of hl) {
    for (let p = x.start; p < x.end; p++) { const i = p - v.start; if (i >= 0 && i < n) cls[i] = x.type === "DELETION" ? "del" : x.type === "TSD" ? "tsd" : cls[i]; }
  }
  // breakpoints: junction positions + highlight edges
  const bps = [];
  for (const j of junc) {
    if (j.side === "R" && isNum(j.flank_end)) bps.push({ pos: j.flank_end, side: "R", text: j.insert_head });
    if (j.side === "L" && isNum(j.flank_start)) bps.push({ pos: j.flank_start, side: "L", text: j.insert_tail });
  }
  for (const x of hl) if (x.type === "BREAKPOINT" && !bps.some((b) => b.pos === x.start)) bps.push({ pos: x.start, side: null, text: null, label: x.label });

  const rmsk = (v.rmsk || []).filter((r) => r.end > v.start && r.start < v.end);
  const rows = [];
  for (let r0 = 0; r0 < n; r0 += ROW) {
    const rs = v.start + r0, re = Math.min(v.start + n, rs + ROW), len = re - rs;
    // ruler: tick every 10, label every 20
    const ruler = h("div", { class: "s-ruler" });
    for (let i = 0; i < len; i++) {
      const p = rs + i;
      if (p % 10 === 0) ruler.append(h("span", { class: "tick", style: { left: `${i}ch` } }));
      if (p % 20 === 0 && i < len - 4) ruler.append(h("span", { class: "tlab", style: { left: `${i}ch` } }, h("span", {}, fmtInt(p))));
    }
    // bases, grouped in runs of equal class
    const bases = h("div", { class: "s-bases" });
    let i = 0;
    while (i < len) {
      let j = i; const c = cls[r0 + i];
      while (j < len && cls[r0 + j] === c) j++;
      bases.append(h("span", { class: c || null }, seq.slice(r0 + i, r0 + j)));
      i = j;
    }
    tipFn(bases, (e) => {
      const cw = bases.getBoundingClientRect().width / len;
      const k = Math.floor((e.clientX - bases.getBoundingClientRect().left) / cw);
      if (k < 0 || k >= len) return null;
      const p = rs + k;
      const inR = rmsk.filter((r) => r.start <= p && r.end > p).map((r) => `${r.name} (${strandSym(r.strand)})`);
      const inH = hl.filter((x) => x.start <= p && x.end > p).map((x) => x.label || x.type);
      return `${v.contig}:${fmtInt(p)} (0-based)  ${seq[r0 + k]}${inH.length ? "\n" + inH.join(", ") : ""}${inR.length ? "\nrepeat: " + inR.join(", ") : ""}`;
    });
    const box = h("div", { class: "s-box", style: { width: `${ROW}ch` } }, ruler);
    // junction flags for this row
    // R breakpoints (flank END) belong to the row they close, L/other (flank START) to the row they open
    const rowBps = bps.filter((b) => (b.side === "R" ? b.pos > rs && b.pos <= re : b.pos >= rs && b.pos < re));
    if (rowBps.length) {
      const jl = h("div", { class: "s-junc" });
      for (const b of rowBps) {
        const i0 = b.pos - rs;
        if (b.side === "R") {
          const room = Math.max(6, Math.min(28, len - i0 + 6)), t = (b.text || "").slice(0, room);
          jl.append(h("span", { class: "jflag jR", style: { left: `${i0}ch` }, "data-tip": `R junction: upstream flank ends at ${fmtInt(b.pos)}; insert head (hs1-forward) follows:\n${b.text || "(none)"}` },
            h("span", {}, "▸", h("span", { class: "ins" }, t + ((b.text || "").length > room ? "…" : "")))));
        } else if (b.side === "L") {
          const full = b.text || "", room = Math.max(6, Math.min(28, i0 + 6)), t = full.slice(-room);
          jl.append(h("span", { class: "jflag jL", style: { right: `${len - i0}ch` }, "data-tip": `L junction: insert tail (hs1-forward) precedes downstream flank starting at ${fmtInt(b.pos)}:\n${full || "(none)"}` },
            h("span", {}, h("span", { class: "ins" }, (full.length > room ? "…" : "") + t), "◂")));
        }
      }
      box.append(jl);
    }
    box.append(bases);
    for (const b of rowBps) box.append(h("span", { class: `bp bp-${b.side || "x"}`, style: { left: `${b.pos - rs}ch` }, "data-tip": b.side ? `${b.side} breakpoint @ ${fmtInt(b.pos)}` : (b.label || "breakpoint") }));
    // rmsk ribbon(s)
    const inRow = rmsk.filter((r) => r.end > rs && r.start < re);
    const pk = pack(inRow, (r) => Math.max(r.start, rs), (r) => Math.min(r.end, re), 1, 3);
    const rib = h("div", { class: "s-rmsk", style: { height: `${Math.max(1, pk.n) * 13}px` } });
    inRow.forEach((r, k) => {
      const a = Math.max(r.start, rs) - rs, b = Math.min(r.end, re) - rs, w = b - a;
      const ch = r.strand === "-" ? "‹" : "›";
      // the label font is smaller than the bases': fill the bar with RBAR_FILL x as many glyphs
      const wt = Math.ceil(w * RBAR_FILL);
      let txt = ch.repeat(wt);
      const nm = ` ${r.name} `;
      if (wt > nm.length + 4) { const m = Math.floor((wt - nm.length) / 2); txt = ch.repeat(m) + nm + ch.repeat(wt - m - nm.length); }
      rib.append(h("span", {
        class: `rbar rc-${repeatKey(r)}`, style: { left: `${a}ch`, width: `${w}ch`, top: `${pk.rows[k] * 13}px` },
        "data-tip": `${r.name} [${r.class}/${r.family}] strand ${strandSym(r.strand)}\n${fmtInt(r.start)}-${fmtInt(r.end)} div ${r.div ?? "–"}%`,
      }, h("span", {}, txt)));
    });
    box.append(rib);
    rows.push(h("div", { class: "s-row" }, h("div", { class: "s-coord" }, fmtInt(rs)), box));
  }
  return section("site", h("span", {}, "Insertion site (400 bp, hs1 +) ", copyBtn(seq, "copy seq")),
    h("div", { class: "seqwrap" }, rows),
    h("div", { class: "legend small" },
      h("span", { class: "lg" }, h("i", { class: "sw tsdsw" }), "TSD (duplicated)"),
      h("span", { class: "lg" }, h("i", { class: "sw delsw" }), "target-site deletion"),
      h("span", { class: "lg" }, h("i", { class: "sw bpsw" }), "breakpoint"),
      h("span", { class: "lg" }, h("span", { class: "ins" }, "acgt"), "insert (clip) bases"),
      h("span", { class: "muted" }, "coordinates 0-based; ›/‹ = repeat strand")),
    allele(L));
}

/** Reconstructed allele around the insertion: ref[..end) + insert + ref[start..) */
function allele(L) {
  const v = L.view400, d = L.discovery || {}, lift = L.lift || {};
  const s0 = lift.start, e0 = lift.end;
  if (!isNum(s0) && !isNum(e0)) return null;
  const junc = v.junctions || [];
  const jr = junc.find((j) => j.side === "R"), jl = junc.find((j) => j.side === "L");
  const end = jr?.flank_end ?? e0, start = jl?.flank_start ?? s0;
  const F = 40;
  const sub = (a, b) => v.seq.slice(Math.max(0, a - v.start), Math.max(0, b - v.start));
  const up = isNum(end) && jr ? sub(end - F, end) : "";
  const down = isNum(start) && jl ? sub(start, start + F) : "";
  const gap = d.gap;
  const markTsd = (str, a0, isUp) => {
    // highlight the TSD copy inside the upstream (ends at end) or downstream (starts at start) flank
    if (d.kind !== "TSD" || !isNum(gap) || gap <= 0) return [str];
    const k = Math.min(gap, str.length);
    return isUp ? [str.slice(0, str.length - k), h("span", { class: "tsd" }, str.slice(str.length - k))]
      : [h("span", { class: "tsd" }, str.slice(0, k)), str.slice(k)];
  };
  return h("div", { class: "allele" },
    h("div", { class: "muted small" }, "reconstructed allele (hs1 +):  upstream flank | insert head … insert tail | downstream flank"),
    h("div", { class: "mono allele-seq" },
      jr ? markTsd(up, end - F, true) : h("span", { class: "na" }, "(no R junction)"),
      h("span", { class: "bpbar" }, "|"),
      h("span", { class: "ins" }, jr?.insert_head || ""),
      h("span", { class: "muted" }, " … "),
      h("span", { class: "ins" }, jl?.insert_tail || ""),
      h("span", { class: "bpbar" }, "|"),
      jl ? markTsd(down, start, false) : h("span", { class: "na" }, "(no L junction)")));
}

// ------------------------------------------------------------------ 40 kb window
export function window40k(L, width, collapse) {
  const v = L.view40k;
  if (!v) return section("win40k", "Genomic context (40 kb)", na("no window (lift failed?)"));
  const lift = L.lift || {};
  const site = isNum(v.site) ? v.site : lift.start;
  const markers = [];
  if (isNum(site)) {
    const e = isNum(lift.end) && lift.contig === v.contig ? Math.max(lift.end, site + 1) : site + 1;
    markers.push({ start: Math.min(site, e), end: Math.max(site, e), kind: "site", label: `insertion site ${fmtSpan(v.contig, Math.min(site, e), Math.max(site, e))}` });
  }
  return section("win40k", h("span", {}, `Genomic context · ${fmtSpan(v.contig, v.start, v.end)}`),
    h("div", { class: "trackbox" }, genomeTracks({ contig: v.contig, start: v.start, end: v.end, width, rmsk: v.rmsk, transcripts: v.transcripts, collapse, markers })),
    repeatLegend(REPEAT_KEYS));
}

// ------------------------------------------------------------------ alignment text
/**
 * aln {q, m, r}; opts: {qStart, qEnd, qStrand, rStart, rName, qName, width}
 * Mismatch columns are computed from q vs r (case-insensitive), gaps from '-'.
 */
export function alignmentText(aln, opts = {}) {
  if (!aln || !aln.q || !aln.r) return na("no alignment");
  const W = opts.width || 80, q = aln.q, r = aln.r, m = aln.m || "";
  const L = Math.max(q.length, r.length);
  const colCls = new Array(L);
  for (let i = 0; i < L; i++) {
    const a = q[i] || " ", b = r[i] || " ";
    colCls[i] = a === "-" || b === "-" ? "g" : a.toUpperCase() === b.toUpperCase() ? "" : "x";
  }
  const desc = opts.qStrand === "-";
  let qp = desc ? (opts.qEnd ?? 0) : (opts.qStart ?? 0) + 1;      // shown 1-based
  let rp = (opts.rStart ?? 0) + 1;
  const pre = h("pre", { class: "aln" });
  const spanRun = (str, a, b) => {
    const out = []; let i = a;
    while (i < b) { let j = i; const c = colCls[i]; while (j < b && colCls[j] === c) j++; out.push(c ? h("span", { class: "a-" + c }, str.slice(i, j)) : str.slice(i, j)); i = j; }
    return out;
  };
  const pad = (x, n) => String(x).padStart(n);
  const nw = String(Math.max(Math.abs(qp) + L, rp + L)).length + 1;
  for (let a = 0; a < L; a += W) {
    const b = Math.min(L, a + W);
    const qn = [...q.slice(a, b)].filter((c) => c !== "-").length, rn = [...r.slice(a, b)].filter((c) => c !== "-").length;
    const qEnd = desc ? qp - qn + 1 : qp + qn - 1, rEnd = rp + rn - 1;
    pre.append(`${(opts.qName || "q").padEnd(5)}${pad(qp, nw)} `, ...spanRun(q, a, b), ` ${qEnd}\n`);
    pre.append(`${"".padEnd(5)}${"".padStart(nw)} `, ...spanRun(m.padEnd(L), a, b), "\n");
    pre.append(`${(opts.rName || "r").padEnd(5)}${pad(rp, nw)} `, ...spanRun(r, a, b), ` ${rEnd}\n\n`);
    qp = desc ? qEnd - 1 : qEnd + 1; rp = rEnd + 1;
  }
  return pre;
}

function scoreBar(best, second) {
  if (!isNum(best)) return null;
  const mx = Math.max(best, isNum(second) ? second : 0, 1);
  const bar = (v, cls, lab) => h("div", { class: "sbar" }, h("span", { class: "sbar-lab" }, lab),
    h("span", { class: "sbar-track" }, h("span", { class: `sbar-fill ${cls}`, style: { width: `${Math.max(0, (v / mx) * 100)}%` } })),
    h("span", { class: "sbar-val" }, fmtNum(v)));
  return h("div", { class: "sbars" },
    bar(best, "best", "best"),
    isNum(second) ? bar(second, "second", "2nd best") : h("div", { class: "muted small" }, "no second-best alignment in window"),
    isNum(second) ? h("div", { class: "small muted" }, `Δ = ${fmtNum(best - second)} (${fmtPct(1 - second / mx, 0)} margin)`) : null);
}

// ------------------------------------------------------------------ clips
function multiPill(m) {
  if (!m) return null;
  const c = m === "unique" ? "ok" : m.includes("XS==AS") ? "bad" : "warn";
  return h("span", { class: `pill ${c}`, "data-tip": "bowtie2 -k 1000 --local, primary hit only (insertionsonly.bam).\nNo hit counts exist: unique = no XS tag; multi (XS==AS) = equally good secondary; multi (XS<AS) = worse secondary." }, m);
}

function seqBox(seq) {
  if (!seq) return na("no sequence");
  // lowercase = clipped insert, uppercase = aligned flank (same convention as combined)
  const parts = []; let i = 0;
  while (i < seq.length) {
    let j = i; const low = seq[i] === seq[i].toLowerCase() && /[a-z]/.test(seq[i]);
    while (j < seq.length && (seq[j] === seq[j].toLowerCase() && /[a-z]/.test(seq[j])) === low) j++;
    parts.push(low ? h("span", { class: "ins" }, seq.slice(i, j)) : seq.slice(i, j)); i = j;
  }
  return h("div", { class: "seqline mono" }, parts);
}

export function clipCard(L, clip, other, width, collapse) {
  const side = clip.side;
  const gh = clip.genome_hit, w = clip.window;
  const hitLine = gh ? h("div", { class: "hitline" },
    h("b", {}, fmtSpan(gh.contig, gh.start, gh.end)), " ",
    h("span", { class: "strand big", "data-tip": gh.strand === "-" ? "clip maps reverse-complemented (hs1 − strand)" : "clip maps on hs1 + strand" }, `${strandArrow(gh.strand)} ${strandSym(gh.strand)}`),
    " ", copyBtn(plainSpan(gh.contig, gh.start, gh.end)),
    h("span", { class: "hitstats" },
      ` MAPQ ${gh.mapq ?? "–"} · AS ${gh.as ?? "–"} · XS ${gh.xs ?? "none"} `, multiPill(gh.multi),
      gh.cigar ? h("span", { class: "muted small" }, ` ${gh.cigar}`) : null,
      h("span", { class: "muted small" }, ` (${gh.source || "insertionsonly.bam"}; no hit count available)`)))
    : h("div", { class: "hitline" }, h("span", { class: "pill bad" }, "unmapped"), h("span", { class: "muted small" }, " no genome-wide hit for this clip in insertionsonly.bam"));

  let winEl;
  if (w) {
    const hits = (w.hits || []).map((d) => {
      const q = String(d.query || "");
      const isMate = q.startsWith("mate");
      const isThis = !isMate && (d.side === side || q.startsWith(side + " "));
      // discordant mates come from inside the inserted element; clip-read mates come from the genomic
      // flank at the insertion site, so they must never be drawn as if they were element evidence
      const mateKind = q.includes("clip") ? "cmate" : "mate";
      return { ...d, colour: isMate ? mateKind : isThis ? "this" : "other",
        label: isMate ? `${mateKind === "cmate" ? "clip-read mate" : "discordant mate"} (${d.side || "?"} side)` : q };
    });
    const markers = [];
    if (isNum(w.centre)) markers.push({ start: w.centre, kind: "centre", label: `window centre ${fmtInt(w.centre)}` });
    const lift = L.lift || {};
    if (w.site_in_window && isNum(lift.start) && lift.contig === w.contig) markers.push({ start: lift.start, end: Math.max(lift.end ?? lift.start, lift.start + 1), kind: "site", label: "insertion site" });
    const nThis = hits.filter((x) => x.colour === "this").length, nOther = hits.filter((x) => x.colour === "other").length, nMate = hits.filter((x) => x.colour === "mate").length;
    const nCmate = hits.filter((x) => x.colour === "cmate").length;
    const shown = () => (showClipMates() ? hits : hits.filter((x) => x.colour !== "cmate"));
    const trackHost = h("div", {});
    const drawTracks = () => trackHost.replaceChildren(...[
      h("div", { class: "trackbox" }, genomeTracks({ contig: w.contig, start: w.start, end: w.end, width, rmsk: w.rmsk, transcripts: w.transcripts, collapse, markers, hits: shown() })),
      zoomOnHits(w, shown(), markers, width, collapse)].filter(Boolean));
    drawTracks();
    winEl = h("div", {},
      h("div", { class: "subhead" }, `20 kb around hit · ${fmtSpan(w.contig, w.start, w.end)}`,
        w.site_in_window ? h("span", { class: "pill warn" }, "insertion site inside window") : null),
      h("div", { class: "legend small" },
        h("span", { class: "lg" }, h("i", { class: "sw hit-this" }), `this clip (${side}) ×${nThis}`),
        h("span", { class: "lg" }, h("i", { class: "sw hit-other" }), `other clip (${side === "R" ? "L" : "R"}) ×${nOther}${other && !other.seq ? "" : ""}`),
        h("span", { class: "lg", "data-tip": "mate of a DISC read: lies inside the inserted element (= the pairs table below)" }, h("i", { class: "sw hit-mate" }), `discordant mates ×${nMate}`),
        nCmate ? h("label", { class: "lg chk", "data-tip": "mate of a junction (CLIP) read: comes from the genomic flank at the insertion site, NOT from the element; hidden by default" },
          h("input", { type: "checkbox", checked: showClipMates(), onchange: (e) => { setShowClipMates(e.target.checked); drawTracks(); } }),
          h("i", { class: "sw hit-cmate" }), `clip-read mates (site flank) ×${nCmate}`) : null,
        h("span", { class: "muted" }, "arrow = direction of the hs1-site-forward read on hs1")),
      trackHost,
      hits.length ? hitTable(hits, w.contig, w) : null);
  } else {
    winEl = h("div", { class: "unmapped" }, "unmapped — no 20 kb window (clip has no genome hit)");
  }

  const f = clip.fit;
  const fitEl = h("div", { class: "panel" }, h("h3", {}, "Goodness of fit (clip vs hit window)"),
    f ? [
      h("div", { class: "kvrow" },
        kv("identity (whole clip)", fmtPct(f.identity)), f.local ? kv("local identity", `${fmtPct(f.local.identity)} over ${f.local.q_start}–${f.local.q_end}`) : null,
        kv("score (local)", fmtNum(f.score)),
        kv("ref", h("span", {}, fmtSpan(w?.contig || gh?.contig, f.r_start, f.r_end), " ", strandSym(f.strand))),
        f.cigar ? kv("cigar", h("span", { class: "mono small" }, f.cigar)) : null),
      scoreBar(f.score, f.second_best_score),
      f.mode === "glocal" ? h("div", { class: "muted small" }, "alignment: global for the clip (every clip base shown), local on hs1 — unmatched clip bases appear as mismatches / gaps; score bar = local placement vs 2nd-best in the window") : null,
      alignmentText(f, { qStart: f.q_start ?? 0, qEnd: f.q_end ?? clip.len, qStrand: f.strand, rStart: f.r_start, qName: "clip", rName: "hs1", width: 60 }),
      f.strand === "-" ? h("div", { class: "muted small" }, "strand −: clip shown reverse-complemented, in hs1 + orientation of the hit") : null,
    ] : na(w ? "no alignment in window" : "unmapped"));

  const rteEl = rtePanel(clip.rte, side);
  if (clip.rte_partner) rteEl.append(partnerFit(clip.rte_partner, side));

  return section(`clip-${side}`,
    h("span", {}, `Clip ${sideName(side)} `, h("span", { class: "muted small" }, clip.label || "")),
    h("div", { class: "clip-top" },
      h("div", { class: "kvrow" },
        kv("length", isNum(clip.len) ? `${clip.len} bp` : null),
        kv("reads", fmtInt(clip.n_reads)), kv("fragments", fmtInt(clip.n_fragments)),
        kv("poly-A", isNum(clip.polya_len) ? `${clip.polya_len} bp` : null),
        kv("source", clip.source || null)),
      h("div", { class: "seqhead" }, h("span", { class: "muted small" }, "clip sequence (hs1-site-forward)"), copyBtn(clip.seq || "")),
      seqBox(clip.seq),
      hitLine),
    winEl,
    h("div", { class: "two" }, fitEl, rteEl));
}

/** second, zoomed track over the extent of all hits when they occupy a small part of the window */
function zoomOnHits(w, hits, markers, width, collapse) {
  const hs = hits.filter((d) => isNum(d.start) && isNum(d.end));
  if (!hs.length) return null;
  let a = Math.min(...hs.map((d) => d.start)), b = Math.max(...hs.map((d) => d.end));
  const span = b - a, pad = Math.max(150, Math.round(span * 0.08));
  if (span + 2 * pad > (w.end - w.start) / 3) return null;
  a = Math.max(w.start, a - pad); b = Math.min(w.end, b + pad);
  return h("div", {},
    h("div", { class: "subhead small" }, `zoom on hits · ${fmtSpan(w.contig, a, b)} (${fmtLen(b - a)})`),
    h("div", { class: "trackbox" }, genomeTracks({ contig: w.contig, start: a, end: b, width, rmsk: w.rmsk, transcripts: w.transcripts, collapse, markers, hits })));
}

function hitTable(hits, contig, w) {
  return h("details", { class: "hits-details" }, h("summary", {}, `hit list (${hits.length})`),
    h("table", { class: "tbl small" },
      h("thead", {}, h("tr", {}, ["query", "sample", "frag", "position", "strand", "identity", "score", "q range", "repeat under hit"].map((x) => h("th", {}, x)))),
      h("tbody", {}, hits.map((d) => h("tr", {},
        h("td", {}, h("i", { class: `sw hit-${d.colour}` }), " ", d.label), h("td", {}, d.sample || ""), h("td", { class: "mono" }, d.frag || ""),
        h("td", { class: "mono" }, fmtSpan(contig, d.start, d.end)), h("td", { class: "strand" }, `${strandArrow(d.strand)} ${strandSym(d.strand)}`),
        h("td", {}, fmtPct(d.identity)), h("td", {}, fmtNum(d.score)),
        h("td", {}, isNum(d.q_start) ? `${d.q_start}-${d.q_end}/${d.qlen ?? "?"}` : ""),
        h("td", {}, repeatUnder(w, d.start, d.end)))))));
}

// ------------------------------------------------------------------ RTE best fit
function strandExplain(st, side) {
  if (st === "+") return "sense: the element reads 5′→3′ along hs1 + at the site — its 3′ end / poly-A is expected at the L (downstream) junction.";
  if (st === "-") return "antisense: the element lies on hs1 − at the site — read along hs1 + it runs 3′→5′; the poly-A appears as poly-T at the R (upstream) junction.";
  return "strand unknown";
}

export function rtePanel(rte, side) {
  const P = h("div", { class: "panel" }, h("h3", {}, "Best-fitting active retrotransposon"));
  if (!rte) { P.append(na("no RTE fit (clip too short, unmapped, or not an RTE)")); return P; }
  const elKey = elementKey(rte.subfamily || rte.name);
  P.append(
    h("div", { class: "rte-name" },
      h("span", { class: `pill cls el-${elKey}` }, rte.subfamily || "?"), " ",
      h("b", { class: "mono" }, rte.name || "?"), " ",
      rte.active === true ? h("span", { class: "pill ok", "data-tip": "in active.tsv (curated active / hot L1 source)" }, "active") : rte.active === false ? h("span", { class: "pill" }, "not flagged active") : null,
      h("span", { class: "muted small" }, ` library: ${rte.library || "?"}`)),
    rte.short_clip || rte.n_tied_subfamilies > 1 ? h("div", { class: "rte-warn small" }, "⚠ ",
      rte.short_clip ? `short clip (${rte.qlen ?? "?"} bp): exact match to this element family, but the k-mer occurs in many copies — ` : "",
      rte.n_tied_subfamilies > 1 ? `${rte.n_tied_subfamilies} subfamilies tie at the best score, so the subfamily/copy is NOT resolved` : "subfamily/copy not resolved",
      "; strand and element position are still informative.") : null,
    h("div", { class: "rte-strand" },
      h("span", { class: `bigarrow ${rte.strand === "-" ? "anti" : "sense"}` }, rte.strand === "-" ? "⟵" : "⟶"),
      h("div", {}, h("b", {}, `strand ${strandSym(rte.strand)} vs hs1 +`), h("div", { class: "small muted" }, strandExplain(rte.strand, side)))),
    h("div", { class: "kvrow" },
      kv(rte.mode === "glocal" ? "identity (whole clip)" : "identity", fmtPct(rte.identity)),
      rte.local ? kv("local identity", `${fmtPct(rte.local.identity)} over ${rte.local.q_start}–${rte.local.q_end}`) : null,
      kv("qcov (local)", fmtPct(rte.qcov, 0)), kv("score", fmtNum(rte.score)),
      kv("element pos", isNum(rte.ref_start) ? `${rte.ref_start + 1}–${rte.ref_end} / ${rte.ref_len ?? "?"}` : null),
      kv("clip range", isNum(rte.q_start) ? `${rte.q_start}–${rte.q_end}` : null)),
  );
  const schem = h("div", { class: "schem-host" });
  P.append(schem);
  // render after insertion so we know the panel width
  requestAnimationFrame(() => { schem.append(elementSchematic(rte, { width: schem.clientWidth || 520, clipLabel: `clip ${side}` })); });
  if (rte.consensus) {
    const c = rte.consensus;
    P.append(h("div", { class: "small" }, h("span", { class: "muted" }, "class consensus: "),
      `${c.name} ${isNum(c.ref_start) ? `${c.ref_start + 1}–${c.ref_end}/${c.ref_len ?? "?"}` : ""} · id ${fmtPct(c.identity)} · ${strandSym(c.strand)}`));
  }
  if (rte.alignment) P.append(h("details", { open: true }, h("summary", {}, "alignment to element (element sense orientation)"),
    alignmentText(rte.alignment, { qStart: rte.q_start, qEnd: rte.q_end, qStrand: rte.strand, rStart: rte.ref_start, qName: "clip", rName: "elem", width: 60 })));
  const alts = rte.alternatives || [];
  P.append(h("details", { open: alts.length > 0 }, h("summary", {}, `alternatives (${alts.length})`),
    alts.length ? h("table", { class: "tbl small" },
      h("thead", {}, h("tr", {}, ["name", "subfamily", "library", "strand", "identity", "qcov", "score"].map((x) => h("th", {}, x)))),
      h("tbody", {}, alts.slice(0, 5).map((a) => h("tr", {},
        h("td", { class: "mono" }, a.name), h("td", {}, a.subfamily || ""), h("td", {}, a.library || ""),
        h("td", { class: "strand" }, `${strandArrow(a.strand)} ${strandSym(a.strand)}`), h("td", {}, fmtPct(a.identity)),
        h("td", {}, fmtPct(a.qcov, 0)), h("td", {}, fmtNum(a.score)))))) : na("none")));
  return P;
}

// ------------------------------------------------------------------ discordant pairs
function seqCell(seq) {
  if (!seq) return h("td", {}, na());
  const short = seq.length > 22 ? seq.slice(0, 10) + "…" + seq.slice(-10) : seq;
  return h("td", { class: "mono seqcell" }, h("span", { "data-tip": seq }, short), " ", copyBtn(seq, "⧉"));
}

function pairTable(pairs, L) {
  const winOf = Object.fromEntries((L.clips || []).filter((c) => c.window).map((c) => [c.side, c.window]));
  return h("table", { class: "tbl small" },
    h("thead", {}, h("tr", {}, ["#", "sample", "frag", "side", "anchor (site) seq", "anchor genome", "mate seq", "mate len", "mate genome", "window hit", "mate RTE best"].map((x) => h("th", {}, x)))),
    h("tbody", {}, pairs.map((p, i) => h("tr", {},
      h("td", {}, i + 1), h("td", {}, p.sample || ""), h("td", { class: "mono" }, p.frag || ""), h("td", {}, p.side || ""),
      seqCell(p.anchor_seq), h("td", {}, mapCell(p.anchor_map, L)), seqCell(p.mate_seq), h("td", {}, fmtNum(p.mate_len ?? p.mate_seq?.length)),
      h("td", {}, mapCell(p.mate_map, L)),
      h("td", {}, (p.window_hits || []).length ? (p.window_hits || []).map((wh) => h("div", { class: "nowrap" },
        `${wh.clip_side} win `, h("span", { class: "mono" }, fmtSpan(winOf[wh.clip_side]?.contig || "", wh.start, wh.end)),
        ` ${strandArrow(wh.strand)}${strandSym(wh.strand)} ${fmtPct(wh.identity)} `,
        repeatUnder(winOf[wh.clip_side], wh.start, wh.end))) : na("–")),
      h("td", {}, p.mate_rte ? h("span", {}, h("span", { class: `pill cls el-${elementKey(p.mate_rte.name)}` }, p.mate_rte.name), ` ${strandArrow(p.mate_rte.strand)}${strandSym(p.mate_rte.strand)} ${fmtPct(p.mate_rte.identity)}`) : na("–")),
    ))));
}

/** Discordant pairs + clip mates of one hs1 side (`side` "R"/"L"), or of every other side when side is null. */
export function discordant(L, side = null) {
  const mine = (p) => (side ? p.side === side : p.side !== "R" && p.side !== "L");
  const P = (L.discordant_pairs || []).filter(mine), C = (L.clip_mates || []).filter(mine);
  if (!side && !P.length && !C.length) return null;
  const all = () => [...P, ...C].map((p) => `>${p.sample}|${p.frag}|${p.side}|anchor\n${p.anchor_seq || ""}\n>${p.sample}|${p.frag}|${p.side}|mate\n${p.mate_seq || ""}`).join("\n");
  const where = side ? `${side} side` : "no side";
  return section(side ? `disc-${side}` : "disc-x", h("span", {}, `Discordant pairs · ${where} (${P.length}) `, (P.length + C.length) ? copyBtn(all, "copy all FASTA") : null),
    h("div", { class: "muted small" }, side === "R" ? "anchor read on the upstream flank, mate inside the insert (5′ end of the insert as read along hs1 +)"
      : side === "L" ? "anchor read on the downstream flank, mate inside the insert (3′ end of the insert as read along hs1 +)" : "pairs whose anchor side is unknown"),
    mapSummary(P, L, "discordant mates"),
    P.length ? pairTable(P, L) : na(`no discordant pairs on the ${where}`),
    h("details", { class: "clipmates", open: C.length > 0 && C.length <= 12 }, h("summary", {}, `clip mates (${C.length}) — ${side || "?"} junction read + its mate (site flank)`),
      C.length ? [mapSummary(C, L, "clip-read mates"), pairTable(C, L)] : na("none")),
    h("div", { class: "muted small" }, "sequences are hs1-site-forward; mate strand/RTE strand are relative to hs1 +. ",
      "genome = minimap2 -x sr on all of hs1: unique = MAPQ ≥ ", L.genome_map?.unique_mapq ?? 20,
      " and no equally good secondary; multi = MAPQ below that or ≥ 2 equally good placements (×n); partial = < 50% of the read aligned; ",
      "\"at site\" = within ", fmtInt(L.genome_map?.site_bp ?? 1000), " bp of the insertion site."));
}

// ------------------------------------------------------------------ genome-wide placement of a read
const MAP_TIP = (m) => !m ? "" : [
  `${m.status}${m.n_equal > 1 ? ` (${m.n_equal} equally good placements)` : ""}`,
  m.contig ? `primary ${fmtSpan(m.contig, m.start, m.end)} ${strandSym(m.strand)}  MAPQ ${m.mapq}  NM ${m.nm}  identity ${fmtPct(m.identity)}  read ${m.q_start}-${m.q_end}/${m.qlen}` : `read ${m.qlen} bp`,
  ...(m.alts || []).map((a) => `also ${fmtSpan(a.contig, a.start, a.end)} ${strandSym(a.strand)}`),
].join("\n");

function siteTxt(m) {
  if (!m.contig) return "";
  if (m.at_site) return "at site";
  if (isNum(m.site_dist)) return `${fmtLen(m.site_dist)} from site`;
  return "other chrom";
}

export function mapCell(m, L) {
  if (m === undefined) return na(L?.genome_map?.state === "ready" ? "–" : "no index");
  if (m === null) return na("–");
  const cls = { unique: "ok", multi: "warn", partial: "warn", unmapped: "" }[m.status] || "";
  return h("span", { class: "nowrap", "data-tip": MAP_TIP(m) },
    h("span", { class: `pill ${cls}` }, m.status, m.status === "multi" && m.n_equal > 1 ? ` ×${m.n_equal >= 20 ? "20+" : m.n_equal}` : ""),
    m.contig && m.status !== "multi" ? [" ", h("span", { class: "mono" }, fmtSpan(m.contig, m.start, m.end)), ` ${strandSym(m.strand)} `,
      h("span", { class: m.at_site ? "muted small" : "small bad-txt" }, siteTxt(m))] : null,
    m.contig && m.status === "multi" ? h("span", { class: "muted small" }, ` MAPQ ${m.mapq}`) : null);
}

/** "12 mates: 3 unique at site · 7 unique elsewhere · 2 multi" + the clusters of unique distal placements */
function mapSummary(rows, L, what) {
  const gm = L.genome_map;
  if (!gm || gm.state !== "ready") return h("div", { class: "muted small" }, `genome-wide placement: ${gm ? (gm.state === "missing" ? "no hs1 minimap2 index (python -m insertion_review build-mmi)" : gm.state + (gm.error ? " — " + gm.error : "")) : "not computed (locus built by an older server)"}`);
  if (!rows.length) return null;
  const n = { site: 0, away: 0, multi: 0, partial: 0, unmapped: 0 };
  for (const r of rows) {
    const m = r.mate_map; if (!m) continue;
    if (m.status === "unique") n[m.at_site ? "site" : "away"]++; else n[m.status] = (n[m.status] || 0) + 1;
  }
  const cl = (L.genome_map.mate_clusters || []).concat(L.genome_map.clip_mate_clusters || [])
    .filter((c) => rows.some((r) => r.mate_map?.status === "unique" && !r.mate_map.at_site && r.mate_map.contig === c.contig && r.mate_map.start >= c.start && r.mate_map.end <= c.end));
  const pt = (k, lab, cls) => n[k] ? h("span", { class: `pill ${cls}` }, `${n[k]} ${lab}`) : null;
  return h("div", { class: "mapsum" },
    h("span", { class: "muted" }, `${what} genome-wide: `),
    pt("away", "unique elsewhere", "ok"), " ", pt("site", "unique at site", ""), " ", pt("multi", "multi", "warn"), " ",
    pt("partial", "partial", "warn"), " ", pt("unmapped", "unmapped", ""),
    cl.length ? h("div", { class: "small" }, "unique placements away from the site: ",
      cl.map((c, i) => h("span", { class: "nowrap" }, i ? " · " : "", h("b", { class: "mono" }, fmtSpan(c.contig, c.start, c.end)), " ",
        copyBtn(plainSpan(c.contig, c.start, c.end)),
        ` ×${c.n} (${c.samples} colon${c.samples === 1 ? "y" : "ies"}; ${Object.entries(c.strands).map(([s, k]) => `${strandSym(s)}${k}`).join(" ")})`))) : null);
}

// ------------------------------------------------------------------ annotation table
export function annotationTable(L) {
  const a = L.annotation || {};
  const keys = Object.keys(a);
  return section("annot", "All annotation columns",
    h("details", {}, h("summary", {}, `${keys.length} columns`),
      h("table", { class: "tbl small kvtbl" }, h("tbody", {}, keys.map((k) => h("tr", {}, h("th", {}, k), h("td", { class: "mono wrap" }, a[k] == null ? "" : String(a[k]))))))),
    L.timings ? h("div", { class: "muted small" }, `server: ${Object.entries(L.timings).map(([k, v]) => `${k} ${v}`).join(" · ")}`) : null);
}

// ------------------------------------------------------------------ somatic xlsx row
export function somaticTable(L) {
  const so = L.somatic;
  if (!so) return null;
  const keys = Object.keys(so);
  return section("somatic", `Somatic table · tier ${so.tier}`,
    h("details", { open: true }, h("summary", {}, `${keys.length} columns of the somatic xlsx`),
      h("table", { class: "tbl small kvtbl" }, h("tbody", {}, keys.map((k) => h("tr", {}, h("th", {}, k), h("td", { class: "mono wrap" }, so[k] == null ? "" : String(so[k]))))))));
}

// clip-read mates on/off (per viewer, remembered)
function showClipMates() { try { return localStorage.getItem("ir-clipmates") === "1"; } catch { return false; } }
function setShowClipMates(v) { try { localStorage.setItem("ir-clipmates", v ? "1" : "0"); } catch { /* private mode */ } }

// RepeatMasker elements under [start,end) of a window, largest overlap first: "L1HS + 130bp · ALR/Alpha 22bp"
function repeatUnder(w, start, end) {
  if (!w || !isNum(start)) return "";
  const ov = (w.rmsk || []).map((r) => ({ r, n: Math.min(end, r.end) - Math.max(start, r.start) }))
    .filter((o) => o.n > 0).sort((a, b) => b.n - a.n).slice(0, 2);
  if (!ov.length) return h("span", { class: "muted small" }, "no repeat");
  return h("span", { class: "small" }, ov.map((o, i) => h("span", { class: `rep el-${elementKey(o.r.name)}` },
    i ? " · " : "", `${o.r.name} ${strandSym(o.r.strand)} ${o.n}bp`)));
}

// glocal fit of a clip to the element the OTHER clip suggests (+ shuffle baseline)
function partnerFit(p, side) {
  const chance = p.p_shuffle >= 0.05;
  return h("div", { class: "partner-fit" },
    h("h4", {}, `Fit to the other clip's element (${p.partner_side} clip → ${p.name})`),
    h("div", { class: "kvrow" },
      kv("identity (whole clip)", fmtPct(p.identity)), kv("mismatches / gaps", `${p.mismatches} / ${p.gaps}`),
      kv("element pos", `${p.ref_start + 1}–${p.ref_end} / ${p.ref_len}`),
      kv("strand", h("span", { class: p.strand_consistent ? "" : "bad-txt" }, `${strandSym(p.strand)} (other clip ${strandSym(p.partner_strand)})${p.strand_consistent ? "" : " — inconsistent"}`)),
      kv("vs shuffled clip", h("span", { class: chance ? "bad-txt" : "ok-txt", "data-tip": `fraction of ${p.n_shuffle} composition-preserving shuffles of this clip that fit the element at least as well (either strand)` },
        `p = ${p.p_shuffle}${chance ? " — no better than chance" : ""}`))),
    alignmentText(p.alignment, { qStart: p.q_start, qEnd: p.q_end, qStrand: p.strand, rStart: p.ref_start, qName: "clip", rName: "elem", width: 60 }),
    h("div", { class: "muted small" }, "global for the clip, local on the element; a real junction of the same insertion should fit on the same strand as the other clip and beat the shuffles"));
}
