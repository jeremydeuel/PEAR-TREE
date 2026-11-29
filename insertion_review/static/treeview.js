// Patient tree page: reviewed insertions placed on the branch above their carriers' MRCA,
// TP53-mutant clades shaded. Data: GET api/tree?verdicts=TP[,pending,unsure,FP] -- FINAL verdicts: "TP" is a genuine
// TP (LINE / ALU / SVA: first review TP + second sign-off TP), "pending" a first-pass TP awaiting its second sign-off.
import { h, s, elementKey, fmtInt, verdictPill } from "./util.js";

const VERDICTS = ["TP", "pending", "unsure", "FP"];
const VLABEL = { TP: "TP (genuine)", pending: "TP · 2nd pending", unsure: "unsure", FP: "FP" };

function lsGet(k, d) { try { return localStorage.getItem(k) ?? d; } catch { return d; } }
function lsSet(k, v) { try { localStorage.setItem(k, v); } catch { /* private mode */ } }

export async function fetchTree(verdicts) {
  const r = await fetch(`api/tree?verdicts=${encodeURIComponent(verdicts.join(","))}`, { cache: "no-store" });
  const j = await r.json();
  if (!r.ok) throw new Error(j.error || r.statusText);
  return j;
}

/** host: element to fill; onOpen(id): navigate to a locus page */
export async function renderTreePage(host, onOpen, setStatus) {
  const state = {
    verdicts: (lsGet("ir-tree-verdicts", "TP") || "TP").split(",").filter(Boolean),
    clado: lsGet("ir-tree-clado", "0") === "1",
    labels: lsGet("ir-tree-labels", "1") === "1",
  };
  const controls = h("div", { class: "filters tree-controls" });
  const body = h("div", {}, h("div", { class: "loading" }, h("span", { class: "spinner" }), " loading tree…"));
  host.replaceChildren(h("section", { class: "card" }, h("h2", {}, "Phylogeny · reviewed insertions + TP53 clades"), controls, body));

  const draw = async () => {
    lsSet("ir-tree-verdicts", state.verdicts.join(","));
    lsSet("ir-tree-clado", state.clado ? "1" : "0");
    lsSet("ir-tree-labels", state.labels ? "1" : "0");
    controls.replaceChildren(
      h("span", { class: "muted" }, "show verdicts:"),
      ...VERDICTS.map((v) => h("label", { class: "chk" },
        h("input", { type: "checkbox", checked: state.verdicts.includes(v), onchange: (e) => {
          state.verdicts = e.target.checked ? [...state.verdicts, v] : state.verdicts.filter((x) => x !== v);
          draw();
        } }), h("span", { class: `pill verdict v-${v}` }, VLABEL[v]))),
      h("label", { class: "chk", "data-tip": "equal branch lengths (topology only); default = branch length in SNVs" },
        h("input", { type: "checkbox", checked: state.clado, onchange: (e) => { state.clado = e.target.checked; draw(); } }), "cladogram"),
      h("label", { class: "chk" },
        h("input", { type: "checkbox", checked: state.labels, onchange: (e) => { state.labels = e.target.checked; draw(); } }), "insertion labels"));
    setStatus("loading tree…", "busy");
    let T;
    try { T = await fetchTree(state.verdicts.length ? state.verdicts : ["TP"]); }
    catch (e) { body.replaceChildren(h("div", { class: "errbox" }, String(e.message || e))); setStatus("error", "err"); return; }
    if (!T.tree) { body.replaceChildren(h("div", { class: "errbox" }, T.error || "no tree")); setStatus("no tree", "err"); return; }
    const ins = state.verdicts.length ? T.insertions : [];
    const width = Math.max(700, host.clientWidth - 60);
    body.replaceChildren(
      h("div", { class: "muted small" }, `${T.patient} · ${T.n_tips} colonies · ${T.tree_file}`),
      legend(T, ins),
      h("div", { class: "trackbox" }, treeSvg(T, ins, { width, clado: state.clado, labels: state.labels, onOpen })),
      insertionTable(T, ins, onOpen),
      tp53Table(T));
    setStatus(`${ins.length} insertion(s) on the tree`);
  };
  await draw();
}

function legend(T, ins) {
  const cls = [...new Set(ins.map((d) => elementKey(d.class)))];
  return h("div", { class: "legend small" },
    ...cls.map((k) => h("span", { class: "lg" }, h("i", { class: `sw el-${k}` }), k)),
    h("span", { class: "lg" }, "● TP  ◐ unsure  ✕ FP"),
    T.tp53.length ? h("span", { class: "lg" }, h("i", { class: "sw tp53-sw" }), "TP53-mutant clade (dashed = non-coding)") : null,
    h("span", { class: "muted" }, "marker sits on the branch above the carriers' MRCA; hollow ring = carriers not monophyletic"));
}

// ------------------------------------------------------------------ layout + drawing
function layout(root, clado) {
  const tips = [];
  let maxDepth = 0;
  const walk = (n, depth) => {
    n._x0 = depth;                                   // x at the start of this node's branch
    n._x = depth + (clado ? (n === root ? 0 : 1) : n.len || 0);
    maxDepth = Math.max(maxDepth, n._x);
    if (!n.children.length) { n._y = tips.length; tips.push(n); }
    else {
      n.children.forEach((c) => walk(c, n._x));
      n._y = (n.children[0]._y + n.children[n.children.length - 1]._y) / 2;
      n._ymin = Math.min(...n.children.map((c) => c._ymin ?? c._y));
      n._ymax = Math.max(...n.children.map((c) => c._ymax ?? c._y));
    }
  };
  walk(root, 0);
  if (clado) {                                       // align tips at the right edge
    const align = (n) => { if (!n.children.length) n._x = maxDepth; n.children.forEach(align); };
    align(root);
  }
  const byId = {};
  const idx = (n) => { byId[n.id] = n; n.children.forEach(idx); };
  idx(root);
  return { tips, maxDepth, byId };
}

function treeSvg(T, ins, { width, clado, labels, onOpen }) {
  const root = T.tree;
  const { tips, maxDepth, byId } = layout(root, clado);
  const rowH = 13, top = 26, labW = 120, insLabW = labels ? 190 : 0;
  const plotW = width - labW - insLabW - 20;
  const X = (v) => 10 + (v / (maxDepth || 1)) * plotW;
  const Y = (v) => top + v * rowH;
  const H = top + tips.length * rowH + 30;
  const g = s("g");

  // TP53 clades: shaded band from the clade's branch to the tip labels
  for (const t of T.tp53) {
    const n = byId[t.node];
    if (!n) continue;
    const y0 = Y(n._ymin ?? n._y) - rowH / 2, y1 = Y(n._ymax ?? n._y) + rowH / 2;
    g.append(s("rect", { x: X(n._x0), y: y0, width: X(maxDepth) + labW - X(n._x0), height: y1 - y0,
      class: `tp53-band${t.coding ? "" : " noncoding"}`, "data-tip": `${t.gene} ${t.change} (${t.mutation_id}) · ${t.tips.length} colon${t.tips.length === 1 ? "y" : "ies"} · ${t.clade_type}${t.nested_in ? " · nested in " + t.nested_in : ""}` }));
    g.append(s("text", { x: X(n._x0) + 3, y: y0 - 2, class: "tp53-label" }, `${t.gene} ${t.change}`));
  }

  // branches (rectangular)
  const edges = s("g", { class: "tree-edges" });
  const walk = (n) => {
    edges.append(s("line", { x1: X(n._x0), x2: X(n._x), y1: Y(n._y), y2: Y(n._y) }));
    if (n.children.length) {
      edges.append(s("line", { x1: X(n._x), x2: X(n._x), y1: Y(n.children[0]._y), y2: Y(n.children[n.children.length - 1]._y) }));
      n.children.forEach(walk);
    }
  };
  walk(root);
  g.append(edges);

  // tip labels
  const tl = s("g", { class: "tip-labels" });
  const tp53Tips = new Set(T.tp53.flatMap((t) => t.tips));
  const carrierTips = new Set(ins.flatMap((d) => d.carriers));
  for (const t of tips) {
    tl.append(s("text", { x: X(maxDepth) + 4, y: Y(t._y) + 3.5,
      class: `${tp53Tips.has(t.name) ? "tp53-tip" : ""} ${carrierTips.has(t.name) ? "carrier-tip" : ""}` }, t.name));
  }
  g.append(tl);

  // insertion markers: grouped per branch, spread along the branch
  const byNode = {};
  for (const d of ins) if (d.node != null && byId[d.node]) (byNode[d.node] ||= []).push(d);
  const mk = s("g", { class: "ins-markers" });
  const lab = s("g", { class: "ins-labels" });
  for (const [nid, list] of Object.entries(byNode)) {
    const n = byId[nid];
    const xa = X(n._x0), xb = X(n._x), y = Y(n._y);
    list.forEach((d, i) => {
      const f = (i + 1) / (list.length + 1);
      const cx = xb - xa > 14 ? xa + (xb - xa) * f : xb - 4 - i * 9;
      const cls = `ins-mk el-fill-${elementKey(d.class)} v-${d.final}${d.monophyletic ? "" : " nonmono"}`;
      const tip = `${d.id} · ${verdictPill(d).text}${d.note ? " — " + d.note : ""}\n${d.class || "?"}${d.class_reviewer ? ` (reviewer; pipeline ${d.class_pipeline || "?"})` : ""} · ${d.conclusion || ""}\n` +
        `${d.n_carriers} carrier(s) (${d.carriers_source})${d.monophyletic ? "" : ` · NOT monophyletic: clade also has ${d.extra.length} non-carrier tip(s)`}` +
        `${d.in_tp53_clade?.length ? "\ninside TP53 clade: " + d.in_tp53_clade.join(", ") : ""}\nclick to open`;
      const node = d.final === "FP"
        ? s("path", { d: `M${cx - 4},${y - 4} L${cx + 4},${y + 4} M${cx - 4},${y + 4} L${cx + 4},${y - 4}`, class: cls, "data-tip": tip })
        : s("circle", { cx, cy: y, r: 4.5, class: cls, "data-tip": tip });
      node.addEventListener("click", () => onOpen(d.id));
      mk.append(node);
      if (labels) {
        const t = s("text", { x: X(maxDepth) + labW, y: y + 3.5 + i * 11 - ((list.length - 1) * 11) / 2, class: "ins-label", "data-tip": tip }, `${d.id} ${d.class ? "· " + d.class : ""}`);
        t.addEventListener("click", () => onOpen(d.id));
        lab.append(t);
        // leader: marker → tip end, then (skipping the tip-label column) a short tick to the label
        const ly = y + i * 11 - ((list.length - 1) * 11) / 2;
        if (X(maxDepth) > cx + 6) lab.append(s("line", { x1: cx + 5, x2: X(maxDepth), y1: y, y2: y, class: "ins-leader" }));
        lab.append(s("line", { x1: X(maxDepth) + labW - 12, x2: X(maxDepth) + labW - 3, y1: ly, y2: ly, class: "ins-leader" }));
      }
    });
  }
  g.append(lab, mk);

  // scale bar
  if (!clado) {
    const step = niceScale(maxDepth / 6);
    g.append(s("line", { x1: X(0), x2: X(step), y1: H - 12, y2: H - 12, class: "scalebar" }),
      s("text", { x: X(step) + 4, y: H - 8, class: "scale-txt" }, `${fmtInt(step)} SNVs`));
  }
  return s("svg", { width, height: H, viewBox: `0 0 ${width} ${H}`, class: "tree" }, g);
}

function niceScale(v) {
  const p = 10 ** Math.floor(Math.log10(v || 1));
  return [1, 2, 5, 10].map((m) => m * p).find((x) => x >= v) || p;
}

// ------------------------------------------------------------------ tables
function insertionTable(T, ins, onOpen) {
  if (!ins.length) return h("div", { class: "muted" }, "no reviewed insertions with the selected verdicts yet");
  return h("table", { class: "tbl small" },
    h("thead", {}, h("tr", {}, ["locus", "verdict", "class", "conclusion", "tier", "carriers", "placement", "TP53 clade", "note"].map((x) => h("th", {}, x)))),
    h("tbody", {}, ins.map((d) => h("tr", { class: "clickrow", onclick: () => onOpen(d.id) },
      h("td", { class: "mono" }, d.id),
      h("td", {}, (() => { const vp = verdictPill(d); return h("span", { class: `pill verdict ${vp.cls}`, "data-tip": vp.tip }, vp.text); })()),
      h("td", {}, d.class ? h("span", { class: `pill cls el-${elementKey(d.class)}${d.class_reviewer ? " override" : ""}`, "data-tip": d.class_reviewer ? `reviewer class; pipeline: ${d.class_pipeline || "?"}` : "" }, d.class_reviewer ? "✎ " : "", d.class) : ""),
      h("td", { class: "concl-cell" }, d.conclusion || ""),
      h("td", {}, d.tier || ""),
      h("td", { class: "mono small" }, d.carriers.length > 6 ? `${d.carriers.length} colonies` : d.carriers.join(", ")),
      h("td", {}, d.node == null ? h("span", { class: "pill bad" }, "carriers not in tree")
        : d.monophyletic ? `clade of ${d.clade_size}` : h("span", { class: "pill warn", "data-tip": `non-carriers in the MRCA clade: ${d.extra.join(", ")}` }, `not monophyletic (+${d.extra.length})`)),
      h("td", {}, d.in_tp53_clade?.length ? h("span", { class: "pill tp53" }, d.in_tp53_clade.join(", ")) : ""),
      h("td", {}, d.note || "")))));
}

function tp53Table(T) {
  if (!T.tp53.length) return h("div", { class: "muted small" }, "no TP53 variants recorded for this patient (TP53_HSPC_trees/index.tsv)");
  return h("details", {}, h("summary", {}, `TP53 variants (${T.tp53.length})`),
    h("table", { class: "tbl small" },
      h("thead", {}, h("tr", {}, ["variant", "change", "coding", "clade", "tips", "nested in"].map((x) => h("th", {}, x)))),
      h("tbody", {}, T.tp53.map((t) => h("tr", {},
        h("td", { class: "mono" }, t.mutation_id), h("td", {}, t.change), h("td", {}, t.coding ? "yes" : "no"),
        h("td", {}, t.clade_type), h("td", { class: "mono small" }, t.tips.join(", ")), h("td", { class: "small" }, t.nested_in))))),
    h("div", { class: "muted small" }, `source: ${T.tp53[0].source}`));
}
