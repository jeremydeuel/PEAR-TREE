// Small DOM / formatting helpers shared by all views. No dependencies.

const SVGNS = "http://www.w3.org/2000/svg";

function append(el, kids) {
  for (const k of kids.flat(Infinity)) {
    if (k == null || k === false) continue;
    el.append(k instanceof Node ? k : document.createTextNode(String(k)));
  }
  return el;
}

/** HTML element builder: h("div", {class: "x", onclick: fn}, child, ...) */
export function h(tag, attrs = {}, ...kids) {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v == null || v === false) continue;
    if (k.startsWith("on") && typeof v === "function") el.addEventListener(k.slice(2), v);
    else if (k === "dataset") Object.assign(el.dataset, v);
    else if (k === "style" && typeof v === "object") Object.assign(el.style, v);
    else if (k === "html") el.innerHTML = v;
    else el.setAttribute(k, v === true ? "" : v);
  }
  return append(el, kids);
}

/** SVG element builder. */
export function s(tag, attrs = {}, ...kids) {
  const el = document.createElementNS(SVGNS, tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v == null || v === false) continue;
    if (k.startsWith("on") && typeof v === "function") el.addEventListener(k.slice(2), v);
    else el.setAttribute(k, v);
  }
  return append(el, kids);
}

export const isNum = (x) => typeof x === "number" && Number.isFinite(x);
export const fmtInt = (n) => (isNum(n) ? Math.round(n).toLocaleString("en-US") : "–");
export const fmtPct = (x, d = 1) => (isNum(x) ? (x * 100).toFixed(d) + "%" : "–");
export const fmtNum = (x, d = 2) => (isNum(x) ? (Number.isInteger(x) ? String(x) : x.toFixed(d)) : (x == null || x === "" ? "–" : String(x)));
export const fmtSpan = (c, a, b) => (c == null ? "–" : `${c}:${fmtInt(a)}-${fmtInt(b)}`);
export const plainSpan = (c, a, b) => `${c}:${a}-${b}`;
export const strandArrow = (st) => (st === "+" ? "→" : st === "-" ? "←" : "·");
export const strandSym = (st) => (st === "-" ? "−" : st === "+" ? "+" : "?");

/** Short human length: 400 bp, 12.3 kb, 1.2 Mb */
export function fmtLen(n) {
  if (!isNum(n)) return "–";
  const a = Math.abs(n);
  if (a >= 1e6) return (n / 1e6).toFixed(a >= 1e7 ? 1 : 2) + " Mb";
  if (a >= 1e3) return (n / 1e3).toFixed(a >= 1e4 ? 1 : 2).replace(/\.0+$/, "") + " kb";
  return n + " bp";
}

const COMP = { A: "T", C: "G", G: "C", T: "A", N: "N", a: "t", c: "g", g: "c", t: "a", n: "n" };
export const revcomp = (seq) => Array.from(seq || "").reverse().map((c) => COMP[c] || c).join("");

/** Map a RepeatMasker class/family/name to one of a fixed colour keys. */
export function repeatKey(r) {
  let cls = String(r.class || ""), fam = String(r.family || "");
  if (cls.includes("/")) [cls, fam] = cls.split("/");
  const name = String(r.name || "");
  const C = cls.toLowerCase(), F = fam.toLowerCase();
  if (/^sva/i.test(name) || F === "sva" || C === "retroposon") return "SVA";
  if (C === "sine" && F.startsWith("alu")) return "Alu";
  if (/^alu/i.test(name)) return "Alu";
  if (C === "sine") return "SINE";
  if (C === "line" && F.startsWith("l1")) return "L1";
  if (C === "line") return "LINE";
  if (C === "ltr" && /^erv/.test(F) && !F.includes("malr")) return "ERV";
  if (C === "ltr") return "LTR";
  if (C === "dna") return "DNA";
  if (C === "simple_repeat" || C === "low_complexity") return "simple";
  if (C === "satellite") return "satellite";
  return "other";
}
export const REPEAT_KEYS = [
  ["L1", "LINE/L1"], ["LINE", "other LINE"], ["Alu", "SINE/Alu"], ["SINE", "other SINE (MIR…)"],
  ["SVA", "SVA"], ["ERV", "LTR/ERV"], ["LTR", "other LTR (MaLR…)"], ["DNA", "DNA"],
  ["simple", "simple / low cpx"], ["satellite", "satellite"], ["other", "other"],
];

/** Map an element class string (L1, Alu, SVA, ERV, ...) from annotation/RTE to a colour key. */
/** Pill for a review ({verdict, verdict2, second_required, final}): {cls, text, tip}. LINE / ALU / SVA
 *  first-pass TPs need a second sign-off; only TP + TP ("TP ✓✓") is a genuine true positive. */
export function verdictPill(rv) {
  const v = rv?.verdict || "";
  if (!rv?.second_required) return { cls: `v-${v}`, text: v, tip: rv?.note || "" };
  const f = rv.final || "pending";
  const text = { TP: "TP ✓✓", pending: "TP · 2nd?", FP: "TP → FP", unsure: "TP → unsure" }[f] || f;
  const what = { TP: "genuine TP: first review TP, second sign-off TP", pending: "first review TP — awaiting the second sign-off",
    FP: "first review TP, REJECTED (FP) at the second review", unsure: "first review TP, unsure at the second review" }[f] || "";
  return { cls: `v-${f}`, text, tip: [what, rv.note, rv.note2 ? "2nd: " + rv.note2 : ""].filter(Boolean).join("\n") };
}

export function elementKey(name) {
  const n = String(name || "").toUpperCase();
  if (n.startsWith("L1") || n.includes("LINE")) return "L1";
  if (n.startsWith("ALU")) return "Alu";
  if (n.startsWith("SVA")) return "SVA";
  if (n.includes("ERV") || n.includes("LTR")) return "ERV";
  return "other";
}

/** Greedy interval packing into rows. items need start/end; returns row index per item. */
export function pack(items, getStart, getEnd, gap = 0, maxRows = Infinity) {
  const rowsEnd = [];
  const idx = items.map((_, i) => i).sort((a, b) => getStart(items[a]) - getStart(items[b]));
  const out = new Array(items.length);
  for (const i of idx) {
    const st = getStart(items[i]);
    let r = rowsEnd.findIndex((e) => e + gap <= st);
    if (r < 0) {
      if (rowsEnd.length < maxRows) { r = rowsEnd.length; rowsEnd.push(0); }
      else r = rowsEnd.indexOf(Math.min(...rowsEnd));
    }
    rowsEnd[r] = Math.max(rowsEnd[r], getEnd(items[i]));
    out[i] = r;
  }
  return { rows: out, n: rowsEnd.length };
}

/** "nice" tick step for a span covering ~n ticks */
export function niceStep(span, n = 8) {
  const raw = span / n, p = 10 ** Math.floor(Math.log10(raw)), f = raw / p;
  return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * p;
}

export async function copyText(text) {
  try { await navigator.clipboard.writeText(text); return true; }
  catch {
    const ta = h("textarea", { style: { position: "fixed", opacity: 0 } }, text);
    document.body.append(ta); ta.select();
    let ok = false; try { ok = document.execCommand("copy"); } catch { /* ignore */ }
    ta.remove(); return ok;
  }
}

/** A small copy button that copies `text` (string or () => string). */
export function copyBtn(text, label = "copy") {
  const b = h("button", { class: "copy", type: "button", title: "copy to clipboard" }, label);
  b.addEventListener("click", async (e) => {
    e.stopPropagation();
    const ok = await copyText(typeof text === "function" ? text() : text);
    b.textContent = ok ? "copied" : "failed";
    b.classList.add(ok ? "ok" : "bad");
    setTimeout(() => { b.textContent = label; b.classList.remove("ok", "bad"); }, 900);
  });
  return b;
}

// ------------------------------------------------------------------ tooltip
let tipEl = null;
export function initTooltip() {
  tipEl = h("div", { id: "tooltip", role: "tooltip" });
  document.body.append(tipEl);
  const hide = () => { tipEl.style.display = "none"; };
  document.addEventListener("mousemove", (e) => {
    const t = e.target.closest ? e.target.closest("[data-tip]") : null;
    let text = t ? t.getAttribute("data-tip") : null;
    if (t && t._tipFn) text = t._tipFn(e);
    if (!text) return hide();
    tipEl.textContent = text;
    tipEl.style.display = "block";
    const pad = 14, w = tipEl.offsetWidth, hgt = tipEl.offsetHeight;
    let x = e.clientX + pad, y = e.clientY + pad;
    if (x + w > window.innerWidth - 4) x = e.clientX - w - pad;
    if (y + hgt > window.innerHeight - 4) y = e.clientY - hgt - pad;
    tipEl.style.left = Math.max(4, x) + "px";
    tipEl.style.top = Math.max(4, y) + "px";
  });
  document.addEventListener("scroll", hide, true);
}
/** attach a dynamic tooltip function (event) => string */
export function tipFn(el, fn) { el._tipFn = fn; el.setAttribute("data-tip", "1"); return el; }

export function debounce(fn, ms) {
  let t; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); };
}
