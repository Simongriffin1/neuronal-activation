/* Actuator characterisation workbench.
 *
 * Reads the two exported bundles and renders every figure on the page. No
 * dependencies: plain ES module plus hand-built SVG, so the page is one file
 * tree and nothing is recomputed in the browser except group means that are
 * cheap and verifiable against reports/ in the repository.
 *
 * Conventions used throughout:
 *   series 1 (--s1) = wild-type / control, series 2 (--s2) = construct,
 *   series 3 (--s3) = third series where one is needed.
 *   Text never wears a series colour; identity is carried by a mark beside it.
 */

const NS = "http://www.w3.org/2000/svg";
const INTENSITIES = [0, 3, 6, 9, 12, 15];
const GENES = ["TRPC1", "TRPP2", "TRPM4"];
const SERIES = { control: "var(--s1)", treated: "var(--s2)", third: "var(--s3)" };

let A = null; // analysis.json
let T = null; // traces.json

/* ------------------------------------------------------------------ utils */

const $ = (sel, root = document) => root.querySelector(sel);
const $$ = (sel, root = document) => Array.from(root.querySelectorAll(sel));

function el(name, attrs = {}, text) {
  const n = document.createElementNS(NS, name);
  for (const [k, v] of Object.entries(attrs)) if (v !== undefined && v !== null) n.setAttribute(k, v);
  if (text !== undefined) n.textContent = text;
  return n;
}

function h(name, attrs = {}, ...kids) {
  const n = document.createElement(name);
  for (const [k, v] of Object.entries(attrs)) {
    if (v === undefined || v === null) continue;
    if (k === "class") n.className = v;
    else if (k === "html") n.innerHTML = v;
    else if (k.startsWith("on") && typeof v === "function") n.addEventListener(k.slice(2), v);
    else n.setAttribute(k, v);
  }
  for (const kid of kids.flat()) {
    if (kid === null || kid === undefined || kid === false) continue;
    n.append(kid.nodeType ? kid : document.createTextNode(String(kid)));
  }
  return n;
}

const isNum = (x) => typeof x === "number" && Number.isFinite(x);
const mean = (xs) => (xs.length ? xs.reduce((a, b) => a + b, 0) / xs.length : NaN);

function fmt(x, nd = 2) {
  if (!isNum(x)) return "—";
  return x.toFixed(nd);
}

function fmtP(p) {
  if (!isNum(p)) return "—";
  if (p < 1e-4) return p.toExponential(1).replace("e-", " × 10⁻").replace("+", "");
  return p.toFixed(p < 0.01 ? 4 : 3);
}

function pct(x, nd = 0) {
  return isNum(x) ? `${(100 * x).toFixed(nd)}%` : "—";
}

function niceTicks(lo, hi, count = 5) {
  if (!(hi > lo)) return [lo];
  const raw = (hi - lo) / count;
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const norm = raw / mag;
  const step = (norm >= 7.5 ? 10 : norm >= 3.5 ? 5 : norm >= 1.5 ? 2 : 1) * mag;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) {
    out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  }
  return out;
}

const scale = (d0, d1, r0, r1) => (v) => (d1 === d0 ? r0 : r0 + ((v - d0) / (d1 - d0)) * (r1 - r0));

/* ---------------------------------------------------------------- tooltip */

const tip = $("#tooltip");

function showTip(evt, title, rows) {
  tip.innerHTML = "";
  tip.append(h("div", { class: "tt-title" }, title));
  for (const [k, v] of rows) {
    tip.append(h("div", { class: "tt-row" }, h("span", {}, k), h("span", {}, v)));
  }
  tip.classList.add("on");
  moveTip(evt);
}

function moveTip(evt) {
  const pad = 14;
  const r = tip.getBoundingClientRect();
  let x = evt.clientX + pad;
  let y = evt.clientY + pad;
  if (x + r.width > window.innerWidth - 8) x = evt.clientX - r.width - pad;
  if (y + r.height > window.innerHeight - 8) y = evt.clientY - r.height - pad;
  tip.style.left = `${Math.max(8, x)}px`;
  tip.style.top = `${Math.max(8, y)}px`;
}

function hideTip() {
  tip.classList.remove("on");
}

function hoverable(node, title, rows) {
  node.addEventListener("mouseenter", (e) => showTip(e, title, rows));
  node.addEventListener("mousemove", moveTip);
  node.addEventListener("mouseleave", hideTip);
}

/* ------------------------------------------------------------ chart frame */

/** A chart frame with axes, grid and plot-area scales. */
function frame({ w = 620, hgt = 300, m = { t: 14, r: 18, b: 40, l: 52 }, x, y, xTicks, yTicks, xLabel, yLabel, xFormat = (v) => String(v), yFormat = (v) => String(v), xBand = false }) {
  const svg = el("svg", { viewBox: `0 0 ${w} ${hgt}`, role: "img" });
  const iw = w - m.l - m.r;
  const ih = hgt - m.t - m.b;
  const sx = xBand ? null : scale(x[0], x[1], m.l, m.l + iw);
  const sy = scale(y[0], y[1], m.t + ih, m.t);
  const g = el("g");
  svg.append(g);

  for (const tv of yTicks ?? niceTicks(y[0], y[1])) {
    const py = sy(tv);
    g.append(el("line", { class: "grid-line", x1: m.l, x2: m.l + iw, y1: py, y2: py }));
    g.append(el("text", { class: "tick", x: m.l - 8, y: py + 3.5, "text-anchor": "end" }, yFormat(tv)));
  }
  g.append(el("line", { class: "ax-line", x1: m.l, x2: m.l + iw, y1: sy(Math.max(y[0], Math.min(0, y[1]))), y2: sy(Math.max(y[0], Math.min(0, y[1]))) }));

  if (!xBand) {
    for (const tv of xTicks ?? niceTicks(x[0], x[1])) {
      g.append(el("text", { class: "tick", x: sx(tv), y: m.t + ih + 18, "text-anchor": "middle" }, xFormat(tv)));
    }
  }
  if (xLabel) g.append(el("text", { class: "axis-title", x: m.l + iw / 2, y: hgt - 4, "text-anchor": "middle" }, xLabel));
  if (yLabel) g.append(el("text", { class: "axis-title", x: 0, y: 0, transform: `translate(11 ${m.t + ih / 2}) rotate(-90)`, "text-anchor": "middle" }, yLabel));

  return { svg, g, sx, sy, m, iw, ih, w, hgt };
}

function figure(svg, caption) {
  return h("figure", {}, svg, caption ? h("figcaption", { html: caption }) : null);
}

function legend(node, items) {
  node.innerHTML = "";
  for (const [label, color] of items) {
    node.append(h("span", { class: "key" },
      h("span", { class: "swatch", style: `background:${color}` }),
      h("span", {}, label)));
  }
}

/* ------------------------------------------------------------ data access */

const condByFile = new Map();
const condsByPanel = new Map();

function indexData() {
  for (const c of A.conditions) {
    condByFile.set(c.file, c);
    if (!condsByPanel.has(c.panel)) condsByPanel.set(c.panel, []);
    condsByPanel.get(c.panel).push(c);
  }
  for (const list of condsByPanel.values()) {
    list.sort((a, b) => (a.intensity ?? 0) - (b.intensity ?? 0) || a.arm.localeCompare(b.arm));
  }
}

const dishesOf = (c) => c.dish_ids.map((i) => A.dishes[i]).filter(Boolean);

function condition(panel, arm, intensity = null) {
  return (condsByPanel.get(panel) || []).find(
    (c) => c.arm === arm && (intensity === null || c.intensity === intensity));
}

/** Stimulus-level rate of a per-stimulus boolean, pooled over a condition's dishes. */
function stimRate(c, key) {
  const vals = [];
  for (const d of dishesOf(c)) for (const s of d.stimuli || []) vals.push(s[key] ? 1 : 0);
  return vals.length ? mean(vals) : NaN;
}

const day4For = (gene, intensity) =>
  (A.day4.h2_per_condition || []).find((r) => r.gene === gene && r.intensity === intensity);

const isOE = (panel) => panel.endsWith(" OE");

/* --------------------------------------------------------- 00 provenance */

function renderProvenance() {
  let trials = 0;
  for (const d of Object.values(A.dishes)) trials += (d.stimuli || []).length;
  $("#pv-dishes").textContent = A.meta.n_dishes;
  $("#pv-conds").textContent = A.meta.n_conditions;
  $("#pv-trials").textContent = trials.toLocaleString("en-GB");
}

/* ----------------------------------------------------------- 02 scorecard */

/** One row per manipulation, read at the strongest stimulus for OE panels. */
function scorecardRows() {
  const rows = [];
  for (const panel of condsByPanel.keys()) {
    const oe = isOE(panel) && GENES.includes(panel.split(" ")[0]);
    const intensity = oe ? 15 : null;
    const t = condition(panel, "treated", intensity);
    const c = condition(panel, "control", intensity);
    if (!t || !c) continue;
    const gene = panel.split(" ")[0];
    const d4 = oe ? day4For(gene, 15) : null;
    const thr = (A.thresholds || []).find((x) => x.gene === gene);
    const flags = [...dishesOf(t), ...dishesOf(c)]
      .reduce((n, d) => n + (d.qc.flags.length ? 1 : 0), 0);
    const dupes = [...dishesOf(t), ...dishesOf(c)]
      .reduce((n, d) => n + (d.qc.duplicate_of.length ? 1 : 0), 0);
    rows.push({
      panel,
      kind: panel === "TRPV1 OE" ? "Negative control" : isOE(panel) ? "Overexpression, 15 W/cm²" : "CRISPR knock-down",
      nT: t.n_dishes, nTu: t.n_unique, nC: c.n_dishes, nCu: c.n_unique,
      aucT: t.mean_auc, semT: t.sem_auc, aucC: c.mean_auc, semC: c.sem_auc,
      fold: isNum(t.mean_auc) && isNum(c.mean_auc) && c.mean_auc > 1 ? t.mean_auc / c.mean_auc : NaN,
      ampEst: d4 ? Math.exp(d4.amplitude.estimate) : NaN,
      ampLo: d4 ? Math.exp(d4.amplitude.ci_lo) : NaN,
      ampHi: d4 ? Math.exp(d4.amplitude.ci_hi) : NaN,
      relT: t.timelocked_response_probability,
      relC: c.timelocked_response_probability,
      relEst: d4 ? d4.reliability.estimate
        : (isNum(t.timelocked_response_probability) && isNum(c.timelocked_response_probability)
          ? t.timelocked_response_probability - c.timelocked_response_probability : NaN),
      relLo: d4 ? d4.reliability.ci_lo : NaN,
      relHi: d4 ? d4.reliability.ci_hi : NaN,
      threshold: oe && thr ? thr.description.replace(" W/cm2", " W/cm²") : "—",
      flags, dupes,
      files: [t.file, c.file],
    });
  }
  rows.sort((a, b) => (isOE(b.panel) ? 1 : 0) - (isOE(a.panel) ? 1 : 0) || a.panel.localeCompare(b.panel));
  return rows;
}

const SCORE_COLS = [
  { key: "panel", label: "Manipulation", align: "left" },
  { key: "kind", label: "Comparison", align: "left" },
  { key: "nT", label: "n dishes" },
  { key: "aucT", label: "AUC construct" },
  { key: "aucC", label: "AUC control" },
  { key: "ampEst", label: "Amplitude ratio" },
  { key: "relEst", label: "Δ reliability" },
  { key: "threshold", label: "Detection threshold", align: "left" },
  { key: "flags", label: "QC" },
];

let scoreSort = { key: "ampEst", dir: -1 };

function renderScorecard() {
  const rows = scorecardRows();
  const table = $("#scorecard-table");
  const thead = $("thead", table);
  const tbody = $("tbody", table);

  thead.innerHTML = "";
  const tr = h("tr");
  for (const col of SCORE_COLS) {
    const active = scoreSort.key === col.key;
    tr.append(h("th", {
      class: "sortable",
      scope: "col",
      "aria-sort": active ? (scoreSort.dir === 1 ? "ascending" : "descending") : "none",
      style: col.align === "left" ? "text-align:left" : null,
      onclick: () => {
        scoreSort = scoreSort.key === col.key ? { key: col.key, dir: -scoreSort.dir } : { key: col.key, dir: -1 };
        renderScorecard();
      },
    }, active ? `${col.label} ${scoreSort.dir === 1 ? "▲" : "▼"}` : col.label));
  }
  thead.append(tr);

  const sorted = rows.slice().sort((a, b) => {
    const x = a[scoreSort.key], y = b[scoreSort.key];
    if (typeof x === "string" || typeof y === "string") {
      return String(x).localeCompare(String(y)) * scoreSort.dir;
    }
    const xa = isNum(x) ? x : -Infinity, ya = isNum(y) ? y : -Infinity;
    return (xa - ya) * scoreSort.dir;
  });

  tbody.innerHTML = "";
  for (const r of sorted) {
    const relSig = isNum(r.relLo) && isNum(r.relHi) && (r.relLo > 0 || r.relHi < 0);
    const ampSig = isNum(r.ampLo) && isNum(r.ampHi) && (r.ampLo > 1 || r.ampHi < 1);
    const row = h("tr", {},
      h("td", {}, h("b", { style: "font-weight:600" }, r.panel)),
      h("td", { class: "ci", style: "text-align:left" }, r.kind),
      h("td", {},
        h("span", { class: "num" }, `${r.nT} / ${r.nC}`),
        r.nTu < r.nT || r.nCu < r.nC
          ? h("div", { class: "ci" }, `${r.nTu} / ${r.nCu} unique`) : null),
      h("td", {},
        h("span", { class: "num" }, fmt(r.aucT, 1)),
        isNum(r.semT) ? h("div", { class: "ci num" }, `± ${fmt(r.semT, 1)}`) : null),
      h("td", {},
        h("span", { class: "num" }, fmt(r.aucC, 1)),
        isNum(r.semC) ? h("div", { class: "ci num" }, `± ${fmt(r.semC, 1)}`) : null),
      h("td", {},
        h("span", { class: "num" }, isNum(r.ampEst) ? `${fmt(r.ampEst, 2)}×` : (isNum(r.fold) ? `${fmt(r.fold, 2)}×` : "—")),
        isNum(r.ampLo)
          ? h("div", { class: "ci num" }, `${fmt(r.ampLo, 2)}–${fmt(r.ampHi, 2)}`)
          : h("div", { class: "ci" }, "no interval")),
      h("td", {},
        h("span", { class: "num" }, isNum(r.relEst) ? (r.relEst >= 0 ? "+" : "−") + fmt(Math.abs(r.relEst), 3) : "—"),
        isNum(r.relLo)
          ? h("div", { class: "ci num" }, `${fmt(r.relLo, 2)} to ${fmt(r.relHi, 2)}`)
          : h("div", { class: "ci" }, "no interval")),
      h("td", { style: "text-align:left" }, r.threshold),
      h("td", {}, r.flags || r.dupes
        ? h("span", {
          class: `pill ${r.dupes ? "bad" : "warn"}`,
          title: `${r.flags} dish(es) with a QC flag, ${r.dupes} duplicated`,
        }, h("span", { class: "dot" }), r.dupes ? `${r.dupes} duplicate` : `${r.flags} flagged`)
        : h("span", { class: "pill ok" }, h("span", { class: "dot" }), "clean")),
    );
    if (ampSig) row.firstChild.append(h("span", { class: "ci" }, " ·amplitude ↑"));
    if (relSig) row.firstChild.append(h("span", { class: "ci" }, r.relEst > 0 ? " ·reliability ↑" : " ·reliability ↓"));
    tbody.append(row);
  }
  return rows;
}

/* --------------------------------------------------- 03 dissociation plot */

function dissocPoints() {
  return (A.day4.h2_per_condition || []).map((r) => ({
    gene: r.gene,
    intensity: r.intensity,
    x: r.amplitude.estimate, xlo: r.amplitude.ci_lo, xhi: r.amplitude.ci_hi, xp: r.amplitude.p_boot,
    y: r.reliability.estimate, ylo: r.reliability.ci_lo, yhi: r.reliability.ci_hi, yp: r.reliability.p_boot,
  })).sort((a, b) => GENES.indexOf(a.gene) - GENES.indexOf(b.gene) || a.intensity - b.intensity);
}

const geneColor = (gene) => [SERIES.control, SERIES.treated, SERIES.third][GENES.indexOf(gene)] || "var(--ink-dim)";

const GENE_SHAPE = { TRPC1: "circle", TRPP2: "square", TRPM4: "triangle" };

/** A mark with a shape per series, so identity survives colour-blind viewing. */
function marker(shape, cx, cy, r, fill) {
  const common = { fill, stroke: "var(--panel)", "stroke-width": 2 };
  if (shape === "square") return el("rect", { ...common, x: cx - r, y: cy - r, width: 2 * r, height: 2 * r, rx: 1.5 });
  if (shape === "triangle") {
    const k = r * 1.25;
    return el("path", { ...common, d: `M${cx} ${cy - k}L${cx + k} ${cy + k * 0.8}L${cx - k} ${cy + k * 0.8}Z`, "stroke-linejoin": "round" });
  }
  return el("circle", { ...common, cx, cy, r });
}

function renderDissociation() {
  const pts = dissocPoints();
  legend($("#diss-legend"), GENES.map((g) => [`${g} OE`, geneColor(g)]));
  // Shape keys beside the colour swatches.
  for (const [i, node] of Array.from($("#diss-legend").children).entries()) {
    const sw = node.querySelector(".swatch");
    if (GENE_SHAPE[GENES[i]] === "square") sw.style.borderRadius = "2px";
    if (GENE_SHAPE[GENES[i]] === "triangle") {
      sw.style.background = "transparent";
      sw.style.clipPath = "polygon(50% 0, 100% 100%, 0 100%)";
      sw.style.backgroundColor = geneColor(GENES[i]);
    }
    if (GENE_SHAPE[GENES[i]] === "circle") sw.style.borderRadius = "50%";
  }

  // Domain is set by the estimates, not by the widest interval: one TRPM4
  // interval runs to +4.5 in log units and would squash everything else.
  // Whiskers that leave the frame are drawn to the edge and capped with a
  // chevron, and the caption says so.
  const est = pts.map((p) => p.x);
  const xd = [Math.min(-0.3, Math.min(...est) - 0.2), Math.max(...est) + 0.45];
  const ys = pts.flatMap((p) => [p.ylo, p.yhi]).filter(isNum);
  const yd = [Math.min(...ys) - 0.06, Math.max(...ys) + 0.1];

  const f = frame({
    w: 660, hgt: 390, m: { t: 18, r: 24, b: 48, l: 64 },
    x: xd, y: yd,
    xLabel: "amplitude gain  log(construct AUC / control AUC)",
    yLabel: "change in per-trial reliability",
    xFormat: (v) => v.toFixed(1), yFormat: (v) => v.toFixed(2),
  });
  const clampX = (v) => Math.max(xd[0], Math.min(xd[1], v));

  f.g.append(el("line", { class: "ax-line", x1: f.sx(0), x2: f.sx(0), y1: f.m.t, y2: f.m.t + f.ih, "stroke-dasharray": "3 3" }));
  f.g.append(el("line", { class: "ax-line", x1: f.m.l, x2: f.m.l + f.iw, y1: f.sy(0), y2: f.sy(0) }));
  f.g.append(el("text", { class: "tick", x: f.m.l + f.iw - 2, y: f.sy(0) + 16, "text-anchor": "end" }, "no change in reliability"));
  f.g.append(el("text", { class: "tick", x: f.sx(0) + 5, y: f.m.t + 11 }, "no change in amplitude"));

  for (const p of pts) {
    const col = geneColor(p.gene);
    const cx = f.sx(p.x), cy = f.sy(p.y);
    const g = el("g");
    const x0 = f.sx(clampX(p.xlo)), x1 = f.sx(clampX(p.xhi));
    g.append(el("line", { x1: x0, x2: x1, y1: cy, y2: cy, stroke: col, "stroke-width": 2, opacity: .4 }));
    if (p.xhi > xd[1]) {
      g.append(el("path", { d: `M${x1 - 5} ${cy - 4}L${x1} ${cy}L${x1 - 5} ${cy + 4}`, fill: "none", stroke: col, "stroke-width": 2, opacity: .6 }));
    }
    g.append(el("line", { x1: cx, x2: cx, y1: f.sy(p.ylo), y2: f.sy(p.yhi), stroke: col, "stroke-width": 2, opacity: .4 }));
    g.append(marker(GENE_SHAPE[p.gene], cx, cy, 5, col));
    hoverable(g, `${p.gene} OE at ${p.intensity} W/cm²`, [
      ["amplitude ratio", `${Math.exp(p.x).toFixed(2)}×`],
      ["95% CI", `${Math.exp(p.xlo).toFixed(2)}–${Math.exp(p.xhi).toFixed(2)}×`],
      ["Δ reliability", (p.y >= 0 ? "+" : "−") + Math.abs(p.y).toFixed(3)],
      ["95% CI", `${p.ylo.toFixed(2)} to ${p.yhi.toFixed(2)}`],
      ["p (bootstrap)", fmtP(p.yp)],
    ]);
    f.g.append(g);
  }

  // Direct labels only where they can be read: each series on its rightmost
  // point, and the three marks whose reliability interval excludes zero.
  const labelled = new Set();
  const place = (p, text, dy) => {
    f.g.append(el("text", {
      class: "mark-label", x: f.sx(p.x) + 10, y: f.sy(p.y) + dy, fill: "var(--ink-dim)",
    }, text));
  };
  for (const gene of GENES) {
    const gp = pts.filter((q) => q.gene === gene);
    const p = gp.reduce((a, b) => (b.x > a.x ? b : a), gp[0]);
    place(p, `${gene} OE`, gene === "TRPP2" ? 20 : 4);
    labelled.add(p);
  }
  for (const p of pts) {
    if (labelled.has(p) || !(p.ylo > 0 || p.yhi < 0)) continue;
    place(p, `${p.gene} ${p.intensity} W/cm²`, p.y < 0 ? 16 : -8);
    labelled.add(p);
  }

  $("#diss-chart").replaceChildren(f.svg);

  // Table view — the relief the palette validator's contrast warning requires.
  const tbl = h("table", {},
    h("thead", {}, h("tr", {},
      h("th", { scope: "col", style: "text-align:left" }, "Construct"),
      h("th", { scope: "col" }, "W/cm²"),
      h("th", { scope: "col" }, "Amplitude ratio"),
      h("th", { scope: "col" }, "95% CI"),
      h("th", { scope: "col" }, "p"),
      h("th", { scope: "col" }, "Δ reliability"),
      h("th", { scope: "col" }, "95% CI"),
      h("th", { scope: "col" }, "p"))),
    h("tbody", {}, pts.map((p) => h("tr", {},
      h("td", {}, h("span", { class: "swatch", style: `background:${geneColor(p.gene)};display:inline-block;margin-right:7px;vertical-align:middle` }), `${p.gene} OE`),
      h("td", { class: "num" }, p.intensity),
      h("td", { class: "num" }, `${Math.exp(p.x).toFixed(2)}×`),
      h("td", { class: "num ci" }, `${Math.exp(p.xlo).toFixed(2)}–${Math.exp(p.xhi).toFixed(2)}`),
      h("td", { class: "num" }, fmtP(p.xp)),
      h("td", { class: "num" }, (p.y >= 0 ? "+" : "−") + Math.abs(p.y).toFixed(3)),
      h("td", { class: "num ci" }, `${p.ylo.toFixed(2)} to ${p.yhi.toFixed(2)}`),
      h("td", { class: "num" }, fmtP(p.yp))))));
  $("#diss-table").replaceChildren(h("div", { class: "tbl-scroll" }, tbl));
  $("#diss-chart").append(h("p", { class: "ci", style: "margin:8px 0 0" },
    "Hover a mark for its construct, intensity and intervals; the table view lists every value. "
    + "A horizontal interval that runs past the frame is capped with a chevron — TRPM4 at 3 W/cm² "
    + "reaches +4.5 in log units, and plotting it in full would compress every other mark."));

  for (const b of $$("#dissociation [data-view]")) {
    b.addEventListener("click", () => {
      const view = b.dataset.view;
      for (const o of $$("#dissociation [data-view]")) o.setAttribute("aria-pressed", String(o === b));
      $("#diss-chart").hidden = view !== "chart";
      $("#diss-table").hidden = view !== "table";
    });
  }
  return pts;
}

/* ------------------------------------------------------- 04 dose-response */

function renderDose() {
  legend($("#dose-legend"), [["Wild type", SERIES.control], ["Construct", SERIES.treated]]);
  const host = $("#dose-charts");
  host.innerHTML = "";

  const all = (A.dose_response || []).flatMap((s) => s.means.map((m, i) => m + (s.sems[i] || 0)).concat(s.means.map((m, i) => m - (s.sems[i] || 0))));
  const yd = [Math.min(-6, Math.min(...all) - 4), Math.max(...all) + 6];

  for (const gene of GENES) {
    const t = (A.dose_response || []).find((s) => s.gene === gene && s.arm === "treated");
    const c = (A.dose_response || []).find((s) => s.gene === gene && s.arm === "control");
    if (!t) continue;
    const f = frame({
      w: 420, hgt: 300, m: { t: 26, r: 56, b: 42, l: 50 },
      x: [0, 15], y: yd, xTicks: INTENSITIES,
      xLabel: "intensity  W/cm²", yLabel: "mean AUC  %ΔF/F·s",
      yFormat: (v) => v.toFixed(0),
    });

    f.g.append(el("text", { class: "mark-label", x: f.m.l, y: 14, fill: "var(--ink)" }, `${gene} OE`));
    // Sham marker: the 0 W/cm² column is not a dose.
    f.g.append(el("line", { class: "grid-line", x1: f.sx(1.5), x2: f.sx(1.5), y1: f.m.t, y2: f.m.t + f.ih, "stroke-dasharray": "2 4" }));
    f.g.append(el("text", { class: "tick", x: f.sx(0), y: f.m.t + f.ih + 32, "text-anchor": "middle" }, "sham"));

    for (const [s, col, label] of [[c, SERIES.control, "WT"], [t, SERIES.treated, gene]]) {
      if (!s) continue;
      const pts = s.intensities.map((iv, i) => [f.sx(iv), f.sy(s.means[i])]);
      f.g.append(el("path", {
        d: pts.map((p, i) => `${i ? "L" : "M"}${p[0].toFixed(1)} ${p[1].toFixed(1)}`).join(" "),
        fill: "none", stroke: col, "stroke-width": 2, "stroke-linejoin": "round",
      }));
      s.intensities.forEach((iv, i) => {
        const m = s.means[i], se = s.sems[i];
        const g = el("g");
        if (isNum(se)) {
          g.append(el("line", { x1: f.sx(iv), x2: f.sx(iv), y1: f.sy(m - se), y2: f.sy(m + se), stroke: col, "stroke-width": 2, opacity: .5 }));
        }
        g.append(el("circle", { cx: f.sx(iv), cy: f.sy(m), r: 4.5, fill: col, stroke: "var(--panel)", "stroke-width": 2 }));
        hoverable(g, `${label === "WT" ? "Wild type" : `${gene} OE`} at ${iv} W/cm²`, [
          ["mean AUC", fmt(m, 1)], ["SEM", fmt(se, 1)], ["dishes", s.n[i]],
          ...(iv === 0 ? [["note", "sham, no ultrasound"]] : []),
        ]);
        f.g.append(g);
      });
      const lastY = f.sy(s.means[s.means.length - 1]);
      f.g.append(el("text", {
        class: "mark-label", x: f.m.l + f.iw + 6, y: lastY + 4, fill: "var(--ink-dim)",
      }, label));
    }

    const thr = (A.thresholds || []).find((x) => x.gene === gene);
    host.append(figure(f.svg,
      `Monotone in intensity (Spearman ρ = ${fmt(t.spearman_rho, 2)}, p = ${fmtP(t.spearman_p)}). ` +
      `Detection threshold ${thr ? thr.description.replace(" W/cm2", " W/cm²") : "—"}. ` +
      `I₅₀ outside the tested range in ${pct(1 - (t.i50_identifiable ?? 0))} of bootstrap replicates.`));
  }
}

/* --------------------------------------------------------- 05 detectors */

const RULES = [
  { key: "naive", label: "Naive: peak > baseline + 3 SD", get: (c) => stimRate(c, "responded_naive") },
  { key: "sustained", label: "Sustained: ≥ 150 ms above 3 SD", get: (c) => stimRate(c, "responded") },
  { key: "timelocked", label: "Time-locked against a within-dish null", get: (c) => c.timelocked_response_probability },
];

function renderDetectors() {
  legend($("#det-legend"), [["Construct, pooled", SERIES.treated], ["Wild type, pooled", SERIES.control]]);
  const host = $("#det-charts");
  host.innerHTML = "";

  for (const rule of RULES) {
    const f = frame({
      w: 420, hgt: 300, m: { t: 26, r: 18, b: 52, l: 50 },
      x: [0, 1], y: [0, 1], yTicks: [0, 0.25, 0.5, 0.75, 1],
      xBand: true, yLabel: "stimuli called a response",
      yFormat: (v) => v.toFixed(2),
    });
    f.g.append(el("text", { class: "mark-label", x: f.m.l, y: 14, fill: "var(--ink)" }, rule.label));

    const bandW = f.iw / INTENSITIES.length;
    const barW = Math.min(14, (bandW - 10) / 2);

    INTENSITIES.forEach((iv, bi) => {
      const x0 = f.m.l + bi * bandW;
      f.g.append(el("text", {
        class: "tick", x: x0 + bandW / 2, y: f.m.t + f.ih + 16, "text-anchor": "middle",
      }, String(iv)));
      if (iv === 0) {
        f.g.append(el("text", {
          class: "tick", x: x0 + bandW / 2, y: f.m.t + f.ih + 30, "text-anchor": "middle",
        }, "sham"));
      }
      [["control", SERIES.control], ["treated", SERIES.treated]].forEach(([arm, col], ai) => {
        const vals = GENES.map((g) => condition(`${g} OE`, arm, iv)).filter(Boolean).map(rule.get).filter(isNum);
        if (!vals.length) return;
        const v = mean(vals);
        const bx = x0 + bandW / 2 - barW - 1 + ai * (barW + 2);
        const by = f.sy(v);
        const g = el("g");
        g.append(el("path", {
          d: roundedTop(bx, by, barW, f.sy(0) - by, 4),
          fill: col, stroke: "var(--panel)", "stroke-width": 1,
        }));
        hoverable(g, `${arm === "treated" ? "Construct" : "Wild type"} at ${iv} W/cm²`, [
          ["rule", rule.label], ["rate", pct(v, 1)],
          ["constructs pooled", vals.length],
          ...(iv === 0 ? [["note", "no ultrasound: every call is false"]] : []),
        ]);
        f.g.append(g);
        // Selective labels only: the sham pair, which is what the figure is
        // about. Every other value is on hover and in the exported table.
        if (iv === 0) {
          f.g.append(el("text", {
            class: "tick", x: bx + barW / 2, y: by - 6, "text-anchor": "middle", fill: "var(--ink-dim)",
          }, v.toFixed(2)));
        }
      });
    });

    if (rule.key === "timelocked") {
      f.g.append(el("line", {
        x1: f.m.l, x2: f.m.l + f.iw, y1: f.sy(0.05), y2: f.sy(0.05),
        stroke: "var(--ink-faint)", "stroke-width": 1, "stroke-dasharray": "4 3",
      }));
      f.g.append(el("text", { class: "tick", x: f.m.l + f.iw, y: f.m.t + 24, "text-anchor": "end" }, "dashed line: nominal 0.05"));
    }
    f.g.append(el("text", { class: "axis-title", x: f.m.l + f.iw / 2, y: f.hgt - 4, "text-anchor": "middle" }, "intensity  W/cm²"));

    const sham = mean(GENES.flatMap((g) => ["control", "treated"].map((a) => condition(`${g} OE`, a, 0)).filter(Boolean).map(rule.get).filter(isNum)));
    host.append(figure(f.svg,
      `<b>${pct(sham, 0)}</b> of sham stimuli are called responses under this rule. ` +
      (rule.key === "timelocked"
        ? "Each stimulus is compared against windows from the same dish, away from any stimulus."
        : "No ultrasound is delivered at 0 W/cm², so that rate is the rule's false-positive rate.")));
  }
}

function roundedTop(x, y, w, hgt, r) {
  const rr = Math.min(r, w / 2, Math.max(hgt, 0));
  if (hgt <= 0.5) return `M${x} ${y}h${w}`;
  return `M${x} ${y + hgt}V${y + rr}a${rr} ${rr} 0 0 1 ${rr} ${-rr}h${w - 2 * rr}a${rr} ${rr} 0 0 1 ${rr} ${rr}V${y + hgt}Z`;
}

/* --------------------------------------------------------- 06 explorer */

const state = { panel: "TRPC1 OE", file: null, dish: null };

function condLabel(c) {
  const arm = c.arm === "treated" ? "construct" : "WT";
  return c.intensity === null ? arm : `${arm} ${c.intensity}`;
}

function renderExplorer() {
  const panels = Array.from(condsByPanel.keys())
    .sort((a, b) => (isOE(b) ? 1 : 0) - (isOE(a) ? 1 : 0) || a.localeCompare(b));
  const pNode = $("#exp-panel");
  pNode.innerHTML = "";
  for (const p of panels) {
    pNode.append(h("button", {
      type: "button", "aria-pressed": String(p === state.panel),
      onclick: () => { state.panel = p; state.file = null; state.dish = null; renderExplorer(); },
    }, p));
  }

  const conds = condsByPanel.get(state.panel) || [];
  if (!state.file || !conds.some((c) => c.file === state.file)) {
    state.file = (conds.find((c) => c.arm === "treated" && (c.intensity === null || c.intensity === 15)) || conds[0]).file;
    state.dish = null;
  }
  const cNode = $("#exp-cond");
  cNode.innerHTML = "";
  for (const c of conds) {
    cNode.append(h("button", {
      type: "button", "aria-pressed": String(c.file === state.file),
      title: c.file,
      onclick: () => { state.file = c.file; state.dish = null; renderExplorer(); },
    }, condLabel(c)));
  }

  const cond = condByFile.get(state.file);
  const dishes = dishesOf(cond);
  $("#exp-title").textContent = cond.file;
  $("#exp-hint").textContent =
    `${cond.n_dishes} dish${cond.n_dishes === 1 ? "" : "es"}` +
    (cond.n_unique < cond.n_dishes ? `, ${cond.n_unique} unique` : "") +
    (cond.intensity !== null ? ` · ${cond.intensity} W/cm²` : "") +
    (cond.is_sham ? " · sham" : "");

  if (!state.dish || !dishes.some((d) => d.id === state.dish)) state.dish = dishes[0]?.id ?? null;

  const list = $("#dish-list");
  list.innerHTML = "";
  for (const d of dishes) {
    const bad = d.qc.duplicate_of.length ? "bad" : d.qc.flags.length ? "warn" : null;
    list.append(h("button", {
      type: "button", class: "dish-row", "aria-current": String(d.id === state.dish),
      onclick: () => { state.dish = d.id; renderDishDetail(); },
    },
      h("span", { class: "dish-name" }, d.variable),
      bad ? h("span", { class: `pill ${bad}` }, h("span", { class: "dot" }), d.qc.duplicate_of.length ? "duplicate" : d.qc.flags[0]) : null,
      h("span", { class: "dish-meta" }, `AUC ${fmt(d.summary?.mean_auc, 1)}`)));
  }
  renderDishDetail();
}

function gotoDish(id) {
  const d = A.dishes[id];
  if (!d) return;
  const cond = A.conditions.find((c) => c.dish_ids.includes(id));
  if (cond) { state.panel = cond.panel; state.file = cond.file; }
  state.dish = id;
  renderExplorer();
  $("#explorer").scrollIntoView({ behavior: "smooth", block: "start" });
}

function renderDishDetail() {
  const host = $("#dish-detail");
  const d = A.dishes[state.dish];
  if (!d) { host.replaceChildren(h("div", { class: "loading" }, "No recording selected.")); return; }
  const tr = T[d.id];
  const cond = A.conditions.find((c) => c.dish_ids.includes(d.id));

  const head = h("div", { class: "detail-head" },
    h("h3", {}, d.id),
    h("span", { class: "ci" }, `${d.n_samples.toLocaleString("en-GB")} samples · ${fmt(d.fs_hz, 0)} Hz · ${fmt(d.duration_s, 0)} s · ${d.stim_times.length} stimuli`));

  const flags = h("div", { class: "flags" },
    d.qc.flags.length
      ? d.qc.flags.map((fl) => h("span", { class: "pill warn" }, h("span", { class: "dot" }), fl))
      : h("span", { class: "pill ok" }, h("span", { class: "dot" }), "no QC flags"),
    ...d.qc.duplicate_of.map((other) => h("button", {
      type: "button", class: "pill bad", style: "cursor:pointer;background:transparent",
      onclick: () => gotoDish(other),
    }, h("span", { class: "dot" }), `identical to ${other.split("::").pop()} in ${other.split("::")[0].split("/").pop()}`)));

  const s = d.summary || {};
  const metrics = h("div", { class: "metric-grid" },
    metric("mean AUC", fmt(s.mean_auc, 1), "%ΔF/F·s"),
    metric("mean peak", fmt(s.mean_peak, 1), "%ΔF/F"),
    metric("onset, 20% of peak", fmt(s.mean_latency_frac, 2), "s"),
    metric("onset, 3 SD", fmt(s.mean_latency, 2), "s"),
    metric("P(response)", fmt(d.timelocked?.response_probability, 2), "time-locked"),
    metric("P(response)", fmt(s.naive_response_probability, 2), "naive rule"),
    metric("baseline SD", fmt(d.qc.baseline_sd, 2), "%ΔF/F"),
    metric("spontaneous", fmt(d.baseline?.event_rate_per_min, 1), "events/min"));

  host.replaceChildren(head, flags, traceChart(d, tr), metrics, stimTable(d),
    h("p", { class: "ci", style: "margin:14px 0 0" },
      `Trace drawn at ${A.meta.trace_export_hz} Hz, downsampled from the deposited ${A.meta.native_hz} Hz; `
      + `all metrics are computed at the native rate. `
      + (cond ? `Condition ${cond.file}${cond.is_sham ? " — sham, no ultrasound delivered." : "."}` : "")));
}

function metric(k, v, u) {
  return h("div", { class: "metric" },
    h("div", { class: "k" }, k),
    h("div", { class: "v" }, v),
    h("div", { class: "u" }, u));
}

function traceChart(d, tr) {
  if (!tr) return h("div", { class: "loading" }, "Trace unavailable.");
  const y = tr.y;
  const t = (i) => tr.t0 + i * tr.dt;
  const lo = Math.min(...y), hi = Math.max(...y);
  const pad = (hi - lo) * 0.08 || 1;
  const f = frame({
    w: 760, hgt: 240, m: { t: 18, r: 14, b: 38, l: 52 },
    x: [t(0), t(y.length - 1)], y: [lo - pad, hi + pad],
    xLabel: "time  s", yLabel: "ΔF/F  %", yFormat: (v) => v.toFixed(0),
  });

  // Stimulus windows behind the trace: 5 s response window per onset.
  for (const [i, onset] of d.stim_times.entries()) {
    const x0 = f.sx(onset), x1 = f.sx(Math.min(onset + 5, t(y.length - 1)));
    f.g.append(el("rect", { x: x0, y: f.m.t, width: Math.max(x1 - x0, 1), height: f.ih, fill: "var(--ink)", opacity: .055 }));
    f.g.append(el("line", { x1: x0, x2: x0, y1: f.m.t, y2: f.m.t + f.ih, stroke: "var(--ink-faint)", "stroke-width": 1 }));
    const sr = (d.stimuli || [])[i];
    f.g.append(el("text", {
      class: "tick", x: x0 + 3, y: f.m.t + 10,
      fill: sr && sr.responded ? "var(--ink-dim)" : "var(--ink-faint)",
    }, `${i + 1}${sr && sr.responded ? "" : " ·no"}`));
  }

  const col = d.id.includes("ctr") || d.variable === "ctr" ? SERIES.control : SERIES.treated;
  const armColor = (A.conditions.find((c) => c.dish_ids.includes(d.id))?.arm === "control") ? SERIES.control : SERIES.treated;
  const path = y.map((v, i) => `${i ? "L" : "M"}${f.sx(t(i)).toFixed(1)} ${f.sy(v).toFixed(1)}`).join(" ");
  f.g.append(el("path", { d: path, fill: "none", stroke: armColor || col, "stroke-width": 1.4, "stroke-linejoin": "round" }));

  // Crosshair readout.
  const cross = el("line", { x1: 0, x2: 0, y1: f.m.t, y2: f.m.t + f.ih, stroke: "var(--ink-faint)", "stroke-width": 1, opacity: 0 });
  f.g.append(cross);
  const hit = el("rect", { class: "hit", x: f.m.l, y: f.m.t, width: f.iw, height: f.ih });
  hit.addEventListener("mousemove", (e) => {
    const box = f.svg.getBoundingClientRect();
    const px = ((e.clientX - box.left) / box.width) * f.w;
    const frac = (px - f.m.l) / f.iw;
    const i = Math.max(0, Math.min(y.length - 1, Math.round(frac * (y.length - 1))));
    cross.setAttribute("x1", f.sx(t(i)));
    cross.setAttribute("x2", f.sx(t(i)));
    cross.setAttribute("opacity", 1);
    const nextStim = d.stim_times.findIndex((o) => t(i) >= o && t(i) < o + 5);
    showTip(e, `${t(i).toFixed(2)} s`, [
      ["ΔF/F", `${y[i].toFixed(2)} %`],
      ["window", nextStim >= 0 ? `stimulus ${nextStim + 1}` : "between stimuli"],
    ]);
  });
  hit.addEventListener("mouseleave", () => { cross.setAttribute("opacity", 0); hideTip(); });
  f.g.append(hit);

  return figure(f.svg,
    "Shaded bands are the 5 s response windows the metrics are taken over; a window marked “·no” "
    + "produced no sustained excursion above this dish's own baseline noise.");
}

function stimTable(d) {
  const p = d.timelocked?.stim_p || [];
  return h("div", { class: "tbl-scroll" }, h("table", {},
    h("thead", {}, h("tr", {},
      h("th", { scope: "col", style: "text-align:left" }, "Stimulus"),
      h("th", { scope: "col" }, "AUC"),
      h("th", { scope: "col" }, "Peak"),
      h("th", { scope: "col" }, "Peak t"),
      h("th", { scope: "col" }, "Onset 20%"),
      h("th", { scope: "col" }, "Onset 3SD"),
      h("th", { scope: "col" }, "Recovery"),
      h("th", { scope: "col" }, "SNR"),
      h("th", { scope: "col" }, "p vs null"),
      h("th", { scope: "col" }, "Called"))),
    h("tbody", {}, (d.stimuli || []).map((s) => h("tr", {},
      h("td", {}, `${s.index + 1} · ${fmt(d.stim_times[s.index], 1)} s`),
      h("td", { class: "num" }, fmt(s.auc, 1)),
      h("td", { class: "num" }, fmt(s.peak, 1)),
      h("td", { class: "num" }, fmt(s.peak_time, 2)),
      h("td", { class: "num" }, fmt(s.latency_frac, 2)),
      h("td", { class: "num" }, fmt(s.latency, 2)),
      h("td", { class: "num" }, fmt(s.recovery_1e, 2)),
      h("td", { class: "num" }, fmt(s.snr, 1)),
      h("td", { class: "num" }, fmtP(p[s.index])),
      h("td", {}, s.responded
        ? h("span", { class: "pill ok" }, h("span", { class: "dot" }), "sustained")
        : s.responded_naive
          ? h("span", { class: "pill warn" }, h("span", { class: "dot" }), "naive only")
          : h("span", { class: "pill mute" }, h("span", { class: "dot" }), "no")))))));
}

/* ------------------------------------------------------------- export */

function exportRows() {
  const rows = [];
  for (const r of scorecardRows()) {
    rows.push({
      table: "scorecard", manipulation: r.panel, comparison: r.kind,
      n_treated: r.nT, n_control: r.nC, n_treated_unique: r.nTu, n_control_unique: r.nCu,
      mean_auc_treated: r.aucT, sem_treated: r.semT,
      mean_auc_control: r.aucC, sem_control: r.semC,
      amplitude_ratio: isNum(r.ampEst) ? r.ampEst : r.fold,
      amplitude_ci_lo: r.ampLo, amplitude_ci_hi: r.ampHi,
      reliability_delta: r.relEst, reliability_ci_lo: r.relLo, reliability_ci_hi: r.relHi,
      detection_threshold: r.threshold, dishes_qc_flagged: r.flags, dishes_duplicated: r.dupes,
    });
  }
  for (const p of dissocPoints()) {
    rows.push({
      table: "amplitude_vs_reliability", manipulation: `${p.gene} OE`, intensity_w_cm2: p.intensity,
      log_amplitude_ratio: p.x, log_ci_lo: p.xlo, log_ci_hi: p.xhi, amplitude_p: p.xp,
      reliability_delta: p.y, reliability_ci_lo: p.ylo, reliability_ci_hi: p.yhi, reliability_p: p.yp,
    });
  }
  for (const s of A.dose_response || []) {
    s.intensities.forEach((iv, i) => rows.push({
      table: "dose_response", manipulation: `${s.gene} OE`, arm: s.arm, intensity_w_cm2: iv,
      mean_auc: s.means[i], sem: s.sems[i], n_dishes: s.n[i],
      spearman_rho: s.spearman_rho, spearman_p: s.spearman_p,
    }));
  }
  for (const rule of RULES) {
    for (const gene of GENES) {
      for (const arm of ["control", "treated"]) {
        for (const iv of INTENSITIES) {
          const c = condition(`${gene} OE`, arm, iv);
          if (!c) continue;
          rows.push({
            table: "detection_rates", rule: rule.key, manipulation: `${gene} OE`, arm,
            intensity_w_cm2: iv, rate: rule.get(c), is_sham: c.is_sham, n_dishes: c.n_dishes,
          });
        }
      }
    }
  }
  for (const d of Object.values(A.dishes)) {
    rows.push({
      table: "dishes", dish: d.id, file: d.file, figure: d.figure,
      mean_auc: d.summary?.mean_auc, mean_peak: d.summary?.mean_peak,
      mean_latency_3sd: d.summary?.mean_latency,
      mean_latency_frac: d.summary?.mean_latency_frac, mean_recovery: d.summary?.mean_recovery,
      p_response_timelocked: d.timelocked?.response_probability,
      p_response_naive: d.summary?.naive_response_probability,
      baseline_sd: d.qc.baseline_sd, spontaneous_per_min: d.baseline?.event_rate_per_min,
      qc_flags: d.qc.flags.join("|"), duplicate_of: d.qc.duplicate_of.join("|"),
    });
  }
  return rows;
}

function installExport() {
  window.__claudeExport = exportRows;
  window.addEventListener("claude:export", (e) => {
    const rows = exportRows();
    if (e.detail && typeof e.detail.resolve === "function") e.detail.resolve(rows);
    else if (e.detail) e.detail.rows = rows;
  });
}

/* --------------------------------------------------------------- boot */

async function boot() {
  const [a, t] = await Promise.all([
    fetch("./analysis.json").then((r) => r.json()),
    fetch("./traces.json").then((r) => r.json()),
  ]);
  A = a; T = t;
  indexData();
  renderProvenance();
  renderScorecard();
  renderDissociation();
  renderDose();
  renderDetectors();
  renderExplorer();
  installExport();
}

boot().catch((err) => {
  console.error(err);
  for (const node of $$(".loading")) node.textContent = `Could not load the analysis bundle: ${err.message}`;
});
