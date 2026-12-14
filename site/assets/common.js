// Shared helpers: formatting and a small dependency-free SVG spectrum plot.

export const fmt = {
  z: (z) => (z == null ? "—" : (+z).toFixed(4).replace(/0+$/, "").replace(/\.$/, "")),
  phase: (a, b) => {
    if (a == null) return "—";
    const s = (x) => (x >= 0 ? "+" : "−") + Math.abs(x).toFixed(0);
    return Math.round(a) === Math.round(b) ? `${s(a)} d` : `${s(a)} … ${s(b)} d`;
  },
  deg: (x, n = 5) => (x == null ? "—" : (+x).toFixed(n)),
  tnsName: (o) => `${o.prefix || ""} ${o.name}`.trim(),
};

export const tnsUrl = (name) => `https://www.wis-tns.org/object/${encodeURIComponent(name)}`;

export function hms(ra, dec) {
  const h = ra / 15, hh = Math.floor(h), mm = Math.floor((h - hh) * 60), ss = ((h - hh) * 60 - mm) * 60;
  const sg = dec < 0 ? "−" : "+", d = Math.abs(dec), dd = Math.floor(d), dm = Math.floor((d - dd) * 60), ds = ((d - dd) * 60 - dm) * 60;
  const p = (x, w = 2) => String(x).padStart(w, "0");
  return `${p(hh)}:${p(mm)}:${ss.toFixed(2).padStart(5, "0")}  ${sg}${p(dd)}:${p(dm)}:${ds.toFixed(1).padStart(4, "0")}`;
}

export async function getJSON(url) {
  const r = await fetch(url, { cache: "no-cache" });
  if (!r.ok) throw new Error(`${url}: ${r.status}`);
  return r.json();
}

export function el(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === "class") e.className = v;
    else if (k === "html") e.innerHTML = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (v != null) e.setAttribute(k, v);
  }
  for (const k of kids.flat()) if (k != null) e.append(k.nodeType ? k : document.createTextNode(k));
  return e;
}

// Rest-frame lines worth marking (microns, vacuum-ish); Pa epsilon is dropped, it sits on [S III] 9533.
export const LINES = [
  ["Hβ", 0.4863], ["[O III]", 0.5008], ["He I", 0.5877], ["Hα", 0.6565], ["[S II]", 0.6725], ["O I", 0.7774],
  ["O I", 0.8446], ["Ca II", 0.8542], ["[S III]", 0.9071], ["[S III]", 0.9533], ["Pa δ", 1.0052],
  ["He I", 1.0833], ["Pa γ", 1.0941], ["Pa β", 1.2822], ["[Fe II]", 1.6440], ["Pa α", 1.8756],
];

const NS = "http://www.w3.org/2000/svg";
const s = (tag, attrs = {}) => {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  return e;
};

function niceTicks(lo, hi, n = 5) {
  const span = hi - lo || 1, step0 = span / n, mag = 10 ** Math.floor(Math.log10(step0));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((x) => x >= step0) || mag * 10;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
}

/**
 * series: [{label, color, wl:[], f:[], e:[]}]
 * opts: {z, showLines, height, yLabel}
 */
export function plotSpectra(container, series, opts = {}) {
  container.innerHTML = "";
  container.classList.add("plot");
  const W = 1000, H = opts.height || 420, m = { l: 64, r: 16, t: 26, b: 44 };
  const all = series.flatMap((sr) => sr.wl.map((w, i) => [w, sr.f[i], sr.e[i]]));
  if (!all.length) { container.append(el("div", { class: "empty" }, "No spectrum")); return; }
  let x0 = Math.min(...all.map((d) => d[0])), x1 = Math.max(...all.map((d) => d[0]));
  const pad = (x1 - x0) * 0.02; x0 -= pad; x1 += pad;
  // robust y range: ignore the worst few percent so one noisy bin does not flatten the plot
  const ys = all.flatMap((d) => [d[1] - d[2], d[1] + d[2]]).sort((a, b) => a - b);
  const q = (p) => ys[Math.min(ys.length - 1, Math.max(0, Math.round(p * (ys.length - 1))))];
  let y0 = Math.min(0, q(0.02)), y1 = q(0.98);
  const yp = (y1 - y0) * 0.08; y0 -= y0 < 0 ? yp : 0; y1 += yp;
  const X = (v) => m.l + ((v - x0) / (x1 - x0)) * (W - m.l - m.r);
  const Y = (v) => H - m.b - ((v - y0) / (y1 - y0)) * (H - m.t - m.b);
  const clampY = (v) => Math.max(m.t - 6, Math.min(H - m.b + 6, Y(v)));

  const svg = s("svg", { viewBox: `0 0 ${W} ${H}`, role: "img" });
  const clip = s("clipPath", { id: `c${Math.random().toString(36).slice(2)}` });
  clip.append(s("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b }));
  svg.append(clip);
  const grid = s("g", { class: "grid" }), axis = s("g", { class: "axis" });
  for (const t of niceTicks(x0, x1, 8)) {
    grid.append(s("line", { x1: X(t), x2: X(t), y1: m.t, y2: H - m.b }));
    const tx = s("text", { x: X(t), y: H - m.b + 18, "text-anchor": "middle" }); tx.textContent = t.toFixed(2); axis.append(tx);
  }
  for (const t of niceTicks(y0, y1, 5)) {
    grid.append(s("line", { x1: m.l, x2: W - m.r, y1: Y(t), y2: Y(t) }));
    const ty = s("text", { x: m.l - 8, y: Y(t) + 4, "text-anchor": "end" }); ty.textContent = +t.toPrecision(3); axis.append(ty);
  }
  const xl = s("text", { x: (m.l + W - m.r) / 2, y: H - 6, "text-anchor": "middle" }); xl.textContent = "Observed wavelength (µm)"; axis.append(xl);
  const yl = s("text", { x: -(m.t + H - m.b) / 2, y: 16, transform: "rotate(-90)", "text-anchor": "middle" });
  yl.textContent = opts.yLabel || "fλ (10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹)"; axis.append(yl);
  axis.append(s("path", { d: `M${m.l},${m.t}V${H - m.b}H${W - m.r}`, fill: "none" }));
  svg.append(grid, axis);
  if (y0 < 0) svg.append(s("line", { class: "zero", x1: m.l, x2: W - m.r, y1: Y(0), y2: Y(0) }));

  if (opts.showLines && opts.z != null) {
    const g = s("g", { class: "lineid" });
    let lastX = -1e9, row = 0;
    for (const [lab, rest] of LINES) {
      const w = rest * (1 + +opts.z);
      if (w < x0 || w > x1) continue;
      const x = X(w);
      row = x - lastX < 40 ? (row + 1) % 2 : 0; lastX = x;
      g.append(s("line", { x1: x, x2: x, y1: m.t, y2: H - m.b }));
      const t = s("text", { x: x + 3, y: m.t - 12 + row * 11 }); t.textContent = lab; g.append(t);
    }
    svg.append(g);
  }

  const plotG = s("g", { "clip-path": `url(#${clip.id})` });
  for (const sr of series) {
    const pts = sr.wl.map((w, i) => [w, sr.f[i], sr.e[i]]).filter((d) => d.every(Number.isFinite));
    if (!pts.length) continue;
    if (!sr.model) {
    const band = pts.map((d) => `${X(d[0])},${clampY(d[1] + d[2])}`).concat(pts.slice().reverse().map((d) => `${X(d[0])},${clampY(d[1] - d[2])}`));
    plotG.append(s("polygon", { points: band.join(" "), fill: sr.color, "fill-opacity": 0.16, stroke: "none" }));
    }
    // stepped line: each bin is a flat segment over its width
    let d = "";
    pts.forEach((p, i) => {
      const half = ((pts[Math.min(i + 1, pts.length - 1)][0] - pts[Math.max(i - 1, 0)][0]) / (i === 0 || i === pts.length - 1 ? 2 : 4)) || 0.0125;
      d += `${i ? "L" : "M"}${X(p[0] - half)},${clampY(p[1])}H${X(p[0] + half)}`;
    });
    plotG.append(s("path", { d, fill: "none", stroke: sr.color, "stroke-width": 2, "stroke-linejoin": "round", ...(sr.model ? { "stroke-dasharray": "7 4" } : {}) }));
  }
  svg.append(plotG);

  const cross = s("line", { y1: m.t, y2: H - m.b, stroke: "currentColor", "stroke-opacity": 0.25, visibility: "hidden" });
  svg.append(cross);
  container.append(svg);
  const tip = el("div", { class: "tip" });
  container.append(tip);
  svg.addEventListener("mousemove", (ev) => {
    const r = svg.getBoundingClientRect(), sx = ((ev.clientX - r.left) / r.width) * W;
    if (sx < m.l || sx > W - m.r) { tip.style.display = "none"; cross.setAttribute("visibility", "hidden"); return; }
    const w = x0 + ((sx - m.l) / (W - m.l - m.r)) * (x1 - x0);
    const rows = [];
    for (const sr of series) {
      let bi = -1, bd = Infinity;
      sr.wl.forEach((v, i) => { const dd = Math.abs(v - w); if (dd < bd) { bd = dd; bi = i; } });
      if (bi >= 0 && bd < 0.03) rows.push(`<span class="dot" style="background:${sr.color}"></span>${sr.label}: <b>${sr.f[bi].toPrecision(3)}</b>${sr.model ? "" : ` ± ${sr.e[bi].toPrecision(2)}`}`);
    }
    cross.setAttribute("x1", sx); cross.setAttribute("x2", sx); cross.setAttribute("visibility", "visible");
    tip.innerHTML = `<div class="muted">${w.toFixed(3)} µm${opts.z != null ? ` · rest ${(w / (1 + +opts.z)).toFixed(3)}` : ""}</div>${rows.join("<br>")}`;
    tip.style.display = "block";
    const px = (sx / W) * r.width;
    tip.style.left = `${Math.min(px + 14, r.width - tip.offsetWidth - 4)}px`;
    tip.style.top = `${((ev.clientY - r.top) / r.height) * r.height - 10}px`;
  });
  svg.addEventListener("mouseleave", () => { tip.style.display = "none"; cross.setAttribute("visibility", "hidden"); });
}

/** p(z) curve: {z:[], p:[]} normalised to a peak of 1; marks optional {z, label, color}. */
export function plotPz(container, pz, marks = []) {
  container.innerHTML = "";
  container.classList.add("plot");
  const W = 1000, H = 220, m = { l: 48, r: 16, t: 14, b: 40 };
  const zmax = Math.min(2, Math.max(0.5, ...pz.z.filter((z, i) => pz.p[i] > 1e-3).map((z) => z * 1.15), ...marks.map((k) => k.z * 1.2)));
  const X = (v) => m.l + (v / zmax) * (W - m.l - m.r), Y = (v) => H - m.b - v * (H - m.t - m.b);
  const svg = s("svg", { viewBox: `0 0 ${W} ${H}`, role: "img" });
  const grid = s("g", { class: "grid" }), axis = s("g", { class: "axis" });
  for (const t of niceTicks(0, zmax, 8)) {
    grid.append(s("line", { x1: X(t), x2: X(t), y1: m.t, y2: H - m.b }));
    const tx = s("text", { x: X(t), y: H - m.b + 18, "text-anchor": "middle" }); tx.textContent = +t.toFixed(2); axis.append(tx);
  }
  const xl = s("text", { x: (m.l + W - m.r) / 2, y: H - 4, "text-anchor": "middle" }); xl.textContent = "redshift"; axis.append(xl);
  const yl = s("text", { x: -(m.t + H - m.b) / 2, y: 16, transform: "rotate(-90)", "text-anchor": "middle" }); yl.textContent = "p(z)"; axis.append(yl);
  axis.append(s("path", { d: `M${m.l},${m.t}V${H - m.b}H${W - m.r}`, fill: "none" }));
  svg.append(grid, axis);
  const pts = pz.z.map((z, i) => [z, pz.p[i]]).filter((d) => d[0] <= zmax);
  const col = getComputedStyle(document.documentElement).getPropertyValue("--fit").trim() || "currentColor";
  svg.append(s("path", { d: `M${X(0)},${Y(0)}` + pts.map((d) => `L${X(d[0])},${Y(d[1])}`).join("") + `L${X(pts.at(-1)[0])},${Y(0)}Z`, fill: col, "fill-opacity": 0.18, stroke: "none" }));
  svg.append(s("path", { d: pts.map((d, i) => `${i ? "L" : "M"}${X(d[0])},${Y(d[1])}`).join(""), fill: "none", stroke: col, "stroke-width": 2 }));
  for (const k of marks) {
    const g = s("g", { class: "lineid" });
    g.append(s("line", { x1: X(k.z), x2: X(k.z), y1: m.t, y2: H - m.b }));
    const t = s("text", { x: X(k.z) + 4, y: m.t + 12 }); t.textContent = k.label; g.append(t);
    svg.append(g);
  }
  container.append(svg);
}
