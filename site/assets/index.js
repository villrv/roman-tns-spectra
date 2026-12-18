import { fmt, getJSON, el } from "./common.js";

const state = { q: "", mode: "", elem: "", tier: "spectrum", classified: false, roman: false, sort: "phase_min", asc: true };
let objects = [];

const isBad = (o, el, kind) => Boolean(o.unreliable && o.unreliable[`${el}.${kind}`]);
// best S/N over elements, skipping spectra flagged unreliable
const bestSnr = (o, kind) => Math.max(0, ...Object.entries(o.spectra || {}).map(([e, d]) => (isBad(o, e, kind) ? 0 : d[kind] || 0)));
const allBad = (o, kind) => Object.entries(o.spectra || {}).some(([, d]) => kind in d) &&
  Object.entries(o.spectra || {}).every(([e, d]) => !(kind in d) || isBad(o, e, kind));
const sortVal = (o, k) => (k === "snr" ? Math.max(bestSnr(o, "point"), bestSnr(o, "host")) : k === "fitz" ? (o.fit?.z ?? o.fit?.sn_z) : o[k]);

function fitCell(o) {
  const f = o.fit;
  if (!f || tierOf(o) === "checked") return '<span class="muted">—</span>';
  const parts = [];
  if (f.sn) parts.push(tierOf(o) === "measured"
    ? `<span title="best SN template: ${f.sn}, z = ${f.sn_z}">${f.sn_cls}${f.p_cls != null ? ` <span class="muted">${Math.round(100 * f.p_cls)}%</span>` : ""}</span>`
    : `<span class="q" title="best SN template: ${f.sn}, z = ${f.sn_z}; ${o.tier_reason || "not confirmed"}">${f.sn_cls}?</span>`);
  // with a SN template match, its redshift is the one to show: the host-galaxy fit is not validated
  if (f.sn && f.z_source !== "TNS") parts.push(`<span class="muted" title="redshift of the SN template match">z ${(+f.sn_z).toFixed(2)}</span>`);
  else if (f.z != null && f.z_source === "TNS") parts.push(f.tns_ok === true
    ? `<span class="muted" title="host fitted at the TNS z; the free-z fit agrees">TNS z ✓</span>`
    : f.tns_ok === false ? `<span class="q" title="host fitted at the TNS z; the free-z fit prefers another redshift">TNS z ✗</span>`
    : `<span class="muted" title="host fitted at the TNS z; host redshift fits are not yet validated">TNS z</span>`);
  else if (f.z != null) parts.push(f.reliable ? `<span class="ok" title="68%: ${f.z_lo}–${f.z_hi}">z ${(+f.z).toFixed(3)} ✓</span>`
    : `<span class="q" title="not reliable: several redshifts fit about as well">z ${(+f.z).toFixed(2)}?</span>`);
  return `<span class="fitz">${parts.join(" · ")}</span>`;
}

const TIERS = { measured: 0, spectrum: 1, checked: 2 };
const tierOf = (o) => o.tier || "spectrum";  // data built before the tiers existed: show everything
// "spectrum" shows measured + spectrum; "measured" only measured; "" everything we checked
const inTier = (o) => !state.tier || TIERS[tierOf(o)] <= TIERS[state.tier];

function tiles(meta) {
  const n = (k) => meta.tiers?.[k] ?? objects.filter((o) => tierOf(o) === k).length;
  const t = [
    ["TNS objects on slitless exposures", meta.n],
    ["Reliable: a redshift or type from our spectrum", n("measured")],
    ["Spectrum, nothing measured yet", n("spectrum")],
    ["Checked, nothing usable", n("checked")],
    ["Discovered by Roman", meta.n_roman ?? objects.filter((o) => o.roman).length],
  ];
  document.querySelectorAll("#tier button").forEach((b) => {
    const c = b.dataset.v === "measured" ? n("measured") : b.dataset.v === "spectrum" ? n("measured") + n("spectrum") : meta.n;
    b.querySelector(".n").textContent = ` ${c}`;
  });
  document.getElementById("tiles").replaceChildren(...t.map(([k, v]) => el("div", { class: "tile" }, el("div", { class: "k" }, k), el("div", { class: "v" }, String(v)))));
  document.getElementById("built").textContent = ` Built ${meta.built}.`;
}

function snrCell(o) {
  if (tierOf(o) === "checked") return `<span class="pill checked" title="${o.tier_reason || ""}">nothing usable</span>`;
  const parts = [];
  const p = bestSnr(o, "point"), h = bestSnr(o, "host");
  if (p && o.mode === "transient") parts.push(`<span class="dot" style="background:var(--point)"></span><b>${p.toFixed(0)}</b>`);
  if (h) parts.push(`<span class="dot" style="background:var(--host)"></span><b>${h.toFixed(0)}</b>`);
  if (p && o.mode === "host" && !h) parts.push(`<span class="dot" style="background:var(--muted)"></span><b>${p.toFixed(0)}</b>`);
  const shown = o.mode === "transient" ? ["point", "host"] : ["host", "point"];
  if (!parts.length && shown.some((k) => allBad(o, k))) {
    const why = Object.entries(o.unreliable).map(([k, v]) => `${k}: ${v.join("; ")}`).join("\n");
    return `<span class="pill unreliable" title="${why}">unreliable</span>`;
  }
  if (!parts.length) {
    if (Object.keys(o.spectra || {}).length) return `<span class="muted snr">S/N &lt; 1</span>`;
    return `<span class="pill ${o.status}">${o.status === "ok" ? "nothing extracted" : o.status}</span>`;
  }
  return `<span class="snr">${parts.join(" &nbsp;")}</span>`;
}

function render() {
  const q = state.q.toLowerCase();
  let rows = objects.filter((o) =>
    (!q || [o.name, o.type, o.internal_names, o.group, o.roman ? "roman " + o.roman.internal_name : ""].join(" ").toLowerCase().includes(q)) &&
    (!state.mode || o.mode === state.mode) &&
    (!state.elem || (state.elem === "PRISM" ? o.n_prism : o.n_grism) > 0) &&
    inTier(o) &&
    (!state.classified || o.type) &&
    (!state.roman || o.roman));
  const k = state.sort, dir = state.asc ? 1 : -1;
  rows.sort((a, b) => {
    const va = sortVal(a, k), vb = sortVal(b, k);
    if (va == null || va === "") return 1;
    if (vb == null || vb === "") return -1;
    return (va > vb ? 1 : va < vb ? -1 : 0) * dir;
  });
  const tb = document.querySelector("#tbl tbody");
  tb.replaceChildren(...rows.map((o) => {
    const tr = el("tr", { class: [o.roman ? "roman" : "", `tier-${tierOf(o)}`].join(" "), onclick: () => (location.href = `object.html?name=${encodeURIComponent(o.name)}`) });
    tr.innerHTML = `
      <td><a class="name" href="object.html?name=${encodeURIComponent(o.name)}">${fmt.tnsName(o)}</a>${o.roman ? ` <span class="pill roman" title="Discovered by Roman WFI${o.roman.internal_name ? ` (${o.roman.internal_name})` : ""}">Roman</span>` : ""}</td>
      <td>${o.type || '<span class="muted">—</span>'}</td>
      <td class="num">${fmt.z(o.z)}</td>
      <td class="num">${fitCell(o)}</td>
      <td class="hide-sm muted">${o.discdate}</td>
      <td class="num">${fmt.phase(o.phase_min, o.phase_max)}</td>
      <td class="num hide-sm">${o.n_prism || '<span class="muted">0</span>'}</td>
      <td class="num hide-sm">${o.n_grism || '<span class="muted">0</span>'}</td>
      <td class="num">${snrCell(o)}</td>
      <td><span class="pill ${o.mode}">${o.mode === "transient" ? "transient + host" : "host"}</span></td>`;
    return tr;
  }));
  if (!rows.length) tb.append(el("tr", {}, el("td", { colspan: 10, class: "empty" }, objects.length ? "Nothing matches these filters." : "Loading…")));
  const hidden = objects.filter((o) => !inTier(o)).length;
  document.getElementById("count").textContent = `${rows.length} of ${objects.length} objects` +
    (hidden ? ` (${hidden} hidden by the tier filter: choose "Full set" to see them)` : "") + ". Epochs are days from TNS discovery.";
  document.querySelectorAll("#tbl th").forEach((th) => {
    th.classList.toggle("sorted", th.dataset.k === k);
    th.classList.toggle("asc", th.dataset.k === k && state.asc);
  });
}

function seg(id, key) {
  const g = document.getElementById(id);
  g.addEventListener("click", (e) => {
    const b = e.target.closest("button"); if (!b) return;
    g.querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b));
    state[key] = b.dataset.v; render();
  });
}

async function main() {
  seg("mode", "mode"); seg("elem", "elem"); seg("tier", "tier");
  document.getElementById("q").addEventListener("input", (e) => { state.q = e.target.value; render(); });
  document.getElementById("classified").addEventListener("change", (e) => { state.classified = e.target.checked; render(); });
  document.getElementById("romanOnly").addEventListener("change", (e) => { state.roman = e.target.checked; render(); });
  document.querySelectorAll("#tbl th").forEach((th) => th.addEventListener("click", () => {
    if (state.sort === th.dataset.k) state.asc = !state.asc; else { state.sort = th.dataset.k; state.asc = th.dataset.k !== "snr"; }
    render();
  }));
  render();
  const cat = await getJSON("data/catalog.json");
  objects = cat.objects;
  tiles(cat.meta);
  render();
}
main().catch((e) => { document.querySelector("#tbl tbody").innerHTML = `<tr><td colspan="10" class="empty err">${e.message}</td></tr>`; });
