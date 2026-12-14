import { fmt, getJSON, el, hms, tnsUrl, plotSpectra } from "./common.js";

const name = new URLSearchParams(location.search).get("name");
const main = document.getElementById("main");
const COLORS = { point: "var(--point)", host: "var(--host)" };

function css(v) { return getComputedStyle(document.documentElement).getPropertyValue(v.slice(4, -1)).trim() || v; }

function header(o) {
  document.title = `${fmt.tnsName(o)} · Roman × TNS`;
  const h = el("div", { class: "objhead" },
    el("h2", {}, fmt.tnsName(o)),
    el("span", { class: `pill ${o.mode}` }, o.mode === "transient" ? "transient + host" : "host only"),
    ...(o.roman ? [el("span", { class: "pill roman" }, "Roman discovery")] : []),
  );
  const facts = el("div", { class: "facts" });
  facts.innerHTML = `
    <span>Type <b>${o.type || "unclassified"}</b></span>
    <span>z <b>${fmt.z(o.z)}</b></span>
    <span>Discovered <b>${o.discdate}</b>${o.discmag != null ? ` at <b>${(+o.discmag).toFixed(1)}</b> mag` : ""}${o.group ? ` by ${o.group}` : ""}${o.roman ? ` · discovered by <b>Roman WFI</b>${o.roman.internal_name ? ` as <span class="mono">${o.roman.internal_name}</span>` : ""}` : ""}</span>
    <span class="mono">${hms(o.ra, o.dec)}</span>
    <span>Roman epoch <b>${fmt.phase(o.phase_min, o.phase_max)}</b></span>
    <span><a href="${tnsUrl(o.name)}" target="_blank" rel="noopener">TNS page ↗</a></span>
    <span><a href="https://www.legacysurvey.org/viewer?ra=${o.ra}&dec=${o.dec}&layer=ls-dr10&zoom=15&mark=${o.ra},${o.dec}" target="_blank" rel="noopener">Legacy Surveys ↗</a></span>`;
  const out = [h, facts];
  if (o.host) {
    const hz = o.host.host_z != null ? ` · z = ${fmt.z(o.host.host_z)}${o.host.host_z_err != null ? ` ± ${(+o.host.host_z_err).toFixed(3)}` : ""}` : "";
    const sep = o.host.host_ra != null ? (3600 * Math.hypot((o.host.host_ra - o.ra) * Math.cos((o.dec * Math.PI) / 180), o.host.host_dec - o.dec)).toFixed(1) : null;
    out.push(el("div", { class: "facts", html: `<span>Host <b>${o.host.host_name || "matched"}</b>${hz}</span>` +
      (o.host.host_prob != null ? `<span>P(host) <b>${(+o.host.host_prob).toFixed(2)}</b></span>` : "") +
      (sep != null ? `<span>offset <b>${sep}″</b></span>` : "") +
      `<span class="muted">${o.host.host_catalog || ""} via ${o.host.host_plugin || "plugin"}</span>` }));
  }
  return out;
}

function explain(o, sp) {
  const hasHost = Object.values(sp).some((d) => d.host);
  const p = [];
  if (o.mode === "transient")
    p.push("At least one exposure falls between 30 d before and a year after discovery, so the point-source fit at the TNS position (orange) holds the transient, with the host fitted separately (blue) where a host model was possible.");
  else
    p.push("Every exposure is more than a year after (or more than 30 d before) discovery, so the transient is assumed gone and only the host is shown.");
  if (!hasHost)
    p.push(o.host_model === false && o.status === "ok"
      ? "No host component yet: these exposures were extracted without a Legacy Surveys host profile (outside its footprint, or the service was unavailable). " +
        (o.mode === "host" ? "The grey curve is the light in a point-source aperture at the TNS position, i.e. the local host light." : "")
      : "");
  return el("div", { class: "note" }, ...p.filter(Boolean).map((t) => el("p", {}, t)));
}

function spectrumCard(o) {
  const sp = o.spectra || {};
  const els = Object.keys(sp);
  const card = el("div", { class: "card" });
  if (!els.length) {
    card.append(el("h3", {}, "Spectrum"), el("div", { class: "empty" },
      o.status === "pending" ? "Not extracted yet. Check back soon." : "No usable spectrum from these exposures (see the exposure list below)."));
    return card;
  }
  let cur = els.includes("PRISM") ? "PRISM" : els[0];
  if (o.z == null && o.host?.host_z != null) o.z = o.host.host_z; // host redshift when TNS has none
  let lines = o.z != null;
  const legend = el("div", { class: "legend" });
  const warn = el("div");
  const plot = el("div");
  const bar = el("div", { class: "plotbar" });
  const segEl = el("div", { class: "seg" }, ...els.map((e) => el("button", { "data-v": e, class: e === cur ? "on" : "" }, e === "PRISM" ? "Prism" : "Grism")));
  segEl.addEventListener("click", (ev) => {
    const b = ev.target.closest("button"); if (!b) return;
    cur = b.dataset.v; segEl.querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b)); draw();
  });
  const lineChk = el("label", { class: "chk" }, el("input", { type: "checkbox", ...(lines ? { checked: "" } : {}), ...(o.z == null ? { disabled: "" } : {}) }),
    o.z == null ? "Line markers (needs z)" : `Mark lines at z = ${fmt.z(o.z)}`);
  lineChk.querySelector("input").addEventListener("change", (e) => { lines = e.target.checked; draw(); });
  bar.append(segEl, lineChk);

  function draw() {
    const d = sp[cur];
    const series = [];
    const showPoint = d.point && (o.mode === "transient" || !d.host);
    if (showPoint) series.push({ label: o.mode === "transient" ? "Transient" : "At TNS position", color: o.mode === "transient" ? css(COLORS.point) : css("var(--muted)"), ...d.point });
    if (d.host) series.push({ label: "Host", color: css(COLORS.host), ...d.host });
    legend.replaceChildren(...series.map((s) => el("span", {}, el("span", { class: "sw", style: `background:${s.color}` }),
      s.unreliable && s.unreliable.length ? el("span", {}, `${s.label} · `, el("span", { class: "pill unreliable", title: s.unreliable.join("; ") }, "unreliable"))
        : `${s.label} · median S/N ${s.snr}`)));
    const bad = series.filter((s) => s.unreliable && s.unreliable.length);
    warn.replaceChildren(...(bad.length ? [el("div", { class: "warnbox" },
      el("b", {}, "Unreliable extraction. "),
      bad.map((s) => `${s.label}: ${s.unreliable.join("; ")}.`).join(" "),
      " This usually means the source is too faint for this exposure, or a neighbour's dispersed trace overlaps it; treat the curve as noise.")] : []));
    plotSpectra(plot, series, { z: o.z, showLines: lines });
  }
  card.append(el("h3", {}, "Spectrum"), bar, warn, legend, plot, explain(o, sp));
  draw();
  addEventListener("resize", () => {}); // SVG scales with its viewBox
  return card;
}

function framesCard(o) {
  const card = el("div", { class: "card" }, el("h3", {}, "Exposures"));
  const rows = (o.frames || []).map((f) => `<tr>
      <td class="mono">${f.obs_id}</td><td>${f.element}</td><td>${f.detector}</td>
      <td>${f.mjd?.toFixed(2) ?? "—"}</td><td>${f.phase != null ? (f.phase >= 0 ? "+" : "") + f.phase.toFixed(0) + " d" : "—"}</td>
      <td>${f.exptime ?? "—"} s</td><td>${f.trace_snr ?? "—"}</td><td>${f.wavelength_from}</td><td>${f.tie}</td><td>${f.model}</td></tr>`);
  const failed = Object.entries(o.failed || {});
  card.append(el("div", { class: "scroll", html: `<table class="frames"><thead><tr><th>obs_id</th><th>Element</th><th>Det.</th><th>MJD</th><th>Epoch</th><th>Exp.</th><th>Trace S/N</th><th>λ from</th><th>Flux tie</th><th>Model</th></tr></thead>
    <tbody>${rows.join("") || `<tr><td colspan="10" class="muted">No exposure extracted.</td></tr>`}</tbody></table>` }));
  if (failed.length)
    card.append(el("details", { class: "note" }, el("summary", {}, `${failed.length} exposure${failed.length > 1 ? "s" : ""} could not be extracted`),
      el("div", { class: "scroll", html: `<table class="frames"><tbody>${failed.map(([k, v]) => `<tr><td class="mono">${k}</td><td>${v}</td></tr>`).join("")}</tbody></table>` })));
  if (o.error) card.append(el("p", { class: "err small" }, o.error));
  return card;
}

function downloadsCard(o) {
  const links = [];
  for (const [elx, d] of Object.entries(o.spectra || {}))
    for (const kind of Object.keys(d))
      links.push(el("a", { href: `data/csv/${o.name}_${kind}_${elx.toLowerCase()}.csv`, download: "" }, `${elx.toLowerCase()} ${kind === "point" ? (o.mode === "transient" ? "transient" : "point source") : "host"} (CSV)`));
  links.push(el("a", { href: `data/objects/${o.name}.json` }, "all of it (JSON)"));
  return el("div", { class: "card" }, el("h3", {}, "Data"),
    el("div", { class: "downloads small" }, ...links),
    el("p", { class: "note" }, "CSV columns: wavelength_nm, bin edges, flam and flam_err in W m⁻² nm⁻¹ (×100 for erg s⁻¹ cm⁻² Å⁻¹), rows and frames per bin."));
}

async function run() {
  if (!name) throw new Error("No object given.");
  let o;
  try { o = await getJSON(`data/objects/${encodeURIComponent(name)}.json`); }
  catch {
    const cat = await getJSON("data/catalog.json");
    o = cat.objects.find((x) => x.name === name);
    if (!o) throw new Error(`${name} is not in the catalog.`);
  }
  main.replaceChildren(...header(o), spectrumCard(o), el("div", { class: "grid2" }, downloadsCard(o), el("div", { class: "card note" },
    el("h3", {}, "How to read this"),
    el("p", {}, "Wavelengths come from the CRDS optical model and the trace edges; fluxes from the CRDS sensitivity, tied to 2MASS stars in the same frame. Bins are 25 nm."),
    el("p", {}, "The host is a one-dimensional, grey profile from a Legacy Surveys z-band image, so its spectrum is smoothed by the galaxy's size along the dispersion."))), framesCard(o));
}
run().catch((e) => main.replaceChildren(el("div", { class: "empty err" }, e.message)));
