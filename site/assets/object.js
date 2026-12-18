import { fmt, getJSON, el, hms, tnsUrl, plotSpectra, plotPz } from "./common.js";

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
    <span>z <b>${fmt.z(o.z)}</b>${o.z == null && o.fit?.sn ? ` · SN template match <b>${fmt.z(o.fit.sn_z)}</b> (${o.fit.sn_cls}${o.tier === "measured" ? "" : ", unconfirmed"})` : o.z == null && o.fit?.z != null ? ` · Roman fit <b>${fmt.z(o.fit.z)}</b>${o.fit.reliable ? "" : " (uncertain)"}` : ""}</span>
    <span>Discovered <b>${o.discdate}</b>${o.discmag != null ? ` at <b>${(+o.discmag).toFixed(1)}</b> mag` : ""}${o.group ? ` by ${o.group}` : ""}${o.roman ? ` · discovered by <b>Roman WFI</b>${o.roman.internal_name ? ` as <span class="mono">${o.roman.internal_name}</span>` : ""}` : ""}</span>
    <span class="mono">${hms(o.ra, o.dec)}</span>
    <span>Roman epoch <b>${fmt.phase(o.phase_min, o.phase_max)}</b></span>
    <span><a href="${tnsUrl(o.name)}" target="_blank" rel="noopener">TNS page ↗</a></span>
    <span><a href="https://www.legacysurvey.org/viewer?ra=${o.ra}&dec=${o.dec}&layer=ls-dr10&zoom=15&mark=${o.ra},${o.dec}" target="_blank" rel="noopener">Legacy Surveys ↗</a></span>`;
  const out = [h, facts];
  const TIER_LABEL = { measured: "Reliable", spectrum: "Spectrum, nothing measured yet", checked: "Checked, nothing usable" };
  if (o.tier)
    out.push(el("div", { class: "facts", html: `<span>Quality <span class="pill ${o.tier === "checked" ? "checked" : o.tier}">${TIER_LABEL[o.tier]}</span></span>` +
      `<span class="muted">${o.tier_reason || ""}</span>` }));
  if (o.mode === "transient" && o.tier !== "checked" && !(o.discmag != null && o.discmag <= 21))
    out.push(el("div", { class: "notvalid", html: "<b>Transient spectra are not validated yet.</b> For faint transients on brighter hosts the " +
      "host/point-source split puts host light into the transient: near discovery the extracted transients are typically more than a " +
      "magnitude brighter than the discovery magnitude. Treat the crimson curve as an upper limit with an uncertain shape, not as the " +
      "transient's spectrum, unless it is bright (discovered at about 21 mag or brighter)." }));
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
    p.push("At least one exposure falls between 30 d before and a year after discovery, so the point-source fit at the TNS position (crimson) holds the transient, with the host fitted separately (blue) where a host model was possible.");
  else
    p.push("Every exposure is more than a year after (or more than 30 d before) discovery, so the transient is assumed gone and only the host is shown.");
  if (!hasHost)
    p.push(o.host_model === false && o.status === "ok"
      ? "No host component yet: these exposures were extracted without a Legacy Surveys host profile (outside its footprint, or the service was unavailable). " +
        (o.mode === "host" ? "The grey curve is the light in a point-source aperture at the TNS position, i.e. the local host light." : "")
      : "");
  return el("div", { class: "note" }, ...p.filter(Boolean).map((t) => el("p", {}, t)));
}

// Native spectra come in bins two detector rows wide (about one resolution element); the page groups k of
// them with inverse-variance weights. "25" shows the pipeline's 25 nm stack instead.
const BINS = [["1", "Native"], ["2", "×2"], ["4", "×4"], ["8", "×8"], ["25", "25 nm"]];
function rebin(s, k) {
  const n = s.native;
  if (!n || k === "25") return s;
  const kk = +k, wl = [], f = [], e = [];
  for (let i = 0; i < n.f.length; i += kk) {
    let sw = 0, sf = 0;
    const j1 = Math.min(i + kk, n.f.length);
    for (let j = i; j < j1; j++) { const w = 1 / (n.e[j] * n.e[j]); sw += w; sf += w * n.f[j]; }
    if (sw > 0) { wl.push(+((n.lo[i] + n.hi[j1 - 1]) / 2).toFixed(5)); f.push(sf / sw); e.push(1 / Math.sqrt(sw)); }
  }
  const z = f.map((x, i) => x / e[i]).sort((a, b) => a - b);
  return { ...s, wl, f, e, snr: z.length ? +z[Math.floor(z.length / 2)].toFixed(1) : s.snr };
}
// default: the finest binning whose median S/N per bin reaches 3, else the 25 nm stack
function autoBin(s) {
  if (!s?.native) return "25";
  for (const [k] of BINS.slice(0, 4)) if (rebin(s, k).snr >= 3) return k;
  return "25";
}

function spectrumCard(o) {
  const sp = o.spectra || {};
  const visits = (o.visits || []).filter((v) => Object.keys(v.spectra).length);
  const els = [...new Set([...Object.keys(sp), ...visits.flatMap((v) => Object.keys(v.spectra))])];
  let vis = visits.length ? (o.best_visit ?? visits[0].k) : null; // a visit k, or "all"
  const card = el("div", { class: "card" });
  if (!els.length) {
    card.append(el("h3", {}, "Spectrum"), el("div", { class: "empty" },
      o.status === "pending" ? "Not extracted yet. Check back soon." : "No usable spectrum from these exposures (see the exposure list below)."));
    return card;
  }
  let cur = els.includes("PRISM") ? "PRISM" : els[0];
  if (o.z == null && o.host?.host_z != null) o.z = o.host.host_z; // host redshift when TNS has none
  if (o.z == null && o.fit?.reliable) o.z = o.fit.z; // our template-fit redshift when it is unambiguous
  // Line markers: start from the best redshift we have, and let the reader type any other.
  const tz = o.match?.transient?.best?.z, hz = o.match?.host?.z_best;
  const [z0, zSrc] = o.z != null ? [o.z, o.match?.tns_z != null || o.fit == null ? "TNS" : "fit"]
    : tz != null ? [tz, "SN template fit"] : hz != null ? [hz, "host fit, uncertain"] : [null, ""];
  let zLines = z0;
  let lines = o.z != null;
  let showFit = modelSeries(o, vis).length > 0;
  const legend = el("div", { class: "legend" });
  const warn = el("div");
  const plot = el("div");
  const bar = el("div", { class: "plotbar" });
  const segEl = el("div", { class: "seg" }, ...els.map((e) => el("button", { "data-v": e, class: e === cur ? "on" : "" }, e === "PRISM" ? "Prism" : "Grism")));
  segEl.addEventListener("click", (ev) => {
    const b = ev.target.closest("button"); if (!b) return;
    cur = b.dataset.v; segEl.querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b)); draw();
  });
  const zIn = el("input", { type: "number", class: "zin", step: "0.001", min: "0", max: "3", placeholder: "z",
    "aria-label": "Redshift for line markers", ...(z0 != null ? { value: (+z0).toFixed(4) } : {}) });
  const lineChk = el("label", { class: "chk" }, el("input", { type: "checkbox", ...(lines ? { checked: "" } : {}) }), "Mark lines at z =");
  const zNote = el("span", { class: "muted small" }, zSrc ? `(${zSrc})` : "");
  const box = lineChk.querySelector("input");
  box.addEventListener("change", (e) => { lines = e.target.checked; if (lines && zLines == null) zIn.focus(); draw(); });
  zIn.addEventListener("input", () => {
    const v = parseFloat(zIn.value);
    zLines = Number.isFinite(v) && v >= 0 && v < 10 ? v : null;
    zNote.textContent = zLines == null ? "" : z0 != null && Math.abs(zLines - z0) < 5e-5 ? `(${zSrc})` : "(typed)";
    lines = zLines != null; box.checked = lines; draw();
  });
  const lineCtl = el("span", { class: "zctl" }, lineChk, zIn, zNote);
  const fitChk = el("label", { class: "chk" }, el("input", { type: "checkbox", ...(showFit ? { checked: "" } : { disabled: "" }) }), "Template fit");
  fitChk.querySelector("input").addEventListener("change", (e) => { showFit = e.target.checked; draw(); });
  const sgn = (x) => `${x >= 0 ? "+" : "−"}${Math.abs(x).toFixed(0)} d`;
  const visEl = visits.length ? el("div", { class: "seg", title: "Each visit is stacked on its own: a transient changes between visits" },
    ...visits.map((v) => el("button", { "data-v": v.k, class: v.k === vis ? "on" : "" }, `Visit ${v.k + 1} · ${sgn(v.phase)}`)),
    el("button", { "data-v": "all" }, "All")) : "";
  if (visEl) visEl.addEventListener("click", (ev) => {
    const b = ev.target.closest("button"); if (!b) return;
    vis = b.dataset.v === "all" ? "all" : +b.dataset.v;
    visEl.querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b)); draw();
  });
  let binSel = null; // null: automatic, per element and visit
  const binEl = el("div", { class: "seg", title: "Bin width: native is two detector rows per bin, about one resolution element (grism ~2.1 nm, prism 4-18 nm)" },
    ...BINS.map(([k, t]) => el("button", { "data-v": k }, t)));
  binEl.addEventListener("click", (ev) => {
    const b = ev.target.closest("button"); if (!b) return;
    binSel = b.dataset.v; draw();
  });
  bar.append(segEl, visEl, binEl, el("div", { class: "zctl" }, lineCtl, fitChk));

  function draw() {
    const d = sp[cur] || {};
    const series = [];
    if (visits.length) {
      const shown = vis === "all" ? visits : visits.filter((v) => v.k === vis);
      shown.forEach((v, i) => {
        const s = v.spectra[cur];
        if (!s) return;
        // one colour per visit when overlaid: crimson for the first, fading to grey for later ones
        const col = vis === "all" ? `color-mix(in srgb, ${css(COLORS.point)} ${100 - (70 * i) / Math.max(1, shown.length - 1)}%, ${css("var(--muted)")})` : css(COLORS.point);
        series.push({ label: `Transient, visit ${v.k + 1} (${sgn(v.phase)}, ${v.nframes} frames)`, color: col, ...s });
      });
    } else {
      const showPoint = d.point && (o.mode === "transient" || !d.host);
      if (showPoint) series.push({ label: o.mode === "transient" ? "Transient" : "At TNS position", color: o.mode === "transient" ? css(COLORS.point) : css("var(--muted)"), ...d.point });
    }
    if (d.host) series.push({ label: visits.length ? "Host (all visits)" : "Host", color: css(COLORS.host), ...d.host });
    const hasNative = series.some((x) => x.native);
    const bin = binSel ?? autoBin(series.find((x) => x.native));
    binEl.style.display = hasNative ? "" : "none";
    binEl.querySelectorAll("button").forEach((x) => x.classList.toggle("on", x.dataset.v === bin));
    for (let i = 0; i < series.length; i++) series[i] = rebin(series[i], bin);
    if (showFit) for (const fs of modelSeries(o, vis)) {
      const k = fs.element.map((e, i) => (e === cur ? i : -1)).filter((i) => i >= 0);
      if (k.length) series.push({ label: fs.label, color: css("var(--fit)"), model: true, wl: k.map((i) => fs.wl[i]), f: k.map((i) => fs.f[i]), e: k.map(() => 0) });
    }
    legend.replaceChildren(...series.map((s) => el("span", {}, el("span", { class: "sw", style: `background:${s.color}` }),
      s.model ? `${s.label} (dashed)`
        : s.unreliable && s.unreliable.length ? el("span", {}, `${s.label} · `, el("span", { class: "pill unreliable", title: s.unreliable.join("; ") }, "unreliable"))
        : `${s.label} · median S/N ${s.snr}`)));
    const bad = series.filter((s) => s.unreliable && s.unreliable.length);
    warn.replaceChildren(...(bad.length ? [el("div", { class: "warnbox" },
      el("b", {}, "Unreliable extraction. "),
      bad.map((s) => `${s.label}: ${s.unreliable.join("; ")}.`).join(" "),
      " This usually means the source is too faint for this exposure, or a neighbour's dispersed trace overlaps it; treat the curve as noise.")] : []));
    if (!series.length) series.push({ label: "No spectrum in this visit for this element", color: css("var(--muted)"), wl: [], f: [], e: [], snr: "—" });
    plotSpectra(plot, series, { z: zLines, showLines: lines && zLines != null, zoomKey: cur });
  }
  const ga = o.match?.grism_align?.point || o.match?.grism_align?.host;
  const gaNote = ga ? el("p", { class: "note" }, `Grism shown as extracted. For template matching it is shifted ${ga.shift_nm > 0 ? "+" : ""}${ga.shift_nm} nm and scaled ×${ga.scale} onto the prism (${ga.source}); the grism wavelength solution is offset.`) : "";
  const visNote = visits.length ? el("p", { class: "note" }, `Seen in ${visits.length} visits. Each visit's frames are stacked on their own, never across visits, and fitted at that visit's phase; the table shows visit ${(o.best_visit ?? 0) + 1}, the best reliable one. The host is stacked over all visits.` +
    (o.visits.some((v) => v.missing_frames) ? " Some visits lack per-frame spectra and are shown incomplete until the object is re-extracted." : "")) : "";
  card.append(el("h3", {}, "Spectrum"), bar, warn, legend, plot, explain(o, sp), visNote, gaNote);
  draw();
  addEventListener("resize", () => {}); // SVG scales with its viewBox
  return card;
}

function modelSeries(o, vis = null) {
  const m = o.match, out = [];
  if (!m || vis === "all") return out;
  const tr = m.visits && vis != null ? m.visits.find((v) => v.k === vis)?.transient : m.transient;
  let tb = tr?.best;
  if (tb?.cls === "Ia" && tr.ia_full) tb = tr.ia_full; // covers the whole spectrum, not just the common range
  if (tb) out.push({ label: `${tb.label} at z = ${fmt.z(tb.z)}${tr.with_host ? " + host" : ""}`, ...tb.model });
  else if (m.host?.model) out.push({ label: `Host templates at z = ${fmt.z(m.host.z_best)}${m.host.z_source === "TNS" ? " (TNS)" : ""}`, ...m.host.model });
  return out;
}

function matchCard(o) {
  const m = o.match;
  if (!m) return null;
  const card = el("div", { class: "card" }, el("h3", {}, "Template match"));
  const f3 = (x) => (x == null ? "—" : (+x).toFixed(3));
  if (m.host) {
    const h = m.host;
    if (h.skipped) card.append(el("p", { class: "note" }, `Host redshift: not attempted (${h.skipped}).`));
    else {
      const verdict = h.reliable ? '<b class="ok" style="color:var(--good)">unambiguous</b>'
        : '<b style="color:var(--warn)">not reliable</b>: other redshifts fit about as well';
      const lines = Object.keys(h.lines || {}).filter((k) => k !== "[Fe II]");
      const tns = h.z_source === "TNS", fr = h.free || {};
      card.append(el("div", { class: "facts", html: tns
        ? `<span>Host fitted at the TNS redshift <b>${f3(h.z_best)}</b></span><span>χ²/dof <b>${h.chi2r.toFixed(2)}</b></span>` +
          `<span>Free-z check: best z <b>${f3(fr.z_best)}</b>, Δχ² at the TNS z <b>${h.dchi2_tns.toFixed(1)}</b></span>` +
          `<span>${h.tns_consistent ? '<b style="color:var(--good)">consistent with TNS</b>' : '<b style="color:var(--warn)">in tension with TNS</b> (Δχ² > 9)'}</span>`
        : `<span>Host z <b>${f3(h.z_best)}</b> (68%: ${f3(h.z_lo)}–${f3(h.z_hi)})</span><span>χ²/dof <b>${h.chi2r.toFixed(2)}</b></span>` +
          `<span>Δχ² to next-best z <b>${h.dchi2_alt == null ? "—" : h.dchi2_alt.toFixed(1)}</b></span><span>${verdict}</span>` }));
      if (lines.length) card.append(el("div", { class: "facts", html: `<span>Lines in the fit: <b>${lines.join(", ")}</b></span>` }));
      const pzEl = el("div");
      card.append(pzEl);
      const marks = [];
      if (m.tns_z != null) marks.push({ z: m.tns_z, label: "TNS" });
      plotPz(pzEl, h.pz, marks);
      card.append(el("p", { class: "note" }, `12 EAZY FSPS templates plus emission-line groups, fitted to the ${h.source === "host" ? "host" : "point-source"} spectrum. ` +
        (tns ? "TNS has a redshift, so the model shown is at that z; the curve is the free-redshift p(z) from the same fit, kept as a check (Δχ² ≤ 9 at the TNS z counts as consistent)."
          : `The curve is p(z). "Unambiguous" needs one p(z) peak and Δχ² > 9 to any redshift more than 5% in (1+z) away.`)));
    }
  }
  if (m.transient) {
    const t = m.transient;
    if (m.visits?.length > 1) card.append(el("p", { class: "small", html: `Transient fit shown for visit <b>${m.best_visit + 1}</b> (${m.phase_obs >= 0 ? "+" : "−"}${Math.abs(m.phase_obs).toFixed(0)} d). Other visits: ` +
      m.visits.filter((v) => v.k !== m.best_visit).map((v) => `visit ${v.k + 1}: ${v.transient.best ? `${v.transient.best.label}, χ²/dof ${v.transient.best.chi2r.toFixed(2)}` : "no match"}`).join("; ") + ". Pick a visit above to see its fit." }));
    if (t.skipped) card.append(el("p", { class: "note" }, `Transient: no match (${t.skipped}).`));
    else {
      const L = t.lines || {};
      if (Object.keys(L).length) {
        const hy = t.hydrogen?.length
          ? `<b style="color:var(--good)">Hydrogen detected</b> (${t.hydrogen.join(", ")}): SN Ib/c ruled out${t.hydrogen_after_ia?.length ? ", and SN Ia too (the line remains after subtracting the best Ia template)" : "; SN Ia kept, because the best Ia template accounts for the feature"}.`
          : "No hydrogen line detected at ≥ 5σ.";
        card.append(el("p", { class: "small", html: hy }));
        card.append(el("div", { class: "scroll", html: `<table class="frames rank"><thead><tr><th>Line (z = ${f3(t.lines_z)})</th><th class="num">S/N</th><th class="num">FWHM</th><th class="num">Peak offset</th></tr></thead><tbody>` +
          Object.entries(L).map(([k, v]) => `<tr class="${v.detected ? "top" : ""}"><td>${k}</td><td class="num">${v.snr.toFixed(1)}</td><td class="num">${v.fwhm_kms.toLocaleString()} km/s</td><td class="num">${v.shift_kms.toLocaleString()} km/s</td></tr>`).join("") + "</tbody></table>" }));
      }
      card.append(el("div", { class: "bars", html: "Class (relative likelihood): " +
        Object.entries(t.p_class).map(([k, v]) => `<span>${k} <b>${Math.round(100 * v)}%</b></span>`).join("") }));
      const rows = t.ranking.slice(0, 8).map((r, i) => `<tr class="${r.template === t.best.template ? "top" : ""}"><td>${r.label}</td><td>${r.cls}</td><td class="num">${f3(r.z)}</td>
        <td class="num">${r.phase >= 0 ? "+" : ""}${r.phase.toFixed(0)} d</td><td class="num">${r.chi2r.toFixed(2)}</td><td class="num">${r.n}</td><td class="num">${Math.round(100 * r.host_frac)}%</td></tr>`);
      card.append(el("div", { class: "scroll", html: `<table class="frames rank"><thead><tr><th>Template</th><th>Class</th><th class="num">z</th><th class="num">Phase</th><th class="num">χ²/dof</th><th class="num">Bins</th><th class="num">Host</th></tr></thead><tbody>${rows.join("")}</tbody></table>` }));
      const ia = t.ia_full;
      card.append(el("p", { class: "note" }, (m.tns_z != null ? `Template redshifts are held within ±0.02 (1+z) of the TNS redshift. ` : "") + `Broad lines are fitted directly (Gaussian on a linear continuum, at the TNS redshift when there is one), because they fall where the core-collapse templates have no data. ` +
        `Every template is compared over the same rest range, ${t.common_rest_um[0]}–${t.common_rest_um[1]} µm (the core-collapse templates stop at 1.1 µm). ` +
        (ia ? `Over all the wavelengths it covers, the best SN Ia template is ${ia.label} at z = ${f3(ia.z)}, ${ia.phase >= 0 ? "+" : ""}${ia.phase.toFixed(0)} d, χ²/dof ${ia.chi2r.toFixed(2)}. ` : "") +
        `Phase is days from peak (rest frame), allowed where peak falls 5 d before to 25 d after discovery. Class percentages are relative χ² likelihoods, not calibrated probabilities.`));
    }
  }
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
  for (const v of o.visits || [])
    for (const elx of Object.keys(v.spectra))
      for (const nat of v.spectra[elx].native ? ["", "_native"] : [""])
        links.push(el("a", { href: `data/csv/${o.name}_point_${elx.toLowerCase()}_v${v.k}${nat}.csv`, download: "" }, `${elx.toLowerCase()} transient, visit ${v.k + 1}${nat ? ", native" : ", 25 nm"} (CSV)`));
  for (const [elx, d] of Object.entries(o.spectra || {}))
    for (const kind of Object.keys(d))
      if (!(o.visits && kind === "point"))
        for (const nat of d[kind].native ? ["", "_native"] : [""])
          links.push(el("a", { href: `data/csv/${o.name}_${kind}_${elx.toLowerCase()}${nat}.csv`, download: "" }, `${elx.toLowerCase()} ${kind === "point" ? (o.mode === "transient" ? "transient" : "point source") : "host"}${nat ? ", native" : ", 25 nm"} (CSV)`));
  links.push(el("a", { href: `data/objects/${o.name}.json` }, "all of it (JSON)"));
  return el("div", { class: "card" }, el("h3", {}, "Data"),
    el("div", { class: "downloads small" }, ...links),
    el("p", { class: "note" }, "CSV columns: wavelength_nm, bin edges, flam and flam_err in W m⁻² nm⁻¹ (×100 for erg s⁻¹ cm⁻² Å⁻¹), rows and frames per bin. Native files use bins two detector rows wide (about one resolution element); the 25 nm files are what the template fits use."));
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
  main.replaceChildren(...header(o), spectrumCard(o), matchCard(o) || "", el("div", { class: "grid2" }, downloadsCard(o), el("div", { class: "card note" },
    el("h3", {}, "How to read this"),
    el("p", {}, "Wavelengths come from the CRDS optical model and the trace edges; fluxes from the CRDS sensitivity, tied to 2MASS stars in the same frame. Bins are 25 nm."),
    el("p", {}, "The host is a one-dimensional, grey profile from a Legacy Surveys z-band image, so its spectrum is smoothed by the galaxy's size along the dispersion."))), framesCard(o));
}
run().catch((e) => main.replaceChildren(el("div", { class: "empty err" }, e.message)));
