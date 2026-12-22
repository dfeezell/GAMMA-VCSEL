/* Aperture tab (Phase 2, Stage A): lateral aperture model.
 * Self-contained: it reads and writes only S.design.aperture and the `aperture` entry of individual layers, and
 * calls the engine's aperture_analysis (vcsel_sim/aperture.py). With the model off, nothing here changes any
 * other result. Loaded after app.js and uses its globals. */

const AP = { res: null, err: null, cut: { dir: "h", pos: 0 } };
const apEl = (id) => document.getElementById(id);

const AP_KINDS = [
  ["oxide", "Oxide", "Outside the aperture the layer is oxidized: AlOx by default, or another material or a custom index (n, k) for other oxides, e.g. in InP or GaN. Same thickness unless you enter the shrunk one."],
  ["air_gap", "Air gap", "Outside the aperture the layer is etched away and replaced by air (lateral undercut)."],
  ["tj_etched", "Buried TJ, etched step", "Buried tunnel junction whose regrowth follows the etch step: outside the aperture the layer is absent and everything above sits lower."],
  ["tj_regrown", "Buried TJ, planarized", "Buried tunnel junction with planarizing regrowth: outside the aperture the layer is replaced by the regrowth material (InP by default)."],
  ["dielectric", "Dielectric aperture", "The layer (e.g. SiO2) exists only outside the opening; inside, it is absent and the layers above follow it down."],
  ["custom", "Custom", "Choose inside and outside separately: as entered, absent, or replaced by another material."],
];
window.AP_KIND_SHORT = { oxide: "oxide", air_gap: "air gap", tj_etched: "buried TJ, etched", tj_regrown: "buried TJ, regrown", dielectric: "dielectric aperture", custom: "custom" };
// what each kind does (mirrors aperture.KINDS in the engine)
const AP_RULE = { oxide: ["keep", "replace", "AlOx"], air_gap: ["keep", "replace", "Air"], tj_etched: ["keep", "remove", null],
  tj_regrown: ["keep", "replace", "InP"], dielectric: ["remove", "keep", null], custom: ["keep", "keep", null] };
const AP_ACT = [["keep", "as entered"], ["remove", "absent"], ["replace", "replaced by"]];
const AP_COLORS = ["#d9480f", "#1c7ed6", "#37b24d", "#7048e8", "#f59f00", "#0ca678", "#e64980", "#495057", "#74b816", "#1098ad", "#ae3ec9", "#f76707"];

// an aperture setting changes only the aperture results, not the 1D analysis: re-solve Stage A alone
// (debounced), keep undo and autosave, and leave the 1D results, spectra and other tabs as they are
const apAuto = debounce(() => withBusy(apRun, "Solving the aperture…"), 250);
function apChanged() {
  S.dirty = true; snapshot(); persist();
  AP.res = null;
  try { renderStack(); } catch (e) { /* the stack view is cosmetic here */ }
  apAuto();
}

function initApertureTab() {
  apEl("ap-full-go").addEventListener("click", () => { if (AP.res && AP.res.modes && AP.res.modes.length) apFull(AP.gen); else toast("No modes to solve: run Stage A first (check the aperture settings).", true, 6000); });
  ["ap-on", "ap-d", "ap-disp", "ap-wa", "ap-mesa-on", "ap-mesa-d", "ap-mesa-dep", "ap-mesa-sig", "ap-mesa-lc"].forEach((id) => apEl(id).addEventListener("change", () => { apToDesign(); apChanged(); }));
  // the full-solver settings change nothing in Stage A: save them, show or hide the Run button, solve nothing
  ["ap-full", "ap-full-n"].forEach((id) => apEl(id).addEventListener("change", () => { apToDesign(); S.dirty = true; persist(); apRender(); }));
  apEl("ap-mesa-fill").addEventListener("change", (e) => {
    const k = e.target.dataset.k; if (!k || !S.design) return;
    apToDesign();
    const m = S.design.aperture.mesa, spec = m.fill || { material: "Air" }, f = k.split(".")[1], val = e.target.value;
    if (f === "material") m.fill = val === "__fixed" ? { index_mode: "fixed", n_real: spec.index_mode === "fixed" ? spec.n_real : 1.54, n_imag: 0 } : { material: val, x: 0, y: 0 };
    else m.fill = Object.assign({}, spec, { [f]: Number(val) });
    apMesaFillUI(); apChanged();
  });
  apEl("ap-add").addEventListener("change", apAddLayer);
  apEl("ap-xs-field").addEventListener("change", apXSec);
  apEl("ap-xs-modes").addEventListener("change", apXSec);
  apEl("ap-xs-png").addEventListener("click", () => apXsExport("png"));
  apEl("ap-xs-svg").addEventListener("click", () => apXsExport("svg"));
  new ResizeObserver(() => { const h = apEl("ap-xsec"), w = h.clientWidth; if (AP.xsSVG && Math.abs(w - (h._w || 0)) > 8) { h._w = w; apXSec(); } }).observe(apEl("ap-xsec"));
  apEl("ap-mode").addEventListener("change", () => apModePlots(AP.res));
  apEl("ap-cut-dir").addEventListener("change", () => {
    AP.cut.dir = apEl("ap-cut-dir").value;
    AP.cut.pos = 0;                                   // a position (µm) and an angle (°) don't carry over
    apEl("ap-cut-pos").value = AP.cut.pos; apCutLabels(); apModePlots(AP.res);
  });
  apEl("ap-cut-pos").addEventListener("change", () => { const v = Number(apEl("ap-cut-pos").value); AP.cut.pos = Number.isFinite(v) ? v : 0; apModePlots(AP.res); });
  apFromDesign();
}

function apToDesign() {
  if (!S.design) return;
  const d = apEl("ap-d").value.trim(), wa = apEl("ap-wa").value.trim();
  const a = { enabled: apEl("ap-on").checked, diameter_um: d === "" ? null : Number(d), dispersion: apEl("ap-disp").value };
  if (wa !== "" && Number(wa) !== 0) a.clad_well_alpha = Number(wa);
  apEl("ap-full-go").style.display = apEl("ap-full").checked ? "" : "none";
  if (apEl("ap-full").checked) { a.full_solver = true; a.full_modes = Math.min(6, Math.max(1, Math.round(Number(apEl("ap-full-n").value) || 2))); }
  const old = (S.design.aperture && S.design.aperture.mesa) || {}, md = apEl("ap-mesa-d").value.trim(), mdep = apEl("ap-mesa-dep").value.trim();
  if (apEl("ap-mesa-on").checked || old.diameter_um != null)
  {
    a.mesa = { enabled: apEl("ap-mesa-on").checked, diameter_um: md === "" ? null : Number(md), etch_depth_um: mdep === "" ? null : Number(mdep), fill: old.fill || { material: "Air" } };
    const sg = apEl("ap-mesa-sig").value.trim(), lcv = apEl("ap-mesa-lc").value.trim();
    if (sg !== "" || lcv !== "") a.mesa.roughness = { sigma_nm: sg === "" ? null : Number(sg), lc_nm: lcv === "" ? null : Number(lcv) };
  }
  S.design.aperture = a;
}

function apFromDesign() {
  const a = (S.design && S.design.aperture) || {};
  apEl("ap-on").checked = !!a.enabled;
  apEl("ap-d").value = a.diameter_um ?? 5;
  apEl("ap-disp").value = a.dispersion === "hadley" ? "hadley" : "dispersive";
  apEl("ap-wa").value = a.clad_well_alpha ?? 0;
  apEl("ap-full").checked = !!a.full_solver;
  apEl("ap-full-go").style.display = a.full_solver ? "" : "none";
  apEl("ap-full-n").value = a.full_modes ?? 2;
  const m = a.mesa || {};
  apEl("ap-mesa-on").checked = !!m.enabled;
  apEl("ap-mesa-d").value = m.diameter_um ?? "";
  apEl("ap-mesa-dep").value = m.etch_depth_um ?? "";
  apEl("ap-mesa-sig").value = (m.roughness && m.roughness.sigma_nm) ?? "";
  apEl("ap-mesa-lc").value = (m.roughness && m.roughness.lc_nm) ?? "";
  apMesaFillUI();
  AP.res = null;
  apLayersUI();
  apRender();
}

// every leaf layer of the stack with a readable path; groups that repeat are named with their count
function apLeaves(items = S.design.stack, prefix = "", out = []) {
  for (const it of items) {
    if (it.kind === "group") apLeaves(it.children, `${prefix}${it.name}${+it.repeats !== 1 ? ` (×${it.repeats})` : ""} / `, out);
    else out.push({ L: it, path: prefix + it.name });
  }
  return out;
}

function apGuessKind(L) {
  const nm = (L.name || "").toLowerCase();
  if (/\btj\b|tunnel/.test(nm)) return "tj_etched";
  if (["SiO2", "Si3N4", "Al2O3", "Al2O3_film", "HfO2", "Ta2O5", "TiO2", "Nb2O5"].includes(L.material) || L.layer_type === "dielectric") return "dielectric";
  if (/^AlGaAs/.test(L.material) && +L.x >= 0.9) return "oxide";
  if (/ox/.test(nm)) return "oxide";
  return "custom";
}

function apAddLayer() {
  const id = +apEl("ap-add").value; apEl("ap-add").value = "";
  const hit = apLeaves().find((x) => x.L._id === id);
  if (!hit) return;
  hit.L.aperture = { kind: apGuessKind(hit.L) };
  if (!S.design.aperture || !S.design.aperture.diameter_um) {
    apEl("ap-on").checked = true; if (!apEl("ap-d").value) apEl("ap-d").value = 5; apToDesign();
  }
  apChanged(); apLayersUI();
}

function apMesaFillUI() {
  const m = (S.design && S.design.aperture && S.design.aperture.mesa) || {};
  apEl("ap-mesa-fill").innerHTML = `<span title="What fills the etched region outside the mesa">Fill</span> ${apMatSelect(m.fill || { material: "Air" }, "fill")}`;
}

function apMatSelect(spec, key) {
  const fixed = spec && spec.index_mode === "fixed";
  const cur = fixed ? "__fixed" : (spec && spec.material) || "";
  const m = !fixed && S.matByKey[cur];
  return `<select data-k="${key}.material"><option value="__fixed" ${fixed ? "selected" : ""}>custom index (n, k)</option>${matOptions(cur).replace(/<option value="Generic"[^>]*>[^<]*<\/option>/, "")}</select>`
    + (fixed ? ` n <input type="number" step="any" data-k="${key}.n_real" value="${spec.n_real ?? ""}" title="Real part of the refractive index"> k <input type="number" step="any" min="0" data-k="${key}.n_imag" value="${spec.n_imag ?? 0}" title="Extinction coefficient (k > 0 means loss)">`
      : (m && m.x_label ? ` ${esc(m.x_label)} <input type="number" step="any" data-k="${key}.x" value="${spec.x ?? 0}">` : "")
      + (m && m.y_label ? ` ${esc(m.y_label)} <input type="number" step="any" data-k="${key}.y" value="${spec.y ?? 0}">` : ""));
}

// rows of the aperture-layer table: kind, what the cladding (and, for custom, the core) holds, cladding thickness
function apLayersUI() {
  if (!S.design) return;
  const leaves = apLeaves();
  const marked = leaves.filter((x) => x.L.aperture);
  apEl("ap-add").innerHTML = `<option value="">${marked.length ? "another layer (optional)…" : "choose the aperture layer…"}</option>` + leaves.filter((x) => !x.L.aperture)
    .map((x) => `<option value="${x.L._id}">${esc(uniLabel(x.path))}</option>`).join("");
  if (!marked.length) { apEl("ap-layers").innerHTML = `<p class="note" style="margin:4px 12px">No aperture layer yet. Pick the layer that forms the aperture (for example the Al<sub>0.98</sub>Ga<sub>0.02</sub>As oxidation layer, the tunnel-junction layers, or the SiO<sub>2</sub> aperture layer) in <b>Add</b>.</p>`; return; }
  let h = `<table class="ap-layers"><colgroup><col style="width:24%"><col style="width:25%"><col style="width:14%"><col><col style="width:40px"></colgroup><thead><tr><th>Layer</th><th>Aperture type</th><th>Inside (core)</th><th>Outside (cladding)</th><th></th></tr></thead><tbody>`;
  for (const { L, path } of marked) {
    const a = L.aperture, k = a.kind || "custom", [c0, k0, rep] = AP_RULE[k] || AP_RULE.custom;
    const core = a.core || c0, clad = a.clad || k0;
    const actSel = (which, cur) => `<select data-k="${which}">${AP_ACT.map(([v, t]) => `<option value="${v}" ${v === cur ? "selected" : ""}>${t}</option>`).join("")}</select>`;
    const coreCell = k === "custom" ? actSel("core", core) + (core === "replace" ? " " + apMatSelect(a.core_material || { material: "Air" }, "core_material") : "")
      : core === "remove" ? "absent" : "as entered";
    const cladSpec = a.clad_material || (rep ? { material: rep } : { material: "Air" });
    const fixedClad = { air_gap: "air" }[k];
    const cladCell = k === "custom" ? actSel("clad", clad) + (clad === "replace" ? " " + apMatSelect(cladSpec, "clad_material") : "")
      : fixedClad ? fixedClad
      : k === "oxide" ? `<span title="The oxidized layer outside the aperture. Default AlOx (Knopp et al. 1998). Choose another material, or a custom index (n, k) for a measured oxide, e.g. in InP or GaN devices.">${apMatSelect(cladSpec, "clad_material")}</span>`
      : k === "tj_regrown" ? `<span title="The material grown over the etched tunnel junction (InP by default)">${apMatSelect(cladSpec, "clad_material")}</span>`
      : clad === "remove" ? "absent" : "as entered";
    const thk = clad === "remove" || k === "air_gap" ? "" : `<div class="ap-thk" title="Thickness of this layer outside the aperture, if it differs from the layer as entered (e.g. oxide shrinkage: about 7% for Al0.98Ga0.02As and 12–13% for AlAs, Choquette et al. 1997). Blank = same as entered.">thickness <input type="number" step="any" min="0" data-k="clad_thickness_nm" value="${a.clad_thickness_nm ?? ""}" placeholder="same"> nm${a.clad_thickness_nm != null ? ` <button class="btn sm" data-act="same" title="Back to the thickness as entered">same as inside</button>` : ""}</div>`;
    const tp = a.taper || {}, tl = +tp.length_um > 0 ? tp.length_um : "";
    const taper = core !== "keep" ? "" : `<div class="ap-thk" title="Tapered aperture: the layer changes gradually from as entered (at the tip, r = D/2, the measured aperture edge) to its full outside form at r = D/2 + taper length. Linear: a wedge. Parabolic: a rounded tip (thickness grows as the square root of the distance from the tip). Blank = abrupt.">taper <input type="number" step="any" min="0" data-k="taper.length_um" value="${tl}" placeholder="none" style="width:58px"> µm${tl !== "" ? ` <select data-k="taper.profile"><option value="linear" ${tp.profile !== "parabolic" ? "selected" : ""}>linear</option><option value="parabolic" ${tp.profile === "parabolic" ? "selected" : ""}>parabolic</option></select> <label title="Adjacent aperture layers of the same type and taper are etched as one unit: one wedge through their combined thickness, its tip in the middle (for example the n++ and p++ halves of a tunnel junction). Tick to taper this layer on its own, its tip in its own middle."><input type="checkbox" data-k="taper.separate" ${tp.separate ? "checked" : ""}> on its own</label>` : ""}</div>`;
    h += `<tr data-id="${L._id}"><td class="ap-path">${subHTML(path)}</td><td><select data-k="kind" title="${esc((AP_KINDS.find((x) => x[0] === k) || AP_KINDS[5])[2])}">${AP_KINDS.map(([v, t, tip]) => `<option value="${v}" title="${esc(tip)}" ${v === k ? "selected" : ""}>${esc(t)}</option>`).join("")}</select>${taper}</td>`
      + `<td>${coreCell}</td><td>${cladCell}${thk}</td><td><button class="btn sm" data-act="rm" title="Remove this layer from the aperture">✕</button></td></tr>`;
  }
  apEl("ap-layers").innerHTML = h + "</tbody></table>";
  apEl("ap-layers").querySelectorAll("tr[data-id]").forEach((tr) => {
    const L = marked.find((x) => String(x.L._id) === tr.dataset.id).L;
    tr.querySelector("[data-act=rm]").addEventListener("click", () => { delete L.aperture; apChanged(); apLayersUI(); });
    const same = tr.querySelector("[data-act=same]");
    if (same) same.addEventListener("click", () => { delete L.aperture.clad_thickness_nm; apChanged(); apLayersUI(); });
    tr.querySelectorAll("[data-k]").forEach((el) => el.addEventListener("change", () => { apEdit(L, el.dataset.k, el.type === "checkbox" ? el.checked : el.value); apChanged(); apLayersUI(); }));
  });
}

function apEdit(L, key, val) {
  const a = L.aperture;
  if (key === "kind") { L.aperture = { kind: val }; if (a.clad_thickness_nm != null) L.aperture.clad_thickness_nm = a.clad_thickness_nm; if (a.taper) L.aperture.taper = a.taper; return; }
  if (key === "taper.length_um") { const v = Number(val); if (val === "" || !(v > 0)) delete a.taper; else a.taper = Object.assign({ profile: "linear" }, a.taper, { length_um: v }); return; }
  if (key === "taper.profile") { a.taper = Object.assign({}, a.taper, { profile: val }); return; }
  if (key === "taper.separate") { a.taper = Object.assign({}, a.taper); if (val) a.taper.separate = true; else delete a.taper.separate; return; }
  if (key === "core" || key === "clad") {
    a[key] = val;
    if (val === "replace" && !a[key + "_material"]) a[key + "_material"] = { material: "Air", x: 0, y: 0 };
    return;
  }
  if (key === "clad_thickness_nm") { if (val === "") delete a.clad_thickness_nm; else a.clad_thickness_nm = Math.max(0, Number(val)); return; }
  const [obj, f] = key.split(".");
  const rep = (AP_RULE[a.kind] || [])[2];
  const spec = a[obj] || (obj === "clad_material" && rep ? { material: rep } : { material: "Air" });
  if (f === "material") a[obj] = val === "__fixed" ? { index_mode: "fixed", n_real: spec.index_mode === "fixed" ? spec.n_real : 1.6, n_imag: 0 } : { material: val, x: 0, y: 0 };
  else a[obj] = Object.assign({}, spec, { [f]: Number(val) });
}

function apRun() {
  const a = S.design && S.design.aperture;
  AP.res = null; AP.err = null;
  if (AP.full) {                                         // a full solve of the previous settings is now stale
    clearInterval(AP.full.timer); AP.full = null; bgCancel();
    const st = document.getElementById("ap-full-status"); if (st) st.textContent = "Stopped: the settings changed. Press Run full solver again.";
  }
  const gen = (AP.gen = (AP.gen || 0) + 1);
  if (a && a.enabled && apLeaves().some((x) => x.L.aperture) && a.diameter_um > 0) {
    try { AP.res = call("aperture_analysis", designJSON(), JSON.stringify({ no_full: true })); }
    catch (e) { AP.err = e.message; }
    // warnings are shown in the results (they used to flash as a toast and vanish)
    // the mode-versus-diameter curves are a second, separate solve, so the results above appear first
  }
  apRender();
  if (AP.res && (AP.res.guiding === "guiding" || AP.res.guiding === "anti-guiding" || AP.res.mesa)) apCurves(gen);   // runs after the next paint (withBusy)
  // the full solve (minutes for wide or mesa apertures) runs only when the Run full solver button is pressed
}

// optional full solve (aperture diffraction and scattering loss): a third call, after the results and curves
function apFull(gen) {
  if (!AP.res || !AP.res.modes || !AP.res.modes.length) return;
  if (AP.full) bgCancel();                                  // a new run replaces one still going
  const run = { gen, t0: Date.now(), stage: "starting" };
  AP.full = run;
  const tick = () => {
    const el = document.getElementById("ap-full-status");
    if (!el || AP.full !== run) return;
    const t = Math.round((Date.now() - run.t0) / 1000);
    el.innerHTML = `<span class="spin"></span> ${run.stage === "loading" ? "starting the background engine" : "solving"}… ${t} s <button class="btn" id="ap-full-cancel">Cancel</button>`;
    document.getElementById("ap-full-cancel").onclick = () => { bgCancel(); };
  };
  run.timer = setInterval(tick, 1000); tick();
  const done = (msg) => {
    clearInterval(run.timer);
    if (AP.full === run) AP.full = null;
    const el = document.getElementById("ap-full-status"); if (el && !AP.full) el.innerHTML = msg || "";
  };
  bgCall("aperture_analysis", [designJSON(), "{}"], (st) => { run.stage = st; tick(); }).then((r) => {
    const secs = Math.round((Date.now() - run.t0) / 1000);
    if (AP.full !== run) return;
    if (gen !== AP.gen || !AP.res) { done("The design changed while solving: press Run full solver again."); return; }
    AP.res.full = r.full;
    (r.modes || []).forEach((m, i) => { const t = AP.res.modes[i]; if (t && t.name === m.name) for (const k of ["lambda_full", "gth_full", "tau_full_ps", "alpha_edge"]) if (m[k] != null) t[k] = m[k]; });
    const extra = (r.warnings || []).filter((w) => /full solver/i.test(w) && !AP.res.warnings.includes(w)); AP.res.warnings.push(...extra);
    done(`Done in ${secs} s.`);
    apRender();
  }).catch((e) => {
    if (AP.full !== run) return;
    done(e.message === "cancelled" ? "Cancelled." : "");
    if (e.message !== "cancelled") toast(`Full solver: ${e.message}`, true, 9000);
  });
}

// 64 diameters, geometrically spaced from 0.8 µm to 2D: dense at small D, where modes approach cutoff and
// bend sharply (a coarse grid draws a false kink there), sparse at large D, where the curves are smooth
function apCurves(gen) {
  const a = S.design && S.design.aperture, res = AP.res;
  if (gen !== AP.gen || !res || !a) return;
  const D = +a.diameter_um, top = Math.max(2 * D, 10), Ds = [];
  for (let k = 0; k < 64; k++) Ds.push(+(0.8 * Math.pow(top / 0.8, k / 63)).toFixed(4));
  withBusy(() => {
    let r = null;
    try { r = call("aperture_analysis", designJSON(), JSON.stringify({ no_full: true, diameters: Ds, threshold: false, names: (res.modes || []).slice(0, 8).map((m) => m.name) })); }
    catch (e) { return; }
    if (gen !== AP.gen || AP.res !== res || !r || !r.vs_diameter) return;
    res.vs_diameter = r.vs_diameter;
    if (res.modes && res.modes.length) apVsD(res); else apRender();
  }, "Computing mode curves…");
}

function apRender() {
  const out = apEl("ap-out"); if (!out || !S.design) return;
  apXSec();
  const a = S.design.aperture || {};
  const plots = ["plot-ap-map", "plot-ap-3d", "plot-ap-cut", "plot-ap-radial", "plot-ap-vsd"];
  const hidePlots = () => { plots.forEach((id) => { const el = apEl(id); el.parentElement.style.display = "none"; Plotly.purge(el); }); };
  if (!a.enabled) { out.innerHTML = `<p class="note">Off. Tick <b>Use the aperture model</b>, enter the diameter and add the aperture layer(s). The design is then solved inside the aperture (core) and outside it (cladding); the difference of the two resonances is the lateral index step (Hadley 1995), and the lateral modes are those of a step-index cylinder. Nothing on this tab changes any other result.</p>`; hidePlots(); return; }
  if (AP.err) { out.innerHTML = `<p class="note" style="color:#c92a2a">${richText(AP.err)}</p>`; hidePlots(); return; }
  const r = AP.res;
  if (!r) { out.innerHTML = `<p class="note">${apLeaves().some((x) => x.L.aperture) ? (a.diameter_um > 0 ? "Computing…" : "Enter the aperture diameter.") : "Add the aperture layer(s) above."}</p>`; hidePlots(); return; }
  const flag = r.guiding === "guiding" ? `Index guiding: Δn<sub>eff</sub> = +${fmt(r.dn_eff, 3)}` : r.guiding === "anti-guiding" ? `Anti-guiding: Δn<sub>eff</sub> = ${fmt(r.dn_eff, 3)}` : "No lateral index step";
  const row = (lab, c, cl, u, def) => `<tr><td>${lab}</td><td class="n">${c}</td><td class="n">${cl}</td><td>${u || ""}</td><td class="def">${def || ""}</td></tr>`;
  const f = (v, d = 6) => (v == null || !Number.isFinite(v) ? "—" : fmt(v, d));
  let h = `<div class="ap-flag-row"><div class="ap-flag ${r.guiding}">${flag}</div><button class="btn sm" id="ap-csv" title="All results of this tab as CSV">CSV</button></div>`;
  h += `<table class="t res-table"><colgroup><col style="width:27%"><col style="width:13%"><col style="width:13%"><col style="width:7%"><col></colgroup><thead><tr><th>Quantity</th><th class="r">Core stack (1D)</th><th class="r">Cladding stack (1D)</th><th>Unit</th><th>Definition</th></tr></thead><tbody>`;
  h += row("Cold-cavity resonance λ", f(r.lambda_core, 7), f(r.lambda_clad, 7), "nm", "real part of the quasi-normal mode of each 1D stack (wells unpumped)");
  h += row("Field-weighted index √⟨n²⟩", f(r.n_core, 5), "", "", "|E|²-weighted over the core stack; reference for n<sub>eff</sub>");
  h += row("Field-weighted group index", f(r.ng_core, 5), f(r.ng_clad, 5), "", "⟨n n<sub>g</sub>⟩/⟨n⟩ (wells: n<sub>g</sub> = n)");
  h += row("Photon lifetime τ<sub>p</sub> (cold)", f(r.tau_core_ps, 4), f(r.tau_clad_ps, 4), "ps", "each 1D stack on its own, as if it filled the whole plane (no gain); a lateral mode's lifetime is in the mode table below");
  h += row("Quality factor Q", f(r.Q_core, 5), f(r.Q_clad, 5), "", "Re λ / (2 Im λ)");
  h += `<tr class="sec"><td colspan="5">Lateral waveguide</td></tr>`;
  const one = (lab, v, u, def) => `<tr><td>${lab}</td><td class="n" colspan="2">${v}</td><td>${u || ""}</td><td class="def">${def || ""}</td></tr>`;
  h += one("Resonance shift Δλ = λ<sub>core</sub> − λ<sub>clad</sub>", f(r.dlambda, 5), "nm", "&gt; 0: the core resonates at the longer wavelength → index guiding; &lt; 0 → anti-guiding");
  h += one("Effective index n<sub>eff,core</sub> / n<sub>eff,clad</sub>", `${f(r.n_core, 6)} / ${f(r.n_clad, 6)}`, "", r.dispersion === "hadley" ? "n<sub>eff,core</sub>² − n<sub>eff,clad</sub>² = 2⟨n²⟩Δλ/λ (Hadley)" : "n<sub>eff,core</sub>² − n<sub>eff,clad</sub>² = ν<sub>core</sub> − ν<sub>clad</sub>, ν<sub>i</sub> = ⟨n n<sub>g</sub>⟩<sub>i</sub>(1 − λ²/λ<sub>i</sub>²) (effective frequency)");
  h += one("Δn<sub>eff</sub> = n<sub>eff,core</sub> − n<sub>eff,clad</sub>", f(r.dn_eff, 5), "", `Δn<sub>eff</sub>/n<sub>eff</sub> = ${f(r.dn_rel, 4)}; Hadley's n̄Δλ/λ = ${f(r.dn_hadley, 4)} for comparison`);
  if (r.guiding === "guiding") {
    if (r.taper) h += one("Taper", `${f(r.taper.length_um, 4)} µm, ${r.taper.layers.map((x) => x.profile).join(" / ")}`, "", `the index step builds up over ${r.taper.r_um.length} rings between r = D/2 and D/2 + taper length, each a local 1D solve; the modes below are those of this graded profile (finite-volume radial solver), while V and the single-mode limit below are for the abrupt step`);
    h += one("Normalized frequency V", f(r.V, 5), "", "k<sub>0</sub> a √(n<sub>eff,core</sub>² − n<sub>eff,clad</sub>²), a = D/2; single-mode for V &lt; 2.405");
    h += one("Single-mode diameter limit", f(r.d_single_mode_um, 4), "µm", "D at which V = 2.405 (LP<sub>11</sub> cutoff)");
    if (r.gth_core != null) h += one("Threshold gain of the core stack (1D)", f(r.gth_core, 5), "cm<sup>−1</sup>", "plane-wave threshold of the core stack (the Results tab value when the core is the design as entered)");
  }
  if (r.mesa) {
    const M = r.mesa;
    h += `<tr class="sec"><td colspan="5">Mesa sidewall</td></tr>`;
    h += one("Mesa diameter / etch depth", `${f(M.diameter_um, 4)} / ${f(M.etch_depth_um, 4)}`, "µm", `the etch ends in ${esc(M.ends_in)} (the stack outside the aperture is ${f(M.stack_nm / 1000, 4)} µm thick); fill ${esc(apXsMatName(M.fill))}, n = ${f(M.n_fill, 4)}`);
    h += one("Gap from the aperture edge to the wall", f(M.wall_gap_um, 4), "µm", r.taper ? "from the end of the taper" : "D<sub>mesa</sub>/2 − D/2");
    h += one("Index step of the etched region Δε", f(M.d_eps, 4), "", "ν<sub>mesa</sub> = ν<sub>clad</sub> + Δε, Δε = ⟨ε<sub>fill</sub> − ε⟩ over the etched-off layers, weighted by the cladding stack’s |E|² (first-order effective index)");
    h += one("Share of the cladding |E|² that is etched away", f(M.etched_share, 4), "", "how much of the vertical standing wave lies above the etch depth");
  }
  h += `</tbody></table>`;
  if (r.warnings && r.warnings.length) h += `<div class="note" style="color:#a61e4d;border-left:3px solid #e8590c;padding-left:8px;margin:6px 0">${r.warnings.map((w) => `<p style="margin:2px 0">⚠ ${esc(w)}</p>`).join("")}</div>`;
  if (r.note) h += `<p class="note" style="color:#a61e4d">${r.note}</p>`;
  if (r.modes && r.modes.length) {
    const ms = !!r.mesa, rr = !!(r.mesa && r.mesa.roughness), lk = r.modes.some((m) => m.leaky), e = (v) => (v == null || !Number.isFinite(v) ? "—" : v === 0 ? "0" : v.toExponential(2));
    h += `<div class="table-scroll"><table class="t res-table ap-modes" style="margin-top:6px"><thead><tr><th>Mode</th><th class="r">λ (nm)</th><th class="r">Δλ from LP<sub>01</sub> (nm)</th><th class="r">Lateral confinement Γ<sub>lat</sub></th><th class="r">Photon lifetime τ<sub>p</sub> (cold, ps)</th><th class="r">Threshold g<sub>th</sub> (cm<sup>−1</sup>)</th>${lk ? `<th class="r" title="Power the leaky mode loses sideways into the cladding, effective-index estimate (included in τp and gth; it overstates the leakage, run the full solver for the real value)">Lateral leakage α (cm<sup>−1</sup>)</th>` : ""}${ms ? `<th class="r" title="Fraction of the mode's power beyond the mesa wall (in the etched region)">Power beyond the wall</th><th class="r" title="|E|² at the mesa wall relative to the mode's peak">|E|² at the wall / peak</th>${rr ? `<th class="r" title="Scattering loss of the mode by the rough sidewall (included in τp and gth)">Sidewall loss α (cm<sup>−1</sup>)</th>` : ""}` : ""}<th class="r">u, w</th><th class="r">Degeneracy</th></tr></thead><tbody>`;
    r.modes.forEach((m, i) => { h += `<tr><td><span style="display:inline-block;width:12px;height:3px;background:${AP_COLORS[i % AP_COLORS.length]};vertical-align:middle;margin-right:6px"></span>LP<sub>${m.l}${m.m}</sub></td><td class="n">${f(m.lambda, 7)}</td><td class="n">${f(m.dlambda_01, 4)}</td><td class="n">${f(m.gamma_lat, 4)}</td><td class="n">${f(m.tau_ps, 4)}</td><td class="n">${m.gth == null && r.gth_core != null ? "not reached" : f(m.gth, 5)}</td>${lk ? `<td class="n">${m.alpha_leak == null ? "—" : f(m.alpha_leak, 4)}</td>` : ""}${ms ? `<td class="n">${e(m.p_wall)}</td><td class="n">${e(m.I_wall)}</td>${rr ? `<td class="n">${m.alpha_rough == null ? "—" : m.alpha_rough < 0.005 ? "≈ 0" : f(m.alpha_rough, 3)}</td>` : ""}` : ""}<td class="n">${m.leaky ? "leaky" : m.u == null ? "graded" : `${f(m.u, 4)}, ${f(m.w, 4)}`}</td><td class="n">${m.degeneracy}</td></tr>`; });
    h += `</tbody></table></div><p class="note">Per-mode lifetime and threshold: the mode's decay rate is the field-weighted mean of the core and cladding rates, 1/τ<sub>p</sub> = Γ<sub>w</sub>/τ<sub>core</sub> + (1 − Γ<sub>w</sub>)/τ<sub>clad</sub> with Γ<sub>w</sub> = N<sub>core</sub>P<sub>core</sub>/(N<sub>core</sub>P<sub>core</sub> + N<sub>clad</sub>P<sub>clad</sub>) (first-order effective frequency); this is the lifetime of the whole apertured cavity for that mode. Gain is only in the core wells; the wells outside are unpumped. ${lk ? "Anti-guided aperture: the modes are leaky (finite-volume solver closed by an absorbing layer, Γ<sub>lat</sub> = share of the mode's power inside the aperture). Their lateral leakage is included in τ<sub>p</sub> and g<sub>th</sub>, but as an effective-index estimate it overstates the leakage (g<sub>th</sub> 1.4–1.7× too high on the Hashemi et al. (2014) GaN cavities, against a rigorous vectorial solver); tick <b>Full solver</b> for the real value, which agrees with that solver to about 5%." : "Diffraction and scattering at the aperture edge are not included here (tick <b>Full solver</b> for them), so these thresholds are lower bounds and lifetimes upper bounds. Weak-guidance LP modes (Gloge 1971)."}${r.mesa ? " Mesa: the etched region is a third lateral region (ν<sub>clad</sub> + Δε)" + (r.mesa.roughness ? ` Sidewall roughness (σ = ${f(r.mesa.roughness.sigma_nm, 3)} nm, L<sub>c</sub> = ${f(r.mesa.roughness.lc_nm, 3)} nm): each mode's scattering loss by the rough wall (first-order volume-current method, see the manual) is included in its τ<sub>p</sub> and g<sub>th</sub> and listed in its own column.` : " Sidewall roughness is off (enter σ and L<sub>c</sub> to add its scattering loss); it grows with |E|² at the wall shown here.") : ""}</p>`;
  }
  const fm = (r.modes || []).filter((m) => m.gth_full != null);
  if (fm.length) {
    const F = r.full || {};
    h += `<div class="ap-sub"><b>Full solution: aperture diffraction and scattering loss included</b></div><div class="table-scroll"><table class="t res-table ap-modes"><thead><tr><th>Mode</th><th class="r">λ (nm)</th><th class="r">Shift from Stage A (pm)</th><th class="r">Threshold g<sub>th</sub> (cm<sup>−1</sup>)</th><th class="r">Increase over Stage A</th><th class="r">Photon lifetime τ<sub>p</sub> (cold, ps)</th><th class="r" title="Extra modal loss from the aperture edge, in the same units as α_i + α_m: (1/τ_full − 1/τ_StageA) n_g / c">Aperture loss α<sub>ap</sub> (cm<sup>−1</sup>)</th></tr></thead><tbody>`;
    fm.forEach((m) => { const i = r.modes.indexOf(m); h += `<tr><td><span style="display:inline-block;width:12px;height:3px;background:${AP_COLORS[i % AP_COLORS.length]};vertical-align:middle;margin-right:6px"></span>LP<sub>${m.l}${m.m}</sub></td><td class="n">${f(m.lambda_full, 7)}</td><td class="n">${f(1000 * (m.lambda_full - m.lambda), 3)}</td><td class="n">${f(m.gth_full, 5)}</td><td class="n">${m.gth ? f(100 * (m.gth_full / m.gth - 1), 3) + " %" : "—"}</td><td class="n">${f(m.tau_full_ps, 4)}</td><td class="n">${m.alpha_edge != null && m.alpha_edge < 0.05 ? `<span title="Below the solver's resolution (${f(m.alpha_edge, 2)} cm⁻¹): no measurable edge loss">≈ 0</span>` : f(m.alpha_edge, 3)}</td></tr>`; });
    h += `</tbody></table></div><p class="note">Scalar eigenmode expansion of the whole cavity (no effective-index separation): ${F.basis} lateral modes on r ≤ ${f(F.R_um, 3)} µm plus an absorbing layer, solved in ${f(F.seconds, 2)} s. On the Bienstman et al. (2001) benchmark it lands among the full-wave models. ${fm.some((m) => m.leaky) ? "For these leaky modes α<sub>ap</sub> is the whole lateral loss (leakage and edge diffraction), and “Increase over Stage A” is negative where Stage A's leakage estimate is too high." : "Stage A thresholds miss this loss; it grows quickly as the aperture shrinks."}</p>`;
  } else if (S.design.aperture.full_solver && r.modes && r.modes.length && AP.full) h += `<p class="note">Full solver running in the background (see the status next to the Full solver box); the page stays usable.</p>`;
  else if (S.design.aperture.full_solver && r.modes && r.modes.length) h += `<p class="note">Not yet solved for this design: press <b>Run full solver</b> (next to the Full solver box above, or <button id="ap-full-run" class="btn">here</button>); it runs only when you press it. It adds the aperture-edge loss for the first ${S.design.aperture.full_modes || 2} mode(s). It runs in the background (the page stays usable) and can take minutes for a wide, tapered or mesa aperture; it is not re-run automatically after an edit.</p>`;
  out.innerHTML = h;
  apEl("ap-csv").addEventListener("click", apCSV);
  const fr = document.getElementById("ap-full-run");
  if (fr) fr.addEventListener("click", () => apFull(AP.gen));
  const sel = apEl("ap-mode"), prev = sel.value;
  sel.innerHTML = (r.modes || []).map((m, i) => `<option value="${i}">LP${apSubDigits(`${m.l}${m.m}`)}</option>`).join("");
  if (prev && +prev < (r.modes || []).length) sel.value = prev;
  if (!(r.modes && r.modes.length)) {
    hidePlots();
    // the mode-versus-diameter curves still show where modes appear at other diameters
    const v = r.vs_diameter;
    if (v && Object.values(v.lambda).some((ys) => ys.some((y) => y != null))) { apEl("plot-ap-vsd").parentElement.style.display = ""; apVsD(r); }
    return;
  }
  plots.forEach((id) => { apEl(id).parentElement.style.display = ""; });
  apRadial(r); apModePlots(r); apVsD(r);
}

function apCutLabels() {
  const d = AP.cut.dir;
  apEl("ap-cut-lab").innerHTML = d === "v" ? "at x =" : d === "a" ? "angle φ =" : "at y =";
  apEl("ap-cut-unit").textContent = d === "a" ? "°" : "µm";
}

// the selected mode: 2D map, 3D surface and line cut
function apModePlots(r) { apMap(r); ap3D(r); apCut(r); }

// |E|² of mode m at (x, y): radial profile (normalized to 1 at its peak) times cos²(lφ)
function apIntensity(m, x, y) {
  const dr = m.r_um[1] - m.r_um[0], rr = Math.hypot(x, y), k = rr / dr, k0 = Math.floor(k);
  const Ir = k0 + 1 < m.I.length ? m.I[k0] + (m.I[k0 + 1] - m.I[k0]) * (k - k0) : 0;
  return m.l ? Ir * Math.cos(m.l * Math.atan2(y, x)) ** 2 : Ir;
}
function apMode(r) { return r && r.modes && r.modes.length ? r.modes[Math.min(+apEl("ap-mode").value || 0, r.modes.length - 1)] : null; }
function apHalfWidth(r, m) {
  const a = r.diameter_um / 2, w = Math.max(1.6 * a, a + 1.5);
  // with a mesa wall nearby, show it (and a little beyond)
  const wm = r.mesa && r.mesa.diameter_um / 2 < 2.5 * a ? Math.max(w, 1.05 * r.mesa.diameter_um / 2) : w;
  return Math.min(m.r_um[m.r_um.length - 1], wm);
}
function apGrid(m, R, N) {
  const xs = []; for (let i = 0; i < N; i++) xs.push(-R + 2 * R * i / (N - 1));
  return { xs, z: xs.map((y) => xs.map((x) => apIntensity(m, x, y))) };
}

// end points of the line cut inside the square of half width R (pos: y for horizontal, x for vertical, φ in degrees)
function apCutLine(R) {
  const c = AP.cut;
  if (c.dir === "v") return { x0: c.pos, y0: -R, x1: c.pos, y1: R, label: `x = ${fmt(c.pos, 3)} µm`, axis: "y (µm)" };
  if (c.dir === "a") {
    const t = c.pos * Math.PI / 180, ux = Math.cos(t), uy = Math.sin(t), L = R / Math.max(Math.abs(ux), Math.abs(uy));
    return { x0: -L * ux, y0: -L * uy, x1: L * ux, y1: L * uy, label: `through the center at φ = ${fmt(c.pos, 3)}°`, axis: "Distance from the center along the line (µm)" };
  }
  return { x0: -R, y0: c.pos, x1: R, y1: c.pos, label: `y = ${fmt(c.pos, 3)} µm`, axis: "x (µm)" };
}

function ap3D(r) {
  const el = apEl("plot-ap-3d"), m = apMode(r); if (!m) return;
  const a = r.diameter_um / 2, R = apHalfWidth(r, m), { xs, z } = apGrid(m, R, 71);
  const ring = []; for (let i = 0; i <= 96; i++) ring.push(2 * Math.PI * i / 96);
  const ax = (t) => ({ title: { text: t, font: { size: 12 } }, nticks: 5, tickfont: { size: 10 }, gridcolor: "#dee2e6", backgroundcolor: "#fff", showbackground: false });
  Plotly.react(el, [
    { type: "surface", x: xs, y: xs, z, colorscale: "Viridis", cmin: 0, cmax: 1, showscale: false, hovertemplate: "x = %{x:.2f} µm<br>y = %{y:.2f} µm<br>|E|² = %{z:.3f}<extra></extra>",
      contours: { z: { show: false } }, lighting: { ambient: 0.75, diffuse: 0.5, specular: 0.1 } },
    { type: "scatter3d", mode: "lines", x: ring.map((t) => a * Math.cos(t)), y: ring.map((t) => a * Math.sin(t)), z: ring.map(() => 0), line: { color: "#c92a2a", width: 4, dash: "dash" }, hoverinfo: "skip", showlegend: false }],
    { font: PLOT_FONT, margin: { l: 0, r: 0, t: 30, b: 0 }, title: { text: `LP<sub>${m.l}${m.m}</sub> |E|², 3D view`, font: { size: 13 }, x: 0.01, xanchor: "left" },
      scene: { xaxis: ax("x (µm)"), yaxis: ax("y (µm)"), zaxis: Object.assign(ax("|E|²"), { range: [0, 1.05] }), aspectmode: "manual", aspectratio: { x: 1, y: 1, z: 0.6 }, camera: { eye: { x: 1.5, y: -1.5, z: 1.0 } } } }, Object.assign({}, PLOT_CONFIG, { scrollZoom: false }));
  if (!el._apWheel) {   // stop the wheel before it reaches the 3D scene (which would swallow it): the page scrolls
    el._apWheel = true;
    el.addEventListener("wheel", (e) => e.stopPropagation(), { capture: true });
  }
  el._cam0 = { eye: { x: 1.5, y: -1.5, z: 1.0 }, center: { x: 0, y: 0, z: 0 }, up: { x: 0, y: 0, z: 1 } };
  const bar = el.previousElementSibling;
  if (bar && bar.classList.contains("plot-bar") && !bar.classList.contains("p3d")) {
    bar.classList.add("p3d");
    bar.querySelectorAll(".pb").forEach((x) => x.classList.toggle("on", x.dataset.pb === "rotate"));
    bar.querySelector('[data-pb="zoom"]').title = "Drag up/down to zoom the 3D view";
  }
}

function apCut(r) {
  const el = apEl("plot-ap-cut"), m = apMode(r); if (!m) return;
  const a = r.diameter_um / 2, R = apHalfWidth(r, m), L = apCutLine(R);
  const n = 501, s = [], I = [], len = Math.hypot(L.x1 - L.x0, L.y1 - L.y0);
  for (let i = 0; i < n; i++) {
    const t = i / (n - 1), x = L.x0 + (L.x1 - L.x0) * t, y = L.y0 + (L.y1 - L.y0) * t;
    s.push(AP.cut.dir === "v" ? y : AP.cut.dir === "a" ? -len / 2 + len * t : x); I.push(apIntensity(m, x, y));
  }
  // where the line crosses the aperture edge
  const off = AP.cut.dir === "a" ? 0 : Math.abs(AP.cut.pos), shapes = [];
  if (off < a) { const h = Math.sqrt(a * a - off * off); [-h, h].forEach((v) => shapes.push({ type: "line", xref: "x", yref: "paper", x0: v, x1: v, y0: 0, y1: 1, line: { color: "#c92a2a", width: 1, dash: "dash" } })); }
  Plotly.react(el, [{ x: s, y: I, mode: "lines", line: { color: "#1c7ed6", width: 2.5 }, hovertemplate: "%{x:.3f} µm<br>|E|² = %{y:.4f}<extra></extra>", showlegend: false }],
    { font: PLOT_FONT, margin: { l: 64, r: 20, t: 30, b: 50 }, title: { text: `LP<sub>${m.l}${m.m}</sub> line cut, ${L.label}`, font: { size: 13 }, x: 0.01, xanchor: "left" },
      xaxis: apAx(L.axis, { range: [s[0], s[n - 1]] }), yaxis: apAx("|E|² (normalized)", { range: [0, 1.05] }), shapes,
      annotations: off < a ? [{ xref: "x", yref: "paper", x: Math.sqrt(a * a - off * off), y: 1, text: "aperture edge", showarrow: false, xanchor: Math.sqrt(a * a - off * off) > 0.6 * len / 2 ? "right" : "left", yanchor: "top", font: { size: 11, color: "#c92a2a" } }] : [] }, PLOT_CONFIG);
}

const apSubDigits = (t) => String(t).replace(/\d/g, (c) => "₀₁₂₃₄₅₆₇₈₉"[c]);
const apAx = (title, extra = {}) => Object.assign({ title: { text: title, standoff: 10 }, automargin: true, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5", zeroline: false }, extra);

// mode legend: inside the plot (at the given corner) for up to 8 modes, outside on the right for more
// Legend inside the plot when its entries fit in the plot's height (about 19 px per entry at 11 px font),
// beside it otherwise. The radial plot has room for a tall legend: r > D/2 is always nearly empty.
function apLegend(n, corner, el) {
  const base = { font: { size: 11 }, bgcolor: "rgba(255,255,255,0.85)", bordercolor: "#ced4da", borderwidth: 1, tracegroupgap: 0, itemwidth: 30 };
  const fit = corner === "tr" ? Math.floor(((el && el.clientHeight) || 360) - 80 - 12) / 19 : 8;
  if (n > fit) return Object.assign(base, { x: 1.02, xanchor: "left", y: 1, yanchor: "top" });
  return Object.assign(base, corner === "br" ? { x: 0.98, xanchor: "right", y: 0.1, yanchor: "bottom" } : { x: 0.98, xanchor: "right", y: 0.97, yanchor: "top" });
}
// one color per mode name, the same in every plot
function apColorOf(r, name) { const i = (r.modes || []).findIndex((m) => `LP${m.l}${m.m}` === name); return i >= 0 ? AP_COLORS[i % AP_COLORS.length] : null; }

function apRadial(r) {
  const el = apEl("plot-ap-radial"), a = r.diameter_um / 2;
  const tr = r.modes.map((m, i) => ({ x: m.r_um, y: m.I, mode: "lines", name: `LP<sub>${m.l}${m.m}</sub>`, showlegend: true,
    line: { color: AP_COLORS[i % AP_COLORS.length], width: 2 }, hovertemplate: `LP<sub>${m.l}${m.m}</sub><br>r = %{x:.3f} µm<br>|E|² = %{y:.3f}<extra></extra>` }));
  const rmax = r.modes[0].r_um[r.modes[0].r_um.length - 1];
  // lateral index profile, scaled: 1 inside the aperture, 0 far outside, and the taper's steps in between
  const T = r.taper, px = [0, a], py = [1, 1];
  if (T) { T.r_um.forEach((rc, k) => { const w = T.length_um / T.r_um.length, v = 1 - T.dn_eff[k] / r.dn_eff; px.push(rc - w / 2, rc + w / 2); py.push(v, v); }); }
  const rEnd = a + (T ? T.length_um : 0); px.push(rEnd, rmax); py.push(0, 0);
  tr.push({ x: px, y: py, mode: "lines", name: "n<sub>eff</sub>(r), scaled", showlegend: true, line: { color: "#868e96", width: 1.5, dash: "dot", shape: "hv" },
    hovertemplate: "r = %{x:.3f} µm<br>(n<sub>eff</sub>(r) − n<sub>eff,clad</sub>) / Δn<sub>eff</sub> = %{y:.3f}<extra></extra>" });
  Plotly.react(el, tr, { font: PLOT_FONT, margin: { l: 64, r: 20, t: 30, b: 50 }, showlegend: true, legend: r.mesa ? apLegend(99, "tr", el) : apLegend(tr.length, "tr", el), title: { text: "Lateral intensity of each mode (peak = 1)", font: { size: 13 }, x: 0.01, xanchor: "left" },
    xaxis: apAx("Radius r (µm)", { range: [0, rmax] }), yaxis: apAx("|E|² (along φ = 0)", { range: [0, 1.05] }),
    shapes: [{ type: "rect", xref: "x", yref: "paper", x0: 0, x1: a, y0: 0, y1: 1, fillcolor: "rgba(55,178,77,0.08)", line: { width: 0 }, layer: "below" },
      { type: "line", xref: "x", yref: "paper", x0: a, x1: a, y0: 0, y1: 1, line: { color: "#2b8a3e", width: 1.5, dash: "dash" } }]
      .concat(T ? [{ type: "rect", xref: "x", yref: "paper", x0: a, x1: a + T.length_um, y0: 0, y1: 1, fillcolor: "rgba(247,103,7,0.08)", line: { width: 0 }, layer: "below" }] : [])
      .concat(r.mesa ? [{ type: "rect", xref: "x", yref: "paper", x0: r.mesa.diameter_um / 2, x1: 1e4, y0: 0, y1: 1, fillcolor: "rgba(73,80,87,0.10)", line: { width: 0 }, layer: "below" },
        { type: "line", xref: "x", yref: "paper", x0: r.mesa.diameter_um / 2, x1: r.mesa.diameter_um / 2, y0: 0, y1: 1, line: { color: "#495057", width: 2 } }] : []),
    annotations: [{ xref: "x", yref: "paper", x: a, y: 1, text: "aperture edge", showarrow: false, xanchor: "left", yanchor: "top", font: { size: 11, color: "#2b8a3e" }, xshift: 3 }]
      .concat(r.mesa ? [{ xref: "x", yref: "paper", x: r.mesa.diameter_um / 2, y: 0.03, text: "mesa wall", showarrow: false, xanchor: "left", yanchor: "bottom", font: { size: 11, color: "#495057" }, xshift: 3 }] : []) }, PLOT_CONFIG);
}

function apMap(r) {
  const el = apEl("plot-ap-map");
  if (!r || !r.modes || !r.modes.length) return;
  const m = apMode(r), a = r.diameter_um / 2;
  const R = apHalfWidth(r, m), { xs, z } = apGrid(m, R, 121), L = apCutLine(R);
  // compact figure: a square map with the color bar right beside it and the title centered above it;
  // the figure is only as wide as that (centered in the panel), so an exported image has no empty margins
  const W = el.parentElement.clientWidth || 600, H = el.clientHeight || 380;
  const mg = { l: 64, r: 74, t: 34, b: 50 }, side = Math.max(120, Math.min(H - mg.t - mg.b, W - mg.l - mg.r - 4));
  el._apW = W;
  Plotly.react(el, [{ type: "heatmap", x: xs, y: xs, z, colorscale: "Viridis", zmin: 0, zmax: 1, colorbar: { title: { text: "|E|²", side: "right" }, thickness: 12, len: 1, x: 1.03, xanchor: "left", xpad: 0 }, hovertemplate: "x = %{x:.2f} µm<br>y = %{y:.2f} µm<br>|E|² = %{z:.3f}<extra></extra>" }],
    { font: PLOT_FONT, autosize: false, width: mg.l + side + mg.r, height: H, margin: mg,
      title: { text: `LP<sub>${m.l}${m.m}</sub> near field (λ = ${m.lambda.toFixed(2)} nm)`, font: { size: 13 }, x: 0.5, xanchor: "center", xref: "paper" },
      xaxis: apAx("x (µm)", { constrain: "domain" }), yaxis: apAx("y (µm)", { scaleanchor: "x", scaleratio: 1, constrain: "domain" }),
      shapes: [{ type: "circle", xref: "x", yref: "y", x0: -a, x1: a, y0: -a, y1: a, line: { color: "#fff", width: 1.5, dash: "dash" } },
        ...(r.mesa && r.mesa.diameter_um / 2 <= R ? [{ type: "circle", xref: "x", yref: "y", x0: -r.mesa.diameter_um / 2, x1: r.mesa.diameter_um / 2, y0: -r.mesa.diameter_um / 2, y1: r.mesa.diameter_um / 2, line: { color: "#f8f9fa", width: 2.5 } }] : []),
        { type: "line", xref: "x", yref: "y", x0: L.x0, y0: L.y0, x1: L.x1, y1: L.y1, line: { color: "#ff6b6b", width: 2 } }] }, PLOT_CONFIG);
  if (!el._apRO) {      // the figure has a fixed size: redraw it when the panel width changes
    el._apRO = new ResizeObserver(() => { const w = el.parentElement.clientWidth; if (AP.res && el.data && Math.abs(w - (el._apW || 0)) > 4) apMap(AP.res); });
    el._apRO.observe(el.parentElement);
  }
  // (re)bind every time: Plotly.purge, used when the plots are hidden, drops the handlers
  if (el.removeAllListeners) el.removeAllListeners("plotly_click");
  {
    el.on("plotly_click", (d) => {
      const pt = d && d.points && d.points[0]; if (!pt) return;
      const c = AP.cut;
      c.pos = c.dir === "v" ? pt.x : c.dir === "a" ? Math.atan2(pt.y, pt.x) * 180 / Math.PI : pt.y;
      c.pos = Math.round(c.pos * 1000) / 1000;
      apEl("ap-cut-pos").value = c.pos; apModePlots(AP.res);
    });
  }
}

function apVsD(r) {
  const el = apEl("plot-ap-vsd"), v = r.vs_diameter;
  if (!v) { Plotly.purge(el); return; }
  const tr = Object.entries(v.lambda).map(([name, ys], i) => ({ x: v.D_um, y: ys, mode: "lines", name: name.replace(/^LP(\d)(\d+)$/, "LP<sub>$1$2</sub>"), connectgaps: false, showlegend: ys.some((y) => y != null),
    line: { color: apColorOf(r, name) || AP_COLORS[i % AP_COLORS.length], width: 2 }, hovertemplate: `${name.replace(/^LP(\d)(\d+)$/, "LP<sub>$1$2</sub>")}<br>D = %{x:.2f} µm<br>λ = %{y:.4f} nm<extra></extra>` }));
  const D = r.diameter_um, anti = r.guiding === "anti-guiding";
  // anti-guided: the leaky modes lie below λ_core (λ_clad is far above and says nothing about them), and the
  // curves rise to λ_core at large D, so the λ_core label goes top left
  const lines = [{ type: "line", xref: "x", yref: "paper", x0: D, x1: D, y0: 0, y1: 1, line: { color: "#868e96", width: 1, dash: "dot" } },
    { type: "line", xref: "paper", yref: "y", x0: 0, x1: 1, y0: r.lambda_core, y1: r.lambda_core, line: { color: "#2b8a3e", width: 1, dash: "dash" } }];
  const notes = [{ xref: "paper", yref: "y", x: anti ? 0 : 1, y: r.lambda_core, text: "λ<sub>core</sub>", showarrow: false, xanchor: anti ? "left" : "right", yanchor: anti ? "top" : "bottom", font: { size: 11, color: "#2b8a3e" }, xshift: anti ? 4 : 0 }];
  if (!anti) {
    lines.push({ type: "line", xref: "paper", yref: "y", x0: 0, x1: 1, y0: r.lambda_clad, y1: r.lambda_clad, line: { color: "#c92a2a", width: 1, dash: "dash" } });
    notes.push({ xref: "paper", yref: "y", x: 1, y: r.lambda_clad, text: "λ<sub>clad</sub>", showarrow: false, xanchor: "right", yanchor: "top", font: { size: 11, color: "#c92a2a" } });
  }
  Plotly.react(el, tr, { font: PLOT_FONT, margin: { l: 72, r: 20, t: 30, b: 50 }, showlegend: true, legend: apLegend(tr.filter((t) => t.showlegend).length, "br"), title: { text: "Mode wavelengths vs aperture diameter", font: { size: 13 }, x: 0.01, xanchor: "left" },
    xaxis: apAx("Aperture diameter D (µm)"), yaxis: apAx("Wavelength (nm)", { tickformat: ".2f" }),
    shapes: lines, annotations: notes }, PLOT_CONFIG);
}

function apCSV() {
  const r = AP.res;
  if (!r) { toast("Nothing to export: turn the aperture model on first.", true); return; }
  let s = "# Aperture model (Phase 2 Stage A)\nquantity,value\n";
  for (const k of ["diameter_um", "dispersion", "guiding", "lambda_core", "lambda_clad", "dlambda", "n_core", "n_clad", "dn_eff", "dn_rel", "dn_hadley", "V", "d_single_mode_um",
    "ng_core", "ng_clad", "N_core", "N_clad", "tau_core_ps", "tau_clad_ps", "Q_core", "Q_clad", "gth_core", "clad_well_alpha"]) if (r[k] != null) s += `${k},${r[k]}\n`;
  if (r.taper) { s += "\ntaper_ring_r_um,lambda_local_nm,N_local,dn_eff_below_core\n"; r.taper.r_um.forEach((x, i) => { s += `${x},${r.taper.lambda[i]},${r.taper.N[i]},${r.taper.dn_eff[i]}\n`; }); }
  if (r.mesa) { const M = r.mesa; s += `\nmesa_diameter_um,${M.diameter_um}\nmesa_etch_depth_um,${M.etch_depth_um}\nmesa_fill,"${apXsMatName(M.fill)}"\nmesa_n_fill,${M.n_fill}\nmesa_etch_ends_in,"${M.ends_in}"\nmesa_wall_gap_um,${M.wall_gap_um}\nmesa_d_eps,${M.d_eps}\nmesa_etched_share,${M.etched_share}\n` + (M.roughness ? `sidewall_sigma_nm,${M.roughness.sigma_nm}\nsidewall_lc_nm,${M.roughness.lc_nm}\n` : ""); }
  s += "\nlayer,kind,core,clad,clad_material,clad_thickness_nm,taper_um,taper_profile\n";
  for (const L of r.layers) s += `"${L.path}",${L.kind},${L.rule.core},${L.rule.clad},${L.rule.clad_material ? (L.rule.clad_material.material || "n=" + L.rule.clad_material.n_real) : ""},${L.rule.clad_thickness_nm ?? ""},${((r.taper && r.taper.layers.find((x) => x.path === L.path)) || {}).length_um ?? ""},${((r.taper && r.taper.layers.find((x) => x.path === L.path)) || {}).profile ?? ""}\n`;
  if (r.modes.length) {
    s += "\nmode,lambda_nm,dlambda_from_LP01_nm,gamma_lat,tau_p_cold_ps,gth_cm-1,u,w,degeneracy" + (r.modes.some((m) => m.leaky) ? ",lateral_leakage_cm-1" : "") + (r.mesa ? ",power_beyond_wall,I_wall_over_peak" : "") + (r.mesa && r.mesa.roughness ? ",alpha_sidewall_cm-1" : "") + "\n";
    for (const m of r.modes) s += `LP${m.l}${m.m},${m.lambda},${m.dlambda_01},${m.gamma_lat},${m.tau_ps},${m.gth ?? ""},${m.u ?? ""},${m.w ?? ""},${m.degeneracy}${r.modes.some((x) => x.leaky) ? `,${m.alpha_leak ?? ""}` : ""}${r.mesa ? `,${m.p_wall},${m.I_wall}` : ""}${r.mesa && r.mesa.roughness ? `,${m.alpha_rough ?? ""}` : ""}\n`;
    const fm = r.modes.filter((m) => m.gth_full != null);
    if (fm.length) { s += "\nfull_solver_mode,lambda_nm,gth_cm-1,tau_p_cold_ps,aperture_loss_cm-1\n"; for (const m of fm) s += `LP${m.l}${m.m},${m.lambda_full},${m.gth_full},${m.tau_full_ps},${m.alpha_edge ?? ""}\n`; }
    s += "\nr_um," + r.modes.map((m) => `I_LP${m.l}${m.m}`).join(",") + "\n";
    r.modes[0].r_um.forEach((x, i) => { s += `${x},${r.modes.map((m) => m.I[i]).join(",")}\n`; });
  }
  if (r.vs_diameter) {
    const v = r.vs_diameter, names = Object.keys(v.lambda);
    s += "\nD_um," + names.map((n) => `lambda_${n}_nm`).join(",") + "\n";
    v.D_um.forEach((D, i) => { s += `${D},${names.map((n) => v.lambda[n][i] ?? "").join(",")}\n`; });
  }
  download(`${slug()}_aperture.csv`, s);
}

/* ------------------------------------------------------------------ schematic cross-section (drawing only)
   r-z cut through the aperture. Lateral scale is true (the aperture, and some of the region outside it); the
   vertical scale is stretched: the aperture layers and a few layers on each side are drawn one by one (height
   grows with the square root of the thickness), and everything farther away is collapsed into one block per
   group. The stack is built from the substrate up, separately inside and outside the aperture, so a layer that
   is thinner or absent outside makes every layer above it step down there (regrowth follows the step). */
const AP_XS_NEAR = 5;                                    // layers drawn one by one on each side of an aperture layer
// rows drawn one by one keep their true relative thicknesses (so the standing wave beside them is not distorted);
// only layers thinner than AP_XS_MINH pixels are drawn at that height
const AP_XS_MINH = 14, AP_XS_TCAP = 240;            // nm: thicker layers near the aperture get a break mark
function apXsH(t, k) { return t <= 0 ? 0 : Math.max(AP_XS_MINH, t * k); }
function apXsWrap(t, n) {
  const out = [];
  for (const part of t.split("|")) {
    let line = "";
    for (const w of part.split(" ")) { if (line && (line + " " + w).length > n) { out.push(line); line = w; } else line = line ? line + " " + w : w; }
    if (line) out.push(line);
  }
  return out;
}
function apXsMatColor(spec, row) {
  if (!spec) return layerColor(row);
  if (spec.index_mode === "fixed") return "#ced4da";
  return layerColor({ material: spec.material, x: spec.x || 0, y: spec.y || 0, layer_type: "undoped" });
}
function apXsMatName(spec) {
  if (!spec) return "";
  if (spec.index_mode === "fixed") return `n = ${spec.n_real}${spec.n_imag ? ` + ${spec.n_imag}i` : ""}`;
  if (spec.material === "Air") return "air";
  if (spec.material === "AlOx") return "AlOₓ";
  return (typeof matFormula === "function" && matFormula(spec.material, spec.x, spec.y)) || spec.material;
}
// the drawing items, top to bottom: {kind: "row"|"block", rows, label, t, h, hIn, hOut}
function apXsItems(xs) {
  const rows = xs.rows, n = rows.length, apIdx = rows.map((r, i) => (r.ap ? i : -1)).filter((i) => i >= 0);
  const near = rows.map((r, i) => apIdx.some((j) => Math.abs(i - j) <= AP_XS_NEAR));
  // px per nm for those rows; a layer thicker than AP_XS_TCAP counts as AP_XS_TCAP and is drawn with a break
  const tNear = rows.reduce((s, r, i) => s + (near[i] ? Math.min(r.t, AP_XS_TCAP) : 0), 0);
  const k = Math.min(3, Math.max(0.15, 560 / Math.max(tNear, 1)));
  const items = [];
  for (let i = 0; i < n;) {
    if (near[i]) {
      const r = rows[i], ap = r.ap;
      const hIn = ap ? apXsH(ap.t_core, k) : apXsH(r.t, k), hOut = ap ? (ap.t_clad === r.t ? apXsH(r.t, k) : apXsH(r.t, k) * ap.t_clad / r.t) : apXsH(r.t, k);
      const it = { kind: "row", rows: [r], t: r.t, hIn, hOut };
      if (r.t > AP_XS_TCAP && hIn === hOut) {            // thick layer: true-scale ends, a break in the middle
        it.brk = { seg: AP_XS_TCAP * k / 2 - 6, k };
        it.hIn = it.hOut = AP_XS_TCAP * k;
      }
      items.push(it); i++; continue;
    }
    // far away: one block per run of rows with the same top-level group (top-level layers form their own runs)
    const g = rows[i].top_group; let j = i;
    while (j < n && !near[j] && rows[j].top_group === g) j++;
    const run = rows.slice(i, j), t = run.reduce((s, r) => s + r.t, 0);
    let label;
    if (g) label = `${g}${near[i - 1] || near[j] ? " (part)" : ""}`;
    else { const nm = [...new Set(run.map((r) => r.name))].join(", "); label = run.length === 1 ? run[0].name : nm.length <= 40 ? nm : `${run.length} layers`; }
    items.push({ kind: "block", rows: run, label, t, hIn: 18, hOut: 18, names: run.length > 1 && !g ? [...new Set(run.map((r) => r.name))].join(", ") : "" });
    i = j;
  }
  return items;
}
function apXsSVG(xs, D, opts = {}) {
  // laid out for the panel width (at least 720 px; a narrower panel scales the drawing down instead of cutting it)
  const W = Math.max(720, opts.width || 940), labW = Math.round(Math.min(290, Math.max(180, 0.27 * W))), swW = opts.field ? 70 : 0,
    padR = Math.round(Math.min(240, Math.max(150, 0.19 * W)));
  const maxLab = Math.max(14, Math.floor((labW - 70) / 6.3)), noteChars = Math.max(16, Math.floor((padR - 16) / 6.2));
  const items = apXsItems(xs);
  // a mesa etch ending inside a collapsed block (typically the top DBR): split the block at the etch depth so
  // the etched part gets its own bar and the wall is visible
  if (opts.mesa) {
    const dep = +opts.mesa.etch_depth_um * 1000;
    let z = 0;
    for (let k = 0; k < items.length; k++) {
      const it = items[k], r0 = it.rows[0], ap = it.kind === "row" && r0.ap, tOut = it.kind === "block" ? it.t : ap ? ap.t_clad : r0.t;
      if (!(tOut > 0) || !(it.hOut > 0)) continue;
      if (it.kind === "block" && dep > z + 1e-6 && dep < z + tOut - 1e-6) {
        const top = { ...it, t: dep - z, label: `${it.label} (etched part)` }, bot = { ...it, t: z + tOut - dep, label: `${it.label} (below the etch)` };
        items.splice(k, 1, top, bot);
        break;
      }
      if (dep <= z + tOut) break;
      z += tOut;
    }
  }
  const Lmax = Math.max(0, ...items.map((it) => (it.kind === "row" && it.rows[0].ap && it.rows[0].ap.taper ? it.rows[0].ap.taper.length_um : 0)));
  // drawn half width: the aperture, its taper and some cladding; a mesa wall is drawn when it is near enough
  // to show at true scale (otherwise its position is written below the drawing)
  const a = D / 2, Rm = opts.mesa ? +opts.mesa.diameter_um / 2 : 0;
  let R = Math.max(a + Math.max(0.6 * a, 2), a + Lmax + Math.max(0.15 * a, 1));
  const mesaIn = Rm > a + Lmax && Rm <= 2.5 * (a + Lmax) + 2;
  if (mesaIn) R = Math.max(R, Rm + Math.max(0.12 * Rm, 1.5));
  const x0 = labW, x1 = W - padR - swW, xn = x1 + swW;   // xn: notes column
  const X = (r) => x0 + (x1 - x0) * (r + R) / (2 * R);
  const modes = (opts.modes || []).filter((m) => m.r_um && m.I && m.r_um.length > 1);
  const bandH = modes.length ? 96 : 0, bandY = 30;                    // lateral-mode band above the layers
  const topH = 22, subH = 26, headH = 40 + bandH, dimH = opts.mesa ? 54 : 34;
  // heights inside / outside from the substrate up
  const totIn = items.reduce((s, it) => s + it.hIn, 0), totOut = items.reduce((s, it) => s + it.hOut, 0);
  const tot = Math.max(totIn, totOut), yBot = headH + topH + tot, H = yBot + subH + dimH;
  let yi = yBot, yo = yBot;
  for (let k = items.length - 1; k >= 0; k--) { const it = items[k]; it.yIn = yi - it.hIn; it.yOut = yo - it.hOut; yi = it.yIn; yo = it.yOut; }
  const out = [], tip = (s) => `<title>${esc(s)}</title>`;
  // extra: further attributes; one that sets the stroke replaces the default thin gray outline
  const rect = (xa, xb, y, h, fill, t, extra = "") => (h > 0 && xb > xa ? `<rect x="${xa.toFixed(1)}" y="${y.toFixed(1)}" width="${(xb - xa).toFixed(1)}" height="${h.toFixed(1)}" fill="${fill}" ${/stroke=/.test(extra) ? "" : 'stroke="#495057" stroke-width="0.6"'} ${extra}>${tip(t)}</rect>` : "");
  // lateral modes |Phi(r)|^2 (phi = 0 cut, mirrored), each normalized to its peak, on the drawing's r scale
  if (modes.length) {
    const yb = bandY + bandH - 14, ht = bandH - 26;
    out.push(`<line x1="${x0}" y1="${yb}" x2="${x1}" y2="${yb}" stroke="#adb5bd" stroke-width="0.8"/>`);
    out.push(`<text x="${x0 - 8}" y="${yb - ht / 2 + 4}" text-anchor="end" font-size="11" fill="#495057">lateral |Φ(r)|² (Stage A)</text>`);
    for (const xa of [-a, a]) out.push(`<line x1="${X(xa).toFixed(1)}" y1="${bandY}" x2="${X(xa).toFixed(1)}" y2="${yb}" stroke="#2b8a3e" stroke-width="0.8" stroke-dasharray="4 3"/>`);
    if (opts.mesa && mesaIn) for (const xa of [-Rm, Rm]) out.push(`<line x1="${X(xa).toFixed(1)}" y1="${bandY}" x2="${X(xa).toFixed(1)}" y2="${yb}" stroke="#212529" stroke-width="0.8" stroke-dasharray="2 2"/>`);
    modes.forEach((m, i) => {
      const peak = Math.max(...m.I) || 1, pts = [];
      for (let k = 0; k <= 240; k++) {
        const x = -R + 2 * R * k / 240, r = Math.abs(x);
        let I = 0;
        if (r <= m.r_um[m.r_um.length - 1]) { let j = 1; while (j < m.r_um.length - 1 && m.r_um[j] < r) j++; const t = (r - m.r_um[j - 1]) / ((m.r_um[j] - m.r_um[j - 1]) || 1); I = m.I[j - 1] + t * (m.I[j] - m.I[j - 1]); }
        pts.push(`${X(x).toFixed(1)},${(yb - ht * I / peak).toFixed(1)}`);
      }
      out.push(`<polyline points="${pts.join(" ")}" fill="none" stroke="${m.color}" stroke-width="1.6">${tip(m.name)}</polyline>`);
      out.push(`<text x="${x1 + 6}" y="${bandY + 10 + 13 * i}" font-size="11" fill="${m.color}">${m.label}</text>`);
    });
  }
  // exit medium above, substrate below
    out.push(`<rect x="${x0}" y="${headH}" width="${x1 - x0}" height="${yBot - headH}" fill="#f8f9fa"/>`);
  out.push(`<text x="${x0 - 8}" y="${headH + 14}" text-anchor="end" font-size="11" fill="#868e96">${subSVG(xs.top.name)}, exit medium</text>`);
  out.push(rect(x0, x1, yBot, subH, layerColor(xs.substrate), `${xs.substrate.name} (substrate)`));
  out.push(`<text x="${x0 + 6}" y="${yBot + 17}" font-size="11" fill="#212529">${subSVG(xs.substrate.name)}</text>`);
  // positions as functions of r (right half; mirrored): each aperture layer goes from its inside height to its
  // outside height with its taper fraction g(r) (a step at D/2 without a taper), and every layer above follows
  const gOf = (ap, rr) => { if (rr <= a) return 0; const t = ap.taper; if (!t) return 1; const u = Math.min(1, (rr - a) / t.length_um); return t.profile === "parabolic" ? Math.sqrt(u) : u; };
  const rs = [0, a, a + 1e-6 * Math.max(a, 1)];
  if (Lmax > 0) for (let j = 1; j <= 32; j++) rs.push(a + Lmax * Math.pow(j / 32, 2) );
  rs.push(R); rs.sort((p, q) => p - q);
  const hAt = (it, rr) => { const ap = it.kind === "row" && it.rows[0].ap; return ap ? it.hIn + gOf(ap, rr) * (it.hOut - it.hIn) : it.hIn; };
  const geo = (rr) => { const top = new Array(items.length); let y = yBot; for (let k = items.length - 1; k >= 0; k--) { y -= hAt(items[k], rr); top[k] = y; } return top; };
  const G = new Map(rs.map((rr) => [rr, geo(rr)]));
  const geoAt = (rr) => (G.has(rr) ? G.get(rr) : geo(rr));
  // polygon of item k between radii r0 and r1, mirrored to both sides; f(rr) -> [yTop, yBottom]
  const poly = (k, r0, r1, f, fill, t, extra = "") => {
    const pts = [r0, ...rs.filter((rr) => rr > r0 && rr < r1), r1];
    const tops = pts.map((rr) => [rr, f(rr)[0]]), bots = pts.map((rr) => [rr, f(rr)[1]]);
    if (pts.every((rr, i) => bots[i][1] - tops[i][1] < 0.05)) return "";
    const side = (sg) => [...tops.map(([rr, y]) => `${X(sg * rr).toFixed(1)},${y.toFixed(1)}`), ...bots.reverse().map(([rr, y]) => `${X(sg * rr).toFixed(1)},${y.toFixed(1)}`)].join(" ");
    const st = /stroke=/.test(extra) ? "" : 'stroke="#495057" stroke-width="0.6"';
    const one = (sg) => `<polygon points="${side(sg)}" fill="${fill}" ${st} ${extra}>${tip(t)}</polygon>`;
    if (r0 === 0) {        // one polygon across the axis (no seam at r = 0)
      const T = [...tops].reverse().map(([rr, y]) => [-rr, y]).concat(tops.slice(1)), B = bots;   // B: r ascending
      const Bf = [...B].reverse().concat(B.slice(1).map(([rr, y]) => [-rr, y]));
      const ptsS = [...T, ...Bf].map(([rr, y]) => `${X(rr).toFixed(1)},${y.toFixed(1)}`).join(" ");
      return `<polygon points="${ptsS}" fill="${fill}" ${st} ${extra}>${tip(t)}</polygon>`;
    }
    const o = one(1); bots.reverse(); return o + one(-1);
  };
  items.forEach((it, k) => {
    const r = it.rows[0], ap = it.kind === "row" && r.ap;
    const fillIn = it.kind === "block" ? (it.rows.length > 1 ? "url(#xsblk)" : layerColor(r)) : layerColor(r);
    const lab = it.kind === "block" ? `${it.label} · ${(it.t / 1000).toFixed(3)} µm${it.names ? ` (${it.names})` : ""}` : `${r.name} · ${fmt(r.t, 4)} nm`;
    const span = (rr) => { const g = geoAt(rr); return [g[k], g[k] + hAt(it, rr)]; };
    if (!ap) { out.push(poly(k, 0, R, span, fillIn, lab)); return; }
    const red = 'stroke="#c92a2a" stroke-width="1.6"';
    const Lt = ap.taper ? ap.taper.length_um : 0;
    if (ap.clad === "replace") {
      const air = ap.clad_material && ap.clad_material.material === "Air";
      const fillOut = ap.kind === "oxide" ? "url(#xsox)" : air ? "#ffffff" : apXsMatColor(ap.clad_material, r);
      const tOut = `outside: ${apXsMatName(ap.clad_material)} · ${fmt(ap.t_clad, 4)} nm`;
      out.push(poly(k, 0, a + Lt, span, fillIn, `inside: ${lab}`, red));
      if (Lt > 0) {          // the converted part grows from the tip, centered in the layer
        // layers that taper as one wedge (same joint id): the wedge is centered in their combined height
        const run = ap.joint ? items.map((x, j) => j).filter((j) => items[j].kind === "row" && items[j].rows[0].ap && items[j].rows[0].ap.joint === ap.joint) : [k];
        const wedge = (rr) => {
          const g = geoAt(rr), [y0, y1] = span(rr), top = g[run[0]], bot = g[run[run.length - 1]] + hAt(items[run[run.length - 1]], rr);
          const m = (top + bot) / 2, hh = gOf(ap, rr) * run.reduce((t, j) => t + items[j].hOut, 0) / 2;
          const a0 = Math.max(y0, m - hh), a1 = Math.min(y1, m + hh);
          return a1 > a0 ? [a0, a1] : [y0, y0];
        };
        out.push(poly(k, a, a + Lt, wedge, fillOut, `taper (${ap.taper.profile}, ${fmt(Lt, 4)} µm): ${tOut}`, `stroke="#c92a2a" stroke-width="0.8"${air ? ' stroke-dasharray="3 2"' : ""}`));
      }
      out.push(poly(k, a + Lt + (Lt > 0 ? 0 : 1e-6 * Math.max(a, 1)), R, span, fillOut, tOut, red + (air ? ' stroke-dasharray="3 2"' : "")));
    } else {
      out.push(poly(k, 0, R, span, fillIn, ap.clad === "remove" ? `${lab} (absent outside${Lt > 0 ? `, ${ap.taper.profile} taper ${fmt(Lt, 4)} µm` : ""})` : lab, red));
    }
  });
  // break marks: a white zig-zag band across the middle of each broken layer (it follows any step)
  items.forEach((it, k) => {
    if (!it.brk) return;
    const band = (rr) => { const g = geoAt(rr), m = g[k] + hAt(it, rr) / 2; return [m - 4, m + 4]; };
    out.push(poly(k, 0, R, band, "#ffffff", `${it.rows[0].name}: ${fmt(it.t, 4)} nm (break: the middle is not drawn)`, 'stroke="#868e96" stroke-width="0.8" stroke-dasharray="4 2"'));
  });
  // mesa: everything above the etch depth is replaced by the fill beyond the wall
  if (opts.mesa) {
    const dep = +opts.mesa.etch_depth_um * 1000;
    let z = 0, yDep = yBot + Math.min(subH - 4, 8);
    for (const it of items) {
      const r0 = it.rows[0], ap = it.kind === "row" && r0.ap, tOut = it.kind === "block" ? it.t : ap ? ap.t_clad : r0.t;
      if (!(tOut > 0) || !(it.hOut > 0)) { continue; }
      if (dep <= z + tOut) {
        const u = dep - z;
        if (!it.brk) yDep = it.yOut + it.hOut * u / tOut;
        else { const dt = u * it.brk.k, db = (tOut - u) * it.brk.k; yDep = dt <= it.brk.seg ? it.yOut + dt : db <= it.brk.seg ? it.yOut + it.hOut - db : it.yOut + it.hOut / 2; }
        break;
      }
      z += tOut;
    }
    const yTop = items.length ? items[0].yOut : yBot, fl = opts.mesa.fill || { material: "Air" };
    const air = !fl.index_mode && (fl.material || "Air") === "Air";
    const fillC = air ? "#ffffff" : apXsMatColor(fl, items[0].rows[0]);
    const tf = `etched region: ${apXsMatName(fl)} down to ${fmt(dep / 1000, 4)} µm`;
    if (mesaIn) {
      for (const sg of [-1, 1]) {
        const xa = Math.min(X(sg * Rm), X(sg * R)), xb = Math.max(X(sg * Rm), X(sg * R));
        out.push(rect(xa, xb, yTop - 0.5, yDep - yTop + 0.5, fillC, tf, 'stroke="none"'));
        out.push(`<polyline points="${X(sg * Rm).toFixed(1)},${(yTop - 0.5).toFixed(1)} ${X(sg * Rm).toFixed(1)},${yDep.toFixed(1)} ${X(sg * R).toFixed(1)},${yDep.toFixed(1)}" fill="none" stroke="#212529" stroke-width="2">${tip(`mesa wall at r = ${fmt(Rm, 4)} µm; ${tf}`)}</polyline>`);
      }
      // label above the drawing, right-aligned at its edge (the etched strip is often too narrow to hold it)
      out.push(`<text x="${X(R)}" y="${yTop - 6}" text-anchor="end" font-size="10.5" fill="#495057" style="paint-order:stroke" stroke="#fff" stroke-width="3">mesa etched ${fmt(dep / 1000, 4)} µm deep, ${air ? "air" : subSVG(apXsMatName(fl))}-filled ↓</text>`);
    }
    const ydm = yBot + subH + 38;
    if (mesaIn) out.push(`<line x1="${X(-Rm)}" y1="${ydm}" x2="${X(Rm)}" y2="${ydm}" stroke="#212529" marker-start="url(#xsarrk)" marker-end="url(#xsarrk)"/>`);
    out.push(`<text x="${(X(-a) + X(a)) / 2}" y="${ydm - 8}" text-anchor="middle" font-size="12" fill="#212529">D<tspan baseline-shift="sub" font-size="9">mesa</tspan> = ${fmt(2 * Rm, 4)} µm${mesaIn ? "" : " (the wall is beyond the drawing)"}, etched ${fmt(dep / 1000, 4)} µm</text>`);
  }
  const notes = [];
  for (const it of items) {
    const r = it.rows[0], ap = it.kind === "row" && r.ap;
    if (it.kind === "block" && it.rows.length > 1) {
      const yc = it.yIn + it.hIn / 2 + 4;
      out.push(`<text x="${(X(-a) + X(a)) / 2}" y="${yc}" text-anchor="middle" font-size="11" fill="#212529" style="paint-order:stroke" stroke="#fff" stroke-width="3">${subSVG(it.label)}</text>`);
    }
    // left label column
    const yl = it.yIn + it.hIn / 2 + 4, name = it.kind === "block" ? it.label : r.name;
    const short = name.length > maxLab ? name.slice(0, maxLab - 1) + "…" : name;
    const tt = it.kind === "block" ? `${(it.t / 1000).toFixed(3)} µm` : `${fmt(r.t, 4)} nm`;
    if (it.hIn > 0) out.push(`<text x="${x0 - 8}" y="${yl}" text-anchor="end" font-size="11" fill="${ap ? "#c92a2a" : "#212529"}" font-weight="${ap ? 600 : 400}">${subSVG(short)} <tspan fill="#868e96" font-weight="400">${tt}</tspan>${tip(name)}</text>`);
    // right note for an aperture layer: what it is outside
    if (ap) {
      const yr = (ap.clad === "remove" ? it.yOut : it.yOut + it.hOut / 2) + 4;
      const note = ap.core === "remove" ? `absent inside (layer only outside)|layers above step down inside`
        : ap.clad === "remove" ? `outside: absent|layers above step down${ap.taper ? `|${ap.taper.profile} taper, ${fmt(ap.taper.length_um, 4)} µm` : ""}` : ap.clad === "replace" ? `outside: ${apXsMatName(ap.clad_material)}, ${fmt(ap.t_clad, 4)} nm${ap.taper ? `|${ap.taper.profile} taper, ${fmt(ap.taper.length_um, 4)} µm` : ""}` : (ap.t_clad !== r.t ? `outside: ${fmt(ap.t_clad, 4)} nm` : "outside: as entered");
      notes.push({ y: yr - 4, lines: apXsWrap(note, noteChars) });
    }
  }
  // notes: in order down the page, each one moved down just enough not to overlap the one above;
  // a bent leader joins the layer to its note
  notes.sort((p, q) => p.y - q.y);
  let yFree = -Infinity;
  for (const nt of notes) {
    const yt = Math.max(nt.y, yFree + 9);
    yFree = yt + 13 * (nt.lines.length - 1) + 4;
    out.push(`<polyline points="${x1},${nt.y.toFixed(1)} ${xn + 2},${nt.y.toFixed(1)} ${xn + 8},${yt.toFixed(1)}" fill="none" stroke="#c92a2a" stroke-width="0.8"/><text x="${xn + 11}" y="${(yt + 4).toFixed(1)}" font-size="11" fill="#c92a2a">${nt.lines.map((t, k) => `<tspan x="${xn + 11}" dy="${k ? 13 : 0}">${subSVG(t)}</tspan>`).join("")}</text>`);
  }
  // exit-medium surface outline (shows a step when the stack is thinner outside)
  // aperture edges and diameter
  for (const s of [-a, a]) out.push(`<line x1="${X(s)}" y1="${headH}" x2="${X(s)}" y2="${yBot + subH}" stroke="#2b8a3e" stroke-width="1.2" stroke-dasharray="5 3"/>`);
  const yd = yBot + subH + 18;
  out.push(`<line x1="${X(-a)}" y1="${yd}" x2="${X(a)}" y2="${yd}" stroke="#2b8a3e" marker-start="url(#xsarr)" marker-end="url(#xsarr)"/>`,
    `<text x="${(X(-a) + X(a)) / 2}" y="${yd - 4}" text-anchor="middle" font-size="12" fill="#2b8a3e">D = ${fmt(D, 4)} µm</text>`);
  // standing wave |E|² of the design (1D, inside the aperture), for the layers drawn one by one
  if (opts.field && opts.field.z) {
    const f = opts.field, sx0 = x1 + 10, sx1 = x1 + swW - 6;
    const E = f.E2, emax = Math.max(...E) || 1, pts = [];
    for (const it of items) {
      if (it.kind !== "row" || it.hIn <= 0) continue;
      const r = it.rows[0], za = r.z0, zb = r.z0 + r.t;
      for (let i = 0; i < f.z.length; i++) {
        if (f.z[i] < za || f.z[i] > zb) continue;
        let y;
        if (!it.brk) y = it.yIn + it.hIn * (f.z[i] - za) / r.t;
        else {                                           // only the true-scale ends of a broken layer
          const dt = (f.z[i] - za) * it.brk.k, db = (zb - f.z[i]) * it.brk.k;
          if (dt <= it.brk.seg) y = it.yIn + dt; else if (db <= it.brk.seg) y = it.yIn + it.hIn - db;
          else { if (pts.length && pts[pts.length - 1]) pts.push(null); continue; }
        }
        pts.push([sx0 + (sx1 - sx0) * E[i] / emax, y]);
      }
      pts.push(null);
    }
    let d = "", pen = false;
    for (const p of pts) { if (!p) { pen = false; continue; } d += `${pen ? "L" : "M"}${p[0].toFixed(1)},${p[1].toFixed(1)}`; pen = true; }
    out.push(`<line x1="${sx0}" y1="${headH}" x2="${sx0}" y2="${yBot}" stroke="#ced4da"/><path d="${d}" fill="none" stroke="#d9480f" stroke-width="1.3"/>`,
      `<text x="${sx0}" y="${headH - 4}" font-size="11" fill="#d9480f">|E|<tspan dy="-4" font-size="8">2</tspan><tspan dy="4"> (1D)</tspan></text>`);
  }
  const title = `Aperture cross-section (schematic)`;
  const size = opts.fit ? `width="100%" style="max-width:${W}px;height:auto;display:block"` : `width="${W}" height="${H}"`;
  return `<svg xmlns="http://www.w3.org/2000/svg" ${size} viewBox="0 0 ${W} ${H}" font-family="Inter, Segoe UI, Arial, sans-serif">
<defs><pattern id="xsox" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><rect width="6" height="6" fill="#868e96"/><line x1="0" y1="0" x2="0" y2="6" stroke="#495057" stroke-width="2"/></pattern>
<pattern id="xsblk" width="10" height="10" patternUnits="userSpaceOnUse"><rect width="10" height="5" fill="#dee2e6"/><rect y="5" width="10" height="5" fill="#f1f3f5"/></pattern>
<marker id="xsarr" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,1 L10,5 L0,9 z" fill="#2b8a3e"/></marker><marker id="xsarrk" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,1 L10,5 L0,9 z" fill="#212529"/></marker></defs>
<rect width="100%" height="100%" fill="#fff"/><text x="8" y="16" font-size="13" fill="#212529">${esc(title)}</text>
${out.join("\n")}</svg>`;
}
function apXSec() {
  const host = apEl("ap-xsec"); if (!host) return;
  const a = S.design && S.design.aperture;
  if (!(a && a.enabled && apLeaves().some((x) => x.L.aperture) && +a.diameter_um > 0)) { host.style.display = "none"; AP.xsSVG = null; return; }
  let xs;
  try { xs = call("aperture_cross_section", designJSON()); } catch (e) { host.style.display = "none"; return; }
  host.style.display = "";
  const showF = !!apEl("ap-xs-field")?.checked, field = showF && S.analysis && S.analysis.field;
  const w = Math.max(320, (host.clientWidth || host.parentElement.clientWidth || 760) - 4);
  const m = a.mesa, mesa = m && m.enabled && +m.diameter_um > 0 && +m.etch_depth_um > 0 ? m : null;
  const modes = apEl("ap-xs-modes")?.checked && AP.res && AP.res.modes ? AP.res.modes.slice(0, 4).map((md, i) => ({ r_um: md.r_um, I: md.I, color: AP_COLORS[i % AP_COLORS.length], name: `LP${md.l}${md.m}`, label: `LP<tspan baseline-shift="sub" font-size="8">${md.l}${md.m}</tspan>` })) : [];
  AP.xsSVG = apXsSVG(xs, +a.diameter_um, { width: w, field, mesa, modes });                // for export: fixed size
  const fig = host.querySelector(".ap-xs-fig");
  if (fig) fig.innerHTML = apXsSVG(xs, +a.diameter_um, { width: w, field, mesa, modes, fit: true });
}
function apXsExport(fmtx) {
  if (!AP.xsSVG) return;
  const name = (S.design.name || "design").replace(/[^\w.-]+/g, "_") + "_aperture_cross_section";
  if (fmtx === "svg") return download(`${name}.svg`, AP.xsSVG, "image/svg+xml");
  const img = new Image(), scale = 3;
  img.onload = () => { const c = document.createElement("canvas"); c.width = img.width * scale; c.height = img.height * scale; const g = c.getContext("2d"); g.scale(scale, scale); g.drawImage(img, 0, 0); c.toBlob((b) => download(`${name}.png`, b, "image/png"), "image/png"); };
  img.onerror = () => toast("Could not render the PNG; try SVG", true);
  img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(AP.xsSVG);
}
