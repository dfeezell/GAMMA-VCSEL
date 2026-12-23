/* GAMMA-VCSEL — browser front end.
 * The physics runs in Python (package vcsel_sim) inside Pyodide; this file is the GUI:
 * stack editor, property forms, plots (Plotly), exports.
 */
"use strict";

const PY_FILES = ["__init__.py", "_tables.py", "materials.py", "structure.py", "tmm.py", "laser.py", "cavity.py", "fca.py", "gain.py", "retarget.py", "measured.py", "bessel.py", "aperture.py", "eme.py", "abcd.py", "vecsel.py",
  "vrt.py", "vrt_write.py", "export.py", "templates.py", "api.py"];

const LAYER_TYPES = [["undoped", "undoped"], ["n-type", "n-type"], ["p-type", "p-type"], ["active", "active (gain)"],
  ["dielectric", "dielectric"], ["oxide", "oxide / aperture"], ["metal", "metal"], ["other", "other"]];
const ROLES = [["none", "—"], ["top_dbr", "Top DBR"], ["bottom_dbr", "Bottom DBR"], ["active", "Active region"]];

const S = {
  py: null, api: null, design: null, sel: ["stack", 0], collapsed: new Set(), nodeInfo: null,
  materials: [], matByKey: {}, analysis: null, refl: null, layerRows: null, dirty: true, uid: 1,
};

/* ------------------------------------------------------------------ utils */
const $ = (s, el = document) => el.querySelector(s);
const $$ = (s, el = document) => [...el.querySelectorAll(s)];
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
function fmt(v, d = 4) {
  if (v === null || v === undefined || Number.isNaN(v)) return "—";
  if (typeof v !== "number") return String(v);
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e6)) return v.toExponential(d - 1);
  return Number(v.toPrecision(d + 2)).toString();
}
function toast(msg, err = false, ms = 3200) {
  const t = $("#toast");
  t.textContent = msg; t.className = "toast show" + (err ? " err" : "");
  // errors stay long enough to read (about 1 s per 12 words, at least 10 s); a click dismisses any message
  if (err) ms = Math.min(Math.max(ms, 6000, String(msg).split(/\s+/).length * 250), 12000);
  t.title = "Click to dismiss"; toast._at = Date.now();
  clearTimeout(toast._t); toast._t = setTimeout(() => (t.className = "toast"), ms);
}
// a click anywhere (or a key press) dismisses the message once it has been up for a moment
function toastHide() { const t = $("#toast"); if (t && t.className.includes("show") && Date.now() - (toast._at || 0) > 600) { t.className = "toast"; clearTimeout(toast._t); } }
document.addEventListener("pointerdown", toastHide, true);
document.addEventListener("keydown", toastHide, true);

/* Busy indicator. The engine runs synchronously on the page's thread, so the page cannot repaint during a
 * calculation: show the indicator first, let the browser paint it, then run the work. */
const BUSY = { n: 0 };
function busyShow(msg) {
  BUSY.n++; const b = $("#busy"); if (b) { b.querySelector(".busy-msg").textContent = msg || "Computing…"; b.classList.add("show"); }
  document.body.classList.add("is-busy");
}
function busyHide() {
  BUSY.n = Math.max(0, BUSY.n - 1);
  if (!BUSY.n) { $("#busy")?.classList.remove("show"); document.body.classList.remove("is-busy"); }
}
function withBusy(fn, msg) {
  busyShow(msg);
  return new Promise((resolve) => {
    let done = false;
    const go = () => { if (done) return; done = true; try { resolve(fn()); } catch (e) { toast(e.message, true); resolve(); } finally { busyHide(); } };
    requestAnimationFrame(() => setTimeout(go, 0));   // after the next paint
    setTimeout(go, 80);                               // hidden tabs get no animation frames
  });
}
const busy = (fn, msg) => (...a) => withBusy(() => fn(...a), msg);
// validated wavelength range from two boxes: both positive, swapped (with a note) when entered the wrong way round
function readRange(selLo, selHi, lam0) {
  let lo = readNum(selLo, { min: 1, minEx: false, max: 1e5, label: "Range start", unit: "nm", def: Math.round(lam0 * 0.85) });
  let hi = readNum(selHi, { min: 1, minEx: false, max: 1e5, label: "Range end", unit: "nm", def: Math.round(lam0 * 1.15) });
  if (lo > hi) { [lo, hi] = [hi, lo]; $(selLo).value = lo; $(selHi).value = hi; $(selLo).dataset.good = lo; $(selHi).dataset.good = hi; toast("The range was entered high to low; swapped it.", false, 4000); }
  if (lo === hi) { hi = lo + 1; $(selHi).value = hi; $(selHi).dataset.good = hi; }
  return [lo, hi];
}

/* Validated number from an input box. Invalid entries (blank, not a number, out of range, not whole when `int`)
 * give a message and put the last accepted value back in the box, so the box always shows the value in use. */
function readNum(el, { min = -Infinity, max = Infinity, minEx = false, int = false, label = "Value", def = null, unit = "" } = {}) {
  el = typeof el === "string" ? $(el) : el;
  const raw = String(el.value ?? "").trim(); const v = raw === "" ? NaN : Number(raw);
  const lowOk = minEx ? v > min : v >= min;
  if (Number.isFinite(v) && lowOk && v <= max && (!int || Number.isInteger(v))) { el.dataset.good = raw; return v; }
  const u = unit ? " " + unit : "";
  const rng = Number.isFinite(min) && Number.isFinite(max) ? (minEx ? `above ${min}${u} and at most ${max}${u}` : `from ${min}${u} to ${max}${u}`)
    : Number.isFinite(min) ? `${minEx ? "above" : "at least"} ${min}${u}` : Number.isFinite(max) ? `at most ${max}${u}` : "";
  const back = el.dataset.good ?? (def != null ? String(def) : "");
  toast(`${label}: “${raw || "blank"}” is not valid. Enter ${int ? "a whole number" : "a number"}${rng ? " " + rng : ""}.${back !== "" ? ` Kept ${back}${u}.` : ""}`, true);
  el.value = back;
  return back === "" ? null : Number(back);
}
function debounce(fn, ms) { let t; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; }
// Save a file. Where the browser supports it (Chrome, Edge), a "Save as" dialog lets the user pick the folder
// and the file name; elsewhere (Firefox, Safari) it is an ordinary download to the browser's download folder.
async function download(name, text, type = "text/csv") {
  const blob = text instanceof Blob ? text : new Blob([text], { type });
  if (window.showSaveFilePicker && window.isSecureContext) {
    const ext = (name.match(/(\.vcsel\.json|\.[^.]+)$/) || [""])[0];
    const desc = { ".vcsel.json": "VCSEL design", ".json": "JSON", ".csv": "CSV data", ".vrt": "Vertical file", ".png": "PNG image", ".svg": "SVG image" }[ext] || "File";
    try {
      const h = await window.showSaveFilePicker({ suggestedName: name, id: "vcsel-sim",
        types: ext ? [{ description: desc, accept: { [type || "application/octet-stream"]: [ext.endsWith(".json") ? ".json" : ext] } }] : undefined });
      const w = await h.createWritable(); await w.write(blob); await w.close();
      toast(`Saved ${h.name}`);
      return;
    } catch (e) {
      if (e && e.name === "AbortError") return;            // the user canceled the dialog
      // any other problem (e.g. the dialog is not allowed here): fall back to a normal download
    }
  }
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob); a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 2000);
}
const slug = () => (S.design?.name || "vcsel").replace(/[^\w.-]+/g, "_");

/* ------------------------------------------------------------------ python bridge */
function call(fn, ...args) {
  const out = S.api[fn](...args);
  const r = JSON.parse(out);
  if (!r.ok) throw new Error(String(r.error).replace(/^ValueError: /, ""));   // plain message for input problems
  return r;
}
/* long solves in a background worker (web/fullworker.js), so the page stays responsive; bgCancel() stops it */
const BG = { w: null, id: 0, pending: {} };
function bgCall(fn, args, onStage) {
  if (!BG.w) {
    BG.w = new Worker(`web/fullworker.js?v=${Date.now()}`);
    BG.w.onmessage = (e) => {
      const m = e.data, p = BG.pending[m.id];
      if (!p) return;
      if (m.stage) { if (p.onStage) p.onStage(m.stage); return; }
      delete BG.pending[m.id];
      if (m.error != null) { p.reject(new Error(m.error)); return; }
      try {
        const r = JSON.parse(m.out);
        if (!r.ok) throw new Error(String(r.error).replace(/^ValueError: /, ""));
        p.resolve(r);
      } catch (err) { p.reject(err); }
    };
    BG.w.onerror = (e) => { Object.values(BG.pending).forEach((p) => p.reject(new Error(e.message || "background engine failed"))); BG.pending = {}; BG.w = null; };
  }
  const id = ++BG.id;
  const pyo = [...document.scripts].map((x) => x.src).find((x) => /pyodide(\.js)?(\?|$)/.test(x)) || "https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js";
  const init = { pyodide: pyo, base: new URL(".", location.href).href, files: PY_FILES, ver: Date.now() };
  return new Promise((resolve, reject) => { BG.pending[id] = { resolve, reject, onStage }; BG.w.postMessage({ id, fn, args, init }); });
}
function bgCancel() {
  if (BG.w) { BG.w.terminate(); BG.w = null; }
  Object.values(BG.pending).forEach((p) => p.reject(new Error("cancelled"))); BG.pending = {};
}
async function boot() {
  const msg = $("#loading-msg");
  try {
    S.py = await loadPyodide();
    msg.textContent = "Loading numpy…";
    await S.py.loadPackage("numpy");
    msg.textContent = "Loading the VCSEL engine…";
    S.py.FS.mkdirTree("/home/pyodide/vcsel_sim");
    const ver = Date.now();
    for (const f of PY_FILES) {
      const txt = await (await fetch(`vcsel_sim/${f}?v=${ver}`)).text();
      S.py.FS.writeFile(`/home/pyodide/vcsel_sim/${f}`, txt);
    }
    S.py.runPython("import sys; sys.path.insert(0, '/home/pyodide')");
    S.api = S.py.pyimport("vcsel_sim.api");
    S.materials = call("material_catalog").materials;
    S.materials.forEach((m) => (S.matByKey[m.key] = m));
    initMaterialsTab(); initDbrTab(); initDbrExtras(); initStackViews(); initSweepTab(); if (typeof initActiveTab === "function") initActiveTab(); if (typeof initMeasured === "function") initMeasured(); if (typeof initApertureTab === "function") initApertureTab(); if (typeof initVecselTab === "function") initVecselTab();
    ["#plot-field", "#plot-refl", "#plot-sweep", "#plot-mat", "#plot-dbr", "#plot-dbr-pairs", "#plot-ar-gain", "#plot-ar-li", "#plot-ar-spec", "#plot-ap-radial", "#plot-ap-map", "#plot-ap-3d", "#plot-ap-cut", "#plot-ap-vsd"].forEach((sel) => addPlotBar($(sel)));
    let start = "gaas_980";
    try { const saved = localStorage.getItem("vcsel-design"); if (saved) { setDesign(JSON.parse(saved), false); start = null; } } catch (e) { /* ignore */ }
    if (start) loadTemplate(start);
    $("#loading").classList.add("hidden");
    if (!start) withBusy(runAll, "Analyzing the saved design…");   // a restored design is shown with its results
  } catch (e) {
    console.error(e);
    msg.innerHTML = `Could not start the Python engine.<br><small>${esc(e.message)}</small>`;
  }
}

/* ------------------------------------------------------------------ design model helpers */
function newLayer(over = {}) {
  return Object.assign({ kind: "layer", name: "GaAs", material: "AlGaAs", x: 0, y: 0, thickness: 0.25, thickness_unit: "waves",
    index_mode: "model", n_real: 3.5, n_imag: 0, real_index_only: false, absorption: 0, absorption_mode: "manual", sigma_fc: null, layer_type: "undoped", doping: 0,
    apertured: false, marked: false, color: null, grade: null }, over);
}
function newGroup(over = {}) {
  return Object.assign({ kind: "group", name: "Group", repeats: 1, role: "none", apertured: false, color: null,
    children: [newLayer({ name: "GaAs" }), newLayer({ name: "AlAs", x: 1 })] }, over);
}
function tagIds(items) { for (const it of items) { it._id = it._id || S.uid++; if (it.kind === "group") tagIds(it.children); } }
function stripIds(o) { return JSON.parse(JSON.stringify(o, (k, v) => (k === "_id" ? undefined : v))); }
function designJSON() { return JSON.stringify(stripIds(S.design)); }

function getAt(path) {
  if (path[0] === "top") return S.design.top;
  if (path[0] === "sub") return S.design.substrate;
  let items = S.design.stack, it = null;
  for (let i = 1; i < path.length; i++) { it = items[path[i]]; if (!it) return null; items = it.children; }
  return it;
}
function parentList(path) {
  let items = S.design.stack;
  for (let i = 1; i < path.length - 1; i++) items = items[path[i]].children;
  return items;
}

function setDesign(d, rerun = true) {
  S.design = d; tagIds(d.stack); S.collapsed.clear(); S.analysis = null; S.refl = null;
  if (typeof msDesignChanged === "function") msDesignChanged();
  // a newly loaded design always re-fills the DBR tab from its own mirrors; if the design has no mirror
  // group for the current view (e.g. a top DBR only), switch to the mirror it does have
  S.dbrAuto = true; S.dbr = null;
  if (typeof dbrFromDesign === "function" && !dbrFromDesign()) {
    const cur = $("#dbr-role").value, other = cur === "top_dbr" ? "bottom_dbr" : "top_dbr";
    if (dbrFindGroup(d.stack, other)) { $("#dbr-role").value = other; dbrRoleLabels(); dbrFromDesign(); }
  }
  S.sel = d.stack.length ? ["stack", 0] : ["top"];
  if (typeof arFromDesign === "function" && typeof AR !== "undefined" && AR.cat) arFromDesign();
  if (typeof apFromDesign === "function") apFromDesign();
  rgFromDesign();
  $("#design-lambda").value = d.design_wavelength;
  if (d.temperature == null) d.temperature = 23;
  // air / vacuum is lossless: drop any stray k left on an Air boundary in material-model mode
  for (const L of [d.top, d.substrate]) if (L && L.material === "Air" && L.index_mode !== "fixed" && L.n_imag) L.n_imag = 0;
  // "Generic" has no dispersion model: it is always a fixed n, k layer (its old model value was n = 3.5)
  const fixGeneric = (L) => { if (L && L.material === "Generic" && L.index_mode !== "fixed") { L.index_mode = "fixed"; if (!(L.n_real > 0)) L.n_real = 3.5; } };
  fixGeneric(d.top); fixGeneric(d.substrate);
  // names written by older versions with the short alloy form (Al0.90GaAs) -> full form (Al0.90Ga0.10As)
  const fixName = (L) => {
    const m = /^(Al|In)(\d*\.\d+)Ga(As|N)\b(.*)$/.exec(L.name || "");
    if (m && ["AlGaAs", "AlGaAs_Gehrsitz", "InGaAs", "AlGaN", "InGaN"].includes(L.material) && Math.abs(+m[2] - (+L.x || 0)) < 1e-3) {
      const f = matFormula(L.material, L.x, L.y); if (f) L.name = f + m[4];
    }
  };
  const walkG = (items) => items.forEach((it) => (it.kind === "group" ? walkG(it.children) : (fixGeneric(it), fixName(it)))); walkG(d.stack);
  $("#design-temp").value = d.temperature;
  $("#design-name").textContent = d.name || "Untitled";
  $("#design-notes").value = d.notes || ""; notesView();
  const lam = d.design_wavelength;
  $("#r-min").value = Math.round(lam * 0.85); $("#r-max").value = Math.round(lam * 1.15);
  changed(rerun);
}
const TEMPLATE_FILES = {
  gaas_940_mj: "gaas_940nm_15junction_xiao2024.vcsel.json",
  gaas_850_hs: "gaas_850nm_high_speed_chalmers.vcsel.json",
  gaas_795_rb: "gaas_795nm_rb_single_mode_ciomp2022.vcsel.json",
  gaas_680_red: "gaas_680nm_red_algainp_nycu2022.vcsel.json",
  gan_450: "gan_450nm_vcsel.vcsel.json",
  gan_440_hp: "gan_440nm_10lambda_stanley_meijo.vcsel.json",
  gan_418_wpe: "gan_418nm_4lambda_meijo2024.vcsel.json",
  gan_380_uv: "gan_380nm_uv_xiamen2026.vcsel.json",
  inp_1310_wf: "inp_1310nm_wafer_fused.vcsel.json",
  inp_1310_epi: "inp_1310nm_all_epi.vcsel.json",
  inp_1550_wf: "inp_1550nm_wafer_fused.vcsel.json",
  inp_1550_epi: "inp_1550nm_all_epi.vcsel.json",
  inp_1550_sb: "inp_1550nm_sb_dbr_ucsb.vcsel.json",
  inp_1310_sb: "inp_1310nm_sb_dbr_ucsb.vcsel.json",
};
function loadTemplate(name) {
  try {
    const file = TEMPLATE_FILES[name];
    if (file) {
      fetch("examples/" + file, { cache: "no-cache" }).then((r) => r.json()).then((d) => {
        setDesign(d);
        if (d.notes) toast("Template loaded. Its source and the choices made are in the Design Notes tab.");
      }).catch((e) => toast(e.message, true));
      return;
    }
    const d = call("template", name).design; setDesign(d);
    if (d.notes) toast("Template loaded. Its description is in the Design Notes tab.");
  } catch (e) { toast(e.message, true); }
}

/* ------------------------------------------------------------------ change propagation */
const persist = debounce(() => { try { localStorage.setItem("vcsel-design", designJSON()); } catch (e) { /* ignore */ } }, 500);
const HIST = { list: [], i: -1, busy: false, max: 200 };
function snapshot() {
  if (HIST.busy || !S.design) return;
  const js = designJSON();
  if (HIST.list[HIST.i] === js) return;
  HIST.list = HIST.list.slice(0, HIST.i + 1); HIST.list.push(js);
  if (HIST.list.length > HIST.max) HIST.list.shift();
  HIST.i = HIST.list.length - 1; histButtons();
}
function histButtons() { $("#btn-undo").disabled = HIST.i <= 0; $("#btn-redo").disabled = HIST.i >= HIST.list.length - 1; }
function histGo(step) {
  const j = HIST.i + step; if (j < 0 || j >= HIST.list.length) return;
  HIST.i = j; HIST.busy = true;
  const sel = S.sel;
  try {
    const d = JSON.parse(HIST.list[j]); S.design = d; tagIds(d.stack);
    $("#design-lambda").value = d.design_wavelength; $("#design-temp").value = d.temperature ?? 23;
    $("#design-name").textContent = d.name || "Untitled";
    $("#design-notes").value = d.notes || ""; notesView();
    S.sel = getAt(sel) ? sel : (d.stack.length ? ["stack", 0] : ["top"]);
    changed();
  } finally { HIST.busy = false; }
  histButtons();
}
$("#btn-undo").addEventListener("click", () => histGo(-1));
$("#btn-redo").addEventListener("click", () => histGo(1));
document.addEventListener("keydown", (e) => {
  if (!(e.ctrlKey || e.metaKey)) return;
  const t = e.target; if (t && (t.isContentEditable || /^(INPUT|TEXTAREA|SELECT)$/.test(t.tagName))) return;   // keep native text undo
  const k = e.key.toLowerCase();
  if (k === "z" && !e.shiftKey) { e.preventDefault(); histGo(-1); }
  else if (k === "y" || (k === "z" && e.shiftKey)) { e.preventDefault(); histGo(1); }
});
function changed(rerun = true) {
  S.dirty = true; S.refl = null; snapshot();          // spectra of the old design must not be exported or shown
  if (typeof AP !== "undefined") AP.res = null;       // aperture results belong to the old design too
  if (typeof msDesignChanged === "function") msDesignChanged();
  if (typeof vxDesignChanged === "function") vxDesignChanged();    // the VECSEL tab re-solves only if its own data changed
  try { S.nodeInfo = call("node_info", designJSON()); } catch (e) { S.nodeInfo = null; toast(e.message, true); }
  renderStack();
  // an edit committed by leaving a box (its change event fires during blur) cannot replace that box right away
  try { renderProps(); } catch (e) { setTimeout(() => renderProps(), 0); }
  persist();
  if (rerun) autoRun();
}
const autoRun = debounce(() => withBusy(runAll), 250);

function hasActive(items = S.design.stack) {
  return items.some((it) => (it.kind === "group" ? hasActive(it.children) : it.layer_type === "active"));
}
function runAll() {
  const tab = $(".tabs button.active").dataset.tab;
  runAnalysis(false);
  if (tab === "aperture" && typeof apRun === "function") apRun();
  if (tab === "refl" && !S.refl) withBusy(() => runRefl(), "Computing spectra…");
  if (tab === "dbr" && !S.dbr) withBusy(() => runDbr(), "Designing the DBR…");
  if (tab === "layers") renderLayerTable();
  if (tab === "sweep") swRefresh();
}
function runAnalysis(explicit = true) {
  if (!S.design) return;
  if (!hasActive()) {
    S.analysis = null;
    try { S.profile = call("index_profile", designJSON()); } catch (e) { toast(e.message, true); }
    plotField(); renderResults();
    renderFoot(); if (typeof renderActive === "function") renderActive();
    if (explicit) toast("No active layer: set Layer type = active on the quantum wells to compute threshold.", true);
    return;
  }
  const opts = { normalize: $("#f-norm").value, internal_efficiency: parseFloat($("#eta-i").value) || 0.8, rt_model: $("#rt-model").value, confinement_model: $("#gamma-model").value,
    spacing_passive: Math.max(parseFloat($("#f-sp-p").value) || 1, 0.01), spacing_active: Math.max(parseFloat($("#f-sp-a").value) || 0.02, 0.001) };
  try {
    const t0 = performance.now();
    S.analysis = call("run_analysis", designJSON(), JSON.stringify(opts));
    S.profile = S.analysis.profile;
    S.analysis.ms = performance.now() - t0;
    const W = S.analysis.results.warnings || [];
    if (W.length) toast(W.slice(0, 3).join(" ") + (W.length > 3 ? ` (+${W.length - 3} more)` : ""), true, 9000);
  } catch (e) { S.analysis = null; toast(e.message, true); try { S.profile = call("index_profile", designJSON()); } catch (_) { /* */ } }
  plotField(); renderResults(); renderFoot();
  if (typeof renderActive === "function") renderActive();
}

/* ------------------------------------------------------------------ stack view */
// color ramps chosen for contrast between neighboring layers (e.g. GaAs / Al0.2Ga0.8As / AlAs)
function ramp(stops, t) {
  t = Math.min(1, Math.max(0, +t || 0));
  let k = 0; while (k < stops.length - 2 && t > stops[k + 1][0]) k++;
  const [t0, c0] = stops[k], [t1, c1] = stops[k + 1]; const f = t1 > t0 ? (t - t0) / (t1 - t0) : 0;
  const h = (c, i) => parseInt(c.slice(1 + 2 * i, 3 + 2 * i), 16);
  return "#" + [0, 1, 2].map((i) => Math.round(h(c0, i) + f * (h(c1, i) - h(c0, i))).toString(16).padStart(2, "0")).join("");
}
const AL_RAMP = [[0, "#2f6fd0"], [0.15, "#22a6b3"], [0.3, "#37b24d"], [0.5, "#94d82d"], [0.7, "#fcc419"], [0.9, "#ffa94d"], [1, "#fd7e14"]];
const MAT_COLORS = { AlGaAs: (x) => ramp(AL_RAMP, x), AlGaAs_Gehrsitz: (x) => ramp(AL_RAMP, x), InGaAs: (x) => ramp([[0, "#2f6fd0"], [0.1, "#9c36b5"], [0.3, "#c2255c"]], x),
  InGaAsP: (y) => ramp([[0, "#e599f7"], [1, "#5f3dc4"]], y), InGaAsP_xy: (x, y) => ramp([[0, "#e599f7"], [1, "#5f3dc4"]], y), InP: () => "#f783ac",
  InAlGaAs: (x) => ramp([[0.3, "#5f3dc4"], [1, "#d0bfff"]], x), AlGaAsSb: (x) => ramp([[0.1, "#087f5b"], [1, "#b2f2bb"]], x), AlGaInP: (x) => ramp([[0, "#a61e4d"], [0.51, "#ffc9c9"]], x), AlGaInP_Adachi: (x) => ramp([[0, "#862e9c"], [0.51, "#fcc2d7"]], x),
  GaN: () => "#1864ab", GaN_Miyoshi: () => "#1864ab", AlInN_Miyoshi: () => "#74c0fc", AlN: () => "#a5d8ff", AlInN: (x) => ramp([[0, "#5f3dc4"], [0.82, "#74c0fc"], [1, "#a5d8ff"]], x), Sapphire_c: () => "#e5dbff", SiO2: () => "#e9ecef",
  Si3N4: () => "#ced4da", Ta2O5: () => "#ffd43b", TiO2: () => "#fab005", TiO2_rutile: () => "#f08c00", HfO2: () => "#ffe066",
  Nb2O5: () => "#fcc419", Al2O3: () => "#d0bfff", Al2O3_film: () => "#d0bfff", AlOx: () => "#495057", ITO: () => "#63e6be", Air: () => "#ffffff",
  Generic: () => "#adb5bd", Au: () => "#d4a017", Ag: () => "#c0c0c0", Ti: () => "#7d8597", Cr: () => "#6c757d", Pt: () => "#a5a5a5" };
/* Composition-graded layer (one row; the engine computes it as `steps` sub-layers) */
function isGradedLayer(L) { return !!(L && L.kind !== "group" && L.grade && L.index_mode !== "fixed" && +L.grade.steps >= 1 && S.matByKey[L.material]?.x_label); }
function gradeEnd(L) { const g = L.grade || {}; return Object.assign({}, L, { x: g.x_bottom ?? L.x, y: g.y_bottom ?? L.y, grade: null }); }
/* CSS background for a layer: a vertical gradient for a graded layer */
function layerFill(L) { return isGradedLayer(L) ? `linear-gradient(to bottom, ${layerColor(Object.assign({}, L, { grade: null }))}, ${layerColor(gradeEnd(L))})` : layerColor(L); }
function layerColor(L) {
  if (L.color) return L.color;
  if (L.layer_type === "active") return "#e03131";
  const f = MAT_COLORS[L.material]; return f ? f(L.x || 0, L.y || 0) : "#adb5bd";
}
/* Chemical formula for a layer's composition; alloy end points collapse to the binary / ternary
   (AlGaAs x=0 -> GaAs, x=1 -> AlAs, InGaAsP y=0 -> InP, ...). */
const EPS_X = 5e-4;
function fx(v) { const s = (+v).toFixed(3); return s.endsWith("0") ? s.slice(0, -1) : s; }
function matFormula(material, x, y) {
  x = +x || 0; y = +y || 0;
  const is0 = (v) => Math.abs(v) < EPS_X, is1 = (v, e = 1) => Math.abs(v - e) < EPS_X;
  // standard notation with both fractions: Al0.90Ga0.10As
  const tern = (a, b, rest, v) => (is0(v) ? `${b}${rest}` : is1(v) ? `${a}${rest}` : `${a}${fx(v)}${b}${fx(1 - v)}${rest}`);
  switch (material) {
    case "AlGaAs": case "AlGaAs_Gehrsitz": return tern("Al", "Ga", "As", x);
    case "InGaAs": return tern("In", "Ga", "As", x);
    case "AlGaN": return tern("Al", "Ga", "N", x);
    case "InGaN": return tern("In", "Ga", "N", x);
    case "AlInN": return tern("Al", "In", "N", x);
    case "AlInN_Miyoshi": return "Al0.836In0.164N";
    case "GaN_Miyoshi": return "GaN";
    case "AlGaInP": case "AlGaInP_Adachi":
      return is0(x) ? "Ga0.51In0.49P" : is1(x, 0.51) ? "Al0.51In0.49P" : `Al${fx(x)}Ga${fx(0.51 - x)}In0.49P`;
    case "InGaAsP":                                            // lattice matched to InP, Ga = y/2.197
      return is0(y = x) ? "InP" : is1(y) ? "In0.53Ga0.47As" : `In${fx(1 - y / 2.197)}Ga${fx(y / 2.197)}As${fx(y)}P${fx(1 - y)}`;
    case "InGaAsP_xy": {                                       // In(1-x)Ga(x)As(y)P(1-y)
      const grp3 = is0(x) ? "In" : is1(x) ? "Ga" : `In${fx(1 - x)}Ga${fx(x)}`;
      const grp5 = is0(y) ? "P" : is1(y) ? "As" : `As${fx(y)}P${fx(1 - y)}`;
      return grp3 + grp5;
    }
    case "AlGaAsSb": {                                         // AlxGa(1-x)As(y)Sb(1-y), y lattice matched to InP
      const aAs = x * 5.6611 + (1 - x) * 5.6533, aSb = x * 6.1355 + (1 - x) * 6.0959, yy = y > 0 ? y : (aSb - 5.8688) / (aSb - aAs);
      return `${is1(x) ? "Al" : is0(x) ? "Ga" : `Al${fx(x)}Ga${fx(1 - x)}`}As${fx(yy)}Sb${fx(1 - yy)}`;
    }
    case "InAlGaAs":                                           // (Al0.48In0.52As)_X (Ga0.47In0.53As)_(1-X)
      return is1(x) ? "Al0.48In0.52As" : is0(x) ? "In0.53Ga0.47As" : `In${fx(0.52 * x + 0.53 * (1 - x))}Al${fx(0.48 * x)}Ga${fx(0.47 * (1 - x))}As`;
    default: return null;
  }
}
const MODEL_TAG = { AlGaAs_Gehrsitz: "Gehrsitz", AlGaInP_Adachi: "Adachi" };
// escaped HTML with alloy compositions subscripted: Al0.90Ga0.10As -> Al<sub>0.90</sub>Ga<sub>0.10</sub>As
const ALLOY_RE = /([A-Z][a-z]?)(\d*\.\d+)/g;
// dielectric compounds written with integer subscripts (SiO2 -> SiO<sub>2</sub>); a fixed list, so layer names like QW1 are left alone
const COMPOUND_RE = /\b(SiO2|Si3N4|Ta2O5|TiO2|HfO2|Nb2O5|Al2O3|Ga2O3|ZrO2|MgF2|CaF2|Y2O3|Sc2O3)\b/g;
function subHTML(s) { return esc(s).replace(/\)(\d*\.\d+)(?=[A-Z])/g, ")<sub>$1</sub>").replace(ALLOY_RE, "$1<sub>$2</sub>").replace(COMPOUND_RE, (m) => m.replace(/(\d+)/g, "<sub>$1</sub>")); }
// the same for SVG text (lowered, smaller tspans; works in every SVG renderer)
function subSVG(s) {
  const t = (c) => `<tspan dy="3.5" font-size="0.75em">${c}</tspan><tspan dy="-3.5">\u200b</tspan>`;
  return esc(s).replace(ALLOY_RE, (m, el, c) => el + t(c)).replace(COMPOUND_RE, (m) => m.replace(/(\d+)/g, (d) => t(d)));
}
// material labels such as AlxGa1-xAs with Unicode subscripts (AlₓGa₁₋ₓAs), for <option> text that cannot hold HTML
const LABEL_RE = /([A-Z][a-z]?)(x|y|\d*\.?\d+-x|\d*\.?\d+)(?=[A-Z()\]\s\/,]|$)/g;
const UNI_SUB = { 0: "₀", 1: "₁", 2: "₂", 3: "₃", 4: "₄", 5: "₅", 6: "₆", 7: "₇", 8: "₈", 9: "₉", "-": "₋", x: "ₓ", y: "ᵧ" };
function uniLabel(s) { return String(s).replace(LABEL_RE, (m, el, c) => el + [...c].map((ch) => UNI_SUB[ch] ?? ch).join("")); }
// <sub>..</sub> in a label as Unicode subscripts, for <option> text (letters without a Unicode subscript stay plain)
const UNI_SUB_ALL = Object.assign({}, UNI_SUB, { a: "ₐ", e: "ₑ", h: "ₕ", i: "ᵢ", j: "ⱼ", k: "ₖ", l: "ₗ", m: "ₘ", n: "ₙ", o: "ₒ", p: "ₚ", r: "ᵣ", s: "ₛ", t: "ₜ", u: "ᵤ", v: "ᵥ", "+": "₊", "(": "₍", ")": "₎" });
function htmlToUni(s) {
  return String(s).replace(/<sub>(.*?)<\/sub>/g, (m, c) => ([...c].every((ch) => UNI_SUB_ALL[ch]) ? [...c].map((ch) => UNI_SUB_ALL[ch]).join("") : c)).replace(/<[^>]+>/g, "");
}
// engine text (labels, references, warnings) as HTML: alloy and compound subscripts, x_ab -> x<sub>ab</sub>, ^n -> <sup>n</sup>
function richText(s) {
  return subHTML(String(s ?? "")).replace(/([A-Za-zαβγδεηκλτνωΓ])_\{?([A-Za-z0-9,]+)\}?/g, "$1<sub>$2</sub>").replace(/\^(−?-?\d+)/g, "<sup>$1</sup>");
}
function labelHTML(s) { return esc(s).replace(LABEL_RE, (m, el, c) => `${el}<sub>${c.replace("-", "−")}</sub>`); }
function matText(L) {
  if (isGradedLayer(L)) {
    const E = gradeEnd(L); const f0 = matFormula(L.material, L.x, L.y) || L.material, f1 = matFormula(E.material, E.x, E.y) || L.material;
    return `${f0} → ${f1} grade${MODEL_TAG[L.material] ? ` [${MODEL_TAG[L.material]}]` : ""}${L.real_index_only ? " (k = 0)" : ""}`;
  }
  const f = matFormula(L.material, L.x, L.y);
  let t = f || L.material;
  if (f && MODEL_TAG[L.material]) t += ` [${MODEL_TAG[L.material]}]`;
  if (L.index_mode === "fixed") t += " (fixed)";
  else if (L.real_index_only) t += " (k = 0)";
  return t;
}
/* Is this layer name one the program made up (so it may follow composition changes)? */
function isAutoName(L) {
  const n = (L.name || "").trim();
  return !n || n === L.material || n === S.matByKey[L.material]?.label || n === matFormula(L.material, L.x, L.y);
}
function renderStack() {
  const el = $("#stack"); if (!S.design) return;
  if (VIEW.mode === "diagram") { renderDiagramView(); renderFoot(); return; }
  const info = S.nodeInfo?.nodes || [];
  let k = 0; const rows = [];
  const selKey = S.sel.join(",");
  const boundary = (L, key, label) => {
    const n = key === "top" ? S.nodeInfo?.top : S.nodeInfo?.substrate;
    rows.push(`<div class="row boundary ${selKey === key ? "sel" : ""}" data-path="${key}">
      <div class="nm"><span class="caret"></span><span class="sw" style="background:${layerColor(L)}"></span><span class="t">${subHTML(L.name)}</span> <span class="badge">${label}</span></div>
      <div class="mat">${subHTML(matText(L))}</div><div class="num">∞</div><div class="num">${n ? fmt(n.n, 4) : ""}</div></div>`);
  };
  boundary(S.design.top, "top", "exit medium");
  const walk = (items, path, depth) => {
    items.forEach((it, i) => {
      const p = [...path, i]; const key = p.join(",");
      const pad = `style="padding-left:${10 + depth * 16}px"`;
      if (it.kind === "group") {
        const coll = S.collapsed.has(it._id);
        const k0 = k; const countLayers = (g) => g.children.reduce((a, c) => a + (c.kind === "group" ? countLayers(c) : 1), 0);
        const per = sumThick(it, k0, info);
        rows.push(`<div class="row group ${selKey === key ? "sel" : ""}" data-path="${key}" ${pad} title="${countLayers(it)} layer${countLayers(it) === 1 ? "" : "s"} per period, repeated ${it.repeats}×">
          <div class="nm"><span class="caret" data-toggle="${it._id}">${coll ? "▸" : "▾"}</span><span class="t">${subHTML(it.name)}</span>
          <span class="rep">× <input type="number" min="0" step="1" value="${it.repeats}" data-rep="${key}"></span>
          ${it.role !== "none" ? `<span class="badge role">${ROLES.find((r) => r[0] === it.role)?.[1] || it.role}</span>` : ""}${isGraded(it) ? `<span class="badge grade" title="${gradeTag(it)}">graded</span>` : ""}</div>
          <div class="num" title="period × repeats">${fmt(per * it.repeats, 4)}</div><div class="num"></div></div>`);
        if (!coll) walk(it.children, p, depth + 1); else k += countLeaves(it);
      } else {
        const ni = info[k++] || {};
        rows.push(`<div class="row ${selKey === key ? "sel" : ""}" data-path="${key}" ${pad}>
          <div class="nm"><span class="caret"></span><span class="sw" style="background:${layerFill(it)}"></span><span class="t">${subHTML(it.name)}</span>
          ${it.layer_type === "active" ? '<span class="badge active">active</span>' : ""}${it.marked ? '<span class="badge mark" title="marked for cavity tuning">λ</span>' : ""}${it.aperture ? `<span class="badge ap" title="aperture layer (${esc((window.AP_KIND_SHORT || {})[it.aperture.kind] || it.aperture.kind || "custom")}): differs inside and outside the aperture, see the Aperture tab">ap</span>` : ""}</div>
          <div class="mat">${subHTML(matText(it))}</div><div class="num">${fmt(ni.d, 4)}</div><div class="num">${fmt(ni.n, 4)}</div></div>`);
      }
    });
  };
  walk(S.design.stack, ["stack"], 0);
  boundary(S.design.substrate, "sub", "substrate");
  el.innerHTML = rows.join("");
  renderFoot();
}
function renderFoot() {
  const ni = S.nodeInfo;
  $("#stack-foot").innerHTML = ni ? `<span><b>${ni.n_layers}</b> layers</span><span>total <b>${fmt(ni.total_nm / 1000, 4)}</b> µm</span>
    ${S.analysis ? `<span>λ<sub>las</sub> <b>${fmt(S.analysis.results.wavelength, 6)}</b> nm</span><span>g<sub>th</sub> <b>${fmt(S.analysis.results.threshold_gain, 5)}</b> cm⁻¹</span>` : ""}` : "";
}
function countLeaves(g) { return g.children.reduce((a, c) => a + (c.kind === "group" ? countLeaves(c) : 1), 0); }
function sumThick(g, k0, info) {
  // physical thickness of ONE period of group g, whose first leaf has DFS index k0 in info
  let k = k0;
  const period = (grp) => grp.children.reduce((t, c) => {
    if (c.kind === "group") return t + period(c) * c.repeats;
    return t + (info[k++]?.d || 0);
  }, 0);
  return period(g);
}

$("#stack").addEventListener("click", (e) => {
  const tog = e.target.closest("[data-toggle]");
  if (tog) { const id = +tog.dataset.toggle; S.collapsed.has(id) ? S.collapsed.delete(id) : S.collapsed.add(id); renderStack(); return; }
  if (e.target.matches("input")) return;
  const row = e.target.closest(".row"); if (!row) return;
  S.sel = row.dataset.path.split(",").map((v) => (/^\d+$/.test(v) ? +v : v));
  renderStack(); renderProps();
});
$("#stack").addEventListener("change", (e) => {
  if (!e.target.dataset.rep) return;
  const path = e.target.dataset.rep.split(",").map((v) => (/^\d+$/.test(v) ? +v : v));
  const g = getAt(path); g.repeats = Math.max(0, parseInt(e.target.value) || 0); changed();
});

function stackAction(act, payload) {
  const path = S.sel; const inStack = path[0] === "stack" && path.length > 1;
  const sel = inStack ? getAt(path) : null;
  const list = inStack ? parentList(path) : S.design.stack;
  const idx = inStack ? path[path.length - 1] : (path[0] === "top" ? -1 : S.design.stack.length - 1);
  const base = inStack ? path.slice(0, -1) : ["stack"];
  const insertAfter = (obj) => { tagIds([obj]); list.splice(idx + 1, 0, obj); S.sel = [...base, idx + 1]; };
  switch (act) {
    case "add-layer": {
      const tmpl = sel && sel.kind === "layer" ? Object.assign(stripIds(sel), { marked: false }) : newLayer();
      insertAfter(newLayer(tmpl)); break;
    }
    case "add-group": insertAfter(newGroup({ name: "DBR", repeats: 10 })); break;
    case "insert": insertAfter(payload); break;
    case "dup": if (!sel) return; insertAfter(stripIds(sel)); break;
    case "del": if (!sel) return; list.splice(idx, 1); S.sel = list.length ? [...base, Math.min(idx, list.length - 1)] : (base.length > 1 ? base : ["top"]); break;
    case "up": if (!sel || idx === 0) return; [list[idx - 1], list[idx]] = [list[idx], list[idx - 1]]; S.sel = [...base, idx - 1]; break;
    case "down": if (!sel || idx >= list.length - 1) return; [list[idx + 1], list[idx]] = [list[idx], list[idx + 1]]; S.sel = [...base, idx + 1]; break;
    case "indent": {
      if (!sel || idx === 0 || list[idx - 1].kind !== "group") { toast("Select an item directly below a group to move it into that group."); return; }
      const g = list[idx - 1]; list.splice(idx, 1); g.children.push(sel); S.collapsed.delete(g._id);
      S.sel = [...base, idx - 1, g.children.length - 1]; break;
    }
    case "outdent": {
      if (!sel || base.length < 2) return;
      const gpath = base; const glist = parentList(gpath); const gidx = gpath[gpath.length - 1];
      list.splice(idx, 1); glist.splice(gidx + 1, 0, sel); S.sel = [...gpath.slice(0, -1), gidx + 1]; break;
    }
    default: return;
  }
  changed();
}
$$(".stack-tools [data-act]").forEach((b) => b.addEventListener("click", () => stackAction(b.dataset.act)));

/* ------------------------------------------------------------------ properties */
function matOptions(cur) {
  const cats = {};
  S.materials.forEach((m) => (cats[m.category] = cats[m.category] || []).push(m));
  return Object.entries(cats).map(([c, ms]) => `<optgroup label="${esc(c)}">${ms.map((m) =>
    `<option value="${m.key}" ${m.key === cur ? "selected" : ""}>${esc(uniLabel(m.label))}</option>`).join("")}</optgroup>`).join("");
}
function renderProps() {
  if (window.selHighlight) setTimeout(selHighlight, 0);
  const el = $("#props"); const it = S.design && getAt(S.sel);
  if (!it) { el.innerHTML = '<div class="empty">Select a layer or group.</div>'; $("#props-title").textContent = "Properties"; return; }
  const isBoundary = S.sel[0] !== "stack";
  if (it.kind === "group") {
    $("#props-title").textContent = "Group";
    el.innerHTML = `<div class="form">
      <label>Name</label><input type="text" data-f="name" value="${esc(it.name)}">
      <label>Repetitions</label><div class="pair"><input type="number" min="0" step="1" data-f="repeats" value="${it.repeats}"><span class="hint">number of periods (DBR pairs, QWs…)</span></div>
      <label>Role</label><select data-f="role">${ROLES.map(([v, l]) => `<option value="${v}" ${v === it.role ? "selected" : ""}>${l}</option>`).join("")}</select>
      <div class="full hint">Mark the mirror groups as Top / Bottom DBR so the Reflectance tab can show each mirror from the cavity, and the loss budget can be split by region. Layers inside a group are listed top → bottom.</div>
      ${gradingForm(it)}
      ${roughForm(it, "every layer in this group (a layer's own value wins)")}
    </div>`;
  } else {
    $("#props-title").textContent = isBoundary ? (S.sel[0] === "top" ? "Exit medium (top, semi-infinite)" : "Substrate (bottom, semi-infinite)") : "Layer";
    const m = S.matByKey[it.material] || {};
    const ni = nodeValue(S.sel);
    const canFca = !isBoundary && (it.layer_type === "n-type" || it.layer_type === "p-type");
    const useFca = canFca && it.absorption_mode === "doping";
    el.innerHTML = `<div class="form">
      <label>Name</label><input type="text" data-f="name" value="${esc(it.name)}">
      <label>Material</label><select data-f="material">${matOptions(it.material)}</select>
      ${m.x_label ? `<label>${esc(m.x_label)}${isGradedLayer(it) ? " (top)" : ""}</label><div class="pair"><input type="number" step="0.01" min="${m.x_range?.[0] ?? 0}" max="${m.x_range?.[1] ?? 1}" data-f="x" value="${it.x}">${ni?.eg ? `<span class="hint">E<sub>g</sub>(Γ) = ${fmt(ni?.grade ? ni.grade.eg_top : ni.eg, 4)} eV (${fmt(1239.842 / (ni?.grade ? ni.grade.eg_top : ni.eg), 4)} nm)</span>` : ""}</div>` : ""}
      ${m.y_label ? `<label>${esc(m.y_label)}${isGradedLayer(it) ? " (top)" : ""}</label><input type="number" step="0.01" data-f="y" value="${it.y}">` : ""}
      ${!isBoundary && m.x_label && it.index_mode !== "fixed" ? gradeForm(it, m, ni) : ""}
      <label>Index source</label>${it.material === "Generic" ? '<div class="hint">Fixed n, k (Generic has no material model)</div>' : `<div class="seg" data-seg="index_mode"><button data-v="model" class="${it.index_mode === "model" ? "on" : ""}">Material model</button><button data-v="fixed" class="${it.index_mode === "fixed" ? "on" : ""}">Fixed n, k</button></div>`}
      ${it.index_mode === "fixed" ? `<label>n (real)</label><input type="number" step="0.0001" data-f="n_real" value="${it.n_real}">` :
        `<label>n at λ<sub>design</sub></label><div class="hint">${ni ? `${fmt(ni.n, 6)} + ${fmt(ni.k, 3)} i` : "—"}</div>
        <label>Real index only</label><div class="pair"><input type="checkbox" data-f="real_index_only" ${it.real_index_only ? "checked" : ""}><span class="hint">ignore the material's k (set k = 0); enter your own loss as α or k below</span></div>`}
      <label>k (added)</label><div class="pair"><input type="number" step="0.0001" data-f="n_imag" value="${it.n_imag}"><span class="hint">extinction coeff., &gt;0 = loss</span></div>
      ${isBoundary ? "" : `<label>Thickness</label><div class="pair"><input type="number" step="any" data-f="thickness" value="${it.thickness}">
        <div class="seg" data-seg="thickness_unit"><button data-v="nm" class="${it.thickness_unit === "nm" ? "on" : ""}">nm</button><button data-v="waves" class="${it.thickness_unit === "waves" ? "on" : ""}">waves</button></div></div>
        <label></label><div class="hint">${ni ? `= ${fmt(ni.d, 6)} nm physical, ${fmt(ni.n * ni.d / S.design.design_wavelength, 5)} λ optical` : ""}</div>`}
      <label>Layer type</label><select data-f="layer_type">${LAYER_TYPES.map(([v, l]) => `<option value="${v}" ${v === it.layer_type ? "selected" : ""}>${l}</option>`).join("")}</select>
      <label>Doping</label><div class="pair"><input type="text" inputmode="decimal" data-f="doping" data-num="1" style="width:110px" value="${it.doping ? (+it.doping).toExponential(2).replace("e+", "e") : 0}"><span class="hint">cm⁻³${useFca ? (ni?.fca?.family === "N" && it.layer_type === "p-type" ? " — Mg concentration (absorption scales with Mg, not holes)" : "") : (canFca ? " (sets α only with “From doping” below)" : " (recorded only)")}</span></div>
      ${canFca ? `<label>Absorption α</label><div class="seg" data-seg="absorption_mode"><button data-v="manual" class="${useFca ? "" : "on"}">Manual</button><button data-v="doping" class="${useFca ? "on" : ""}">From doping</button></div>` : ""}
      ${useFca && (ni?.fca?.variants || []).length > 1 ? `<label>Model</label><select data-f="fca_model">${ni.fca.variants.map(([v, l], i) => `<option value="${v}" ${(it.fca_model || ni.fca.variants[0][0]) === v ? "selected" : ""}>${esc(l)}</option>`).join("")}</select>` : ""}
      ${useFca ? `<label>σ (${ni?.fca?.family === "N" && it.layer_type === "p-type" ? "per Mg" : it.layer_type === "p-type" ? "holes" : "electrons"})</label><div class="pair"><input type="text" inputmode="decimal" data-f="sigma_fc" style="width:110px" placeholder="${ni?.fca?.sigma ? (+ni.fca.sigma).toExponential(2).replace("e+", "e") : "none"}" value="${it.sigma_fc ? (+it.sigma_fc).toExponential(2).replace("e+", "e") : ""}"><span class="hint">cm² (blank = literature value)</span></div>
      <label></label><div class="hint">α = σ·N = <b>${ni ? fmt(ni.alpha, 4) : "—"}</b> cm⁻¹ at λ<sub>design</sub>${ni?.fca?.ref ? `<br>${esc(ni.fca.ref)}` : (it.sigma_fc ? "" : "<br>No literature model for this material; enter σ.")}</div>` :
        `<label>${canFca ? "" : "Absorption α"}</label><div class="pair"><input type="number" step="0.1" data-f="absorption" value="${it.absorption}"><span class="hint">cm⁻¹ (free-carrier etc.; ${it.layer_type === "active" ? "background loss — threshold gain is added on top" : "&lt;0 = gain"})</span></div>`}
      ${isBoundary ? "" : `<label>Marked</label><div class="pair"><input type="checkbox" data-f="marked" ${it.marked ? "checked" : ""}><span class="hint">adjusted by “Tune cavity” and “Center wells” (mark one layer above and one below the wells)</span></div>
      <label>Aperture</label><div class="hint">${it.aperture ? `<b>${esc((window.AP_KIND_SHORT || {})[it.aperture.kind] || "custom")}</b> aperture layer: ` : "not an aperture layer: "}set on the <a href="#" onclick="document.querySelector('[data-tab=aperture]').click(); return false">Aperture tab</a></div>`}
      ${S.sel[0] === "top" ? "" : roughForm(it, S.sel[0] === "substrate" ? "the substrate surface" : "this layer's top surface")}
      ${m.reference ? `<div class="full hint">Model: ${esc(m.reference).replace(/\n/g, "<br>")}${m.notes ? " — " + esc(m.notes) : ""}</div>` : ""}
    </div>`;
  }
}
/* ---- roughness override of a layer / group (shown only while interface roughness is on) */
function roughForm(it, what) {
  if (!(S.design.roughness && S.design.roughness.enabled)) return "";
  return `<label>Roughness σ</label><div class="pair"><input type="text" inputmode="decimal" data-f="roughness_nm" style="width:80px" placeholder="design" value="${it.roughness_nm != null ? it.roughness_nm : ""}"><span class="hint">nm RMS of ${what}; blank = the Results-tab setting</span></div>`;
}
/* ---- composition-graded layer (layer option) */
function gradeForm(L, m, ni) {
  const on = isGradedLayer(L); const g = Object.assign({ x_bottom: L.x, y_bottom: L.y, steps: 5, profile: "linear" }, L.grade || {});
  const dis = on ? "" : "disabled";
  return `<label>Graded</label><div class="pair"><input type="checkbox" data-f="gr_on" ${on ? "checked" : ""}><span class="hint">composition changes from the top face to the bottom face of this layer</span></div>
    ${on ? `<label>${esc(m.x_label)} (bottom)</label><div class="pair"><input type="number" step="0.01" min="${m.x_range?.[0] ?? 0}" max="${m.x_range?.[1] ?? 1}" data-f="gr_x_bottom" value="${g.x_bottom}">${ni?.grade?.eg_bottom ? `<span class="hint">E<sub>g</sub>(Γ) = ${fmt(ni.grade.eg_bottom, 4)} eV (${fmt(1239.842 / ni.grade.eg_bottom, 4)} nm)</span>` : ""}</div>
    ${m.y_label ? `<label>${esc(m.y_label)} (bottom)</label><input type="number" step="0.01" data-f="gr_y_bottom" value="${g.y_bottom}">` : ""}
    <label>Profile</label><select data-f="gr_profile" ${dis}>${[["linear", "linear"], ["biparabolic", "bi-parabolic (S-shaped)"]].map(([v, l]) => `<option value="${v}" ${v === g.profile ? "selected" : ""}>${l}</option>`).join("")}</select>
    <label>Steps</label><div class="pair"><input type="number" min="1" max="100" step="1" data-f="gr_steps" value="${g.steps}" ${dis}><span class="hint">equal-thickness sub-layers used in the calculation${ni ? ` (${fmt(ni.d / Math.max(+g.steps, 1), 4)} nm each)` : ""}; n = ${ni?.grade ? `${fmt(ni.grade.n_top, 5)} (first step) → ${fmt(ni.grade.n_bottom, 5)} (last step)` : "—"}</span></div>` : ""}`;
}
/* ---- graded interfaces (group option) */
const GRADE_DEF = { profile: "none", thickness_nm: 20, steps: 10, keep_period: true };
function gradable(g) {
  if (!g || g.kind !== "group" || g.children.length < 2 || g.children.some((c) => c.kind === "group")) return false;
  const m = g.children.length;
  return g.children.some((A, i) => { const B = g.children[(i + 1) % m];
    return A.material === B.material && A.index_mode === "model" && B.index_mode === "model" && !!S.matByKey[A.material]?.x_label; });
}
function isGraded(g) { return !!(g && g.grading && g.grading.profile && g.grading.profile !== "none" && +g.grading.thickness_nm > 0 && gradable(g)); }
function gradeTag(g) { return isGraded(g) ? `${fmt(+g.grading.thickness_nm, 3)} nm ${g.grading.profile === "biparabolic" ? "bi-parabolic" : "linear"} grade` : ""; }
function gradingForm(g) {
  const isDbr = g.role === "top_dbr" || g.role === "bottom_dbr";
  if (!gradable(g)) return isDbr ? `<div class="full sec-h">Graded interfaces</div><div class="full hint">Grading needs a group of plain layers with the same alloy on both sides of an interface (e.g. two AlGaAs compositions).</div>` : "";
  const G = Object.assign({}, GRADE_DEF, g.grading || {}); const on = G.profile !== "none";
  return `<div class="full sec-h">Graded interfaces</div>
      <label>Grading</label><select data-f="g_profile">${[["none", "abrupt (none)"], ["linear", "linear"], ["biparabolic", "bi-parabolic (S-shaped)"]].map(([v, l]) => `<option value="${v}" ${v === G.profile ? "selected" : ""}>${l}</option>`).join("")}</select>
      <label>Grade thickness</label><div class="pair"><input type="number" min="0" step="1" data-f="g_thickness_nm" value="${G.thickness_nm}" ${on ? "" : "disabled"}><span class="hint">nm per interface, centered on it</span></div>
      <label>Steps</label><div class="pair"><input type="number" min="1" max="100" step="1" data-f="g_steps" value="${G.steps}" ${on ? "" : "disabled"}><span class="hint">sub-layers per grade (${fmt(G.thickness_nm / Math.max(G.steps, 1), 3)} nm each)</span></div>
      <label>Keep Bragg period</label><div class="pair"><input type="checkbox" data-f="g_keep_period" ${G.keep_period ? "checked" : ""} ${on ? "" : "disabled"}><span class="hint">rescale the uniform parts so a period keeps its optical thickness</span></div>
      <div class="full hint">Every interface inside the group is graded, including those between periods; the group's outer faces stay abrupt. Composition follows the profile in equal-thickness steps; doping and absorption come from the nearer layer.</div>`;
}
function nodeValue(path) {
  if (!S.nodeInfo) return null;
  if (path[0] === "top") return Object.assign({ d: 0, eg: null }, S.nodeInfo.top);
  if (path[0] === "sub") return Object.assign({ d: 0, eg: null }, S.nodeInfo.substrate);
  // DFS index of this layer
  let k = 0, found = null;
  const walk = (items, p) => { items.forEach((it, i) => { const q = [...p, i]; if (it.kind === "group") walk(it.children, q); else { if (q.join(",") === path.join(",")) found = k; k++; } }); };
  walk(S.design.stack, ["stack"]);
  return found === null ? null : S.nodeInfo.nodes[found];
}
$("#props").addEventListener("change", (e) => {
  const f = e.target.dataset.f; if (!f) return;
  const it = getAt(S.sel);
  if (f.startsWith("gr_")) {                                  // composition grade of a layer
    const k = f.slice(3);
    if (k === "on") it.grade = e.target.checked ? { x_bottom: +it.x || 0, y_bottom: +it.y || 0, steps: 5, profile: "linear" } : null;
    else {
      const LIMG = { x_bottom: [+(e.target.min || 0), +(e.target.max || 1), "Composition at the bottom"], y_bottom: [0, 1, "Composition at the bottom"], steps: [1, 100, "Grade steps"] }[k];
      let v = e.target.value;
      if (LIMG) {
        const n = Number(String(v).trim());
        if (String(v).trim() === "" || !Number.isFinite(n) || n < LIMG[0] || n > LIMG[1] || (k === "steps" && !Number.isInteger(n))) {
          toast(`${LIMG[2]}: “${v || "blank"}” is not valid. Enter ${k === "steps" ? "a whole number" : "a number"} from ${LIMG[0]} to ${LIMG[1]}. Kept the previous value.`, true);
          renderProps(); return;
        }
        v = n;
      }
      it.grade = Object.assign({ x_bottom: +it.x || 0, y_bottom: +it.y || 0, steps: 5, profile: "linear" }, it.grade || {}, { [k]: v });
    }
    changed(); renderProps(); return;
  }
  if (f.startsWith("g_")) {                                   // grading settings of a group
    const k = f.slice(2); let v = e.target.type === "checkbox" ? e.target.checked : e.target.value;
    if (k === "thickness_nm") v = Math.max(0, parseFloat(v) || 0);
    if (k === "steps") v = Math.min(100, Math.max(1, parseInt(v) || 1));
    it.grading = Object.assign({}, GRADE_DEF, it.grading || {}, { [k]: v });
    changed(); renderProps(); return;
  }
  // numeric fields: refuse blank, non-numeric and out-of-range entries (the panel is redrawn with the old value)
  if (e.target.type === "number" || e.target.dataset.num) {
    const LIM = { thickness: [0, 1e6, "Thickness"], x: [+(e.target.min || 0), +(e.target.max || 1), "Composition x"], y: [0, 1, "Composition y"],
      n_real: [1e-6, 50, "Refractive index n"], n_imag: [-50, 50, "Extinction k"], absorption: [-1e7, 1e7, "Absorption α"],
      doping: [0, 1e22, "Doping"], repeats: [0, 2000, "Repeats"], g_thickness_nm: [0, 200, "Grading thickness"], g_steps: [1, 100, "Grading steps"] }[f];
    const raw = String(e.target.value).trim(); const n = Number(raw);
    const whole = f === "repeats" || f === "g_steps";
    if (LIM && (raw === "" || !Number.isFinite(n) || n < LIM[0] || n > LIM[1] || (whole && !Number.isInteger(n)))) {
      const why = f === "doping" && n < 0 ? " Doping is a concentration; choose n- or p-type with the Type selector." : "";
      toast(`${LIM[2]}: “${raw || "blank"}” is not valid. Enter ${whole ? "a whole number" : "a number"} from ${LIM[0]} to ${LIM[1]}.${why} Kept the previous value.`, true);
      renderProps(); return;
    }
  }
  let v = e.target.type === "checkbox" ? e.target.checked : e.target.value;
  if (e.target.dataset.num) v = parseFloat(v);
  if (f === "doping" && v > 0 && it.absorption_mode !== "doping" && (it.layer_type === "n-type" || it.layer_type === "p-type")) {
    const ni = nodeValue(S.sel);                                  // fill α from the literature model when one exists
    if (ni?.fca?.family) { it.absorption_mode = "doping"; toast("Absorption α now follows the doping (literature model). Choose “Manual” to type your own α."); }
  }
  if (f === "roughness_nm") {
    const t = String(v).trim(), n = Number(t);
    if (t === "") delete it.roughness_nm;
    else if (!Number.isFinite(n) || n < 0 || n > 100) { toast(`Roughness σ: “${t}” is not valid. Enter a number from 0 to 100 nm, or leave it blank for the design setting. Kept the previous value.`, true); renderProps(); return; }
    else it.roughness_nm = n;
    changed(); return;
  }
  if (f === "sigma_fc") { const t = String(v).trim(); v = t === "" ? null : (Math.abs(parseFloat(t)) || null); }
  if (e.target.type === "number") v = f === "repeats" ? Math.max(0, parseInt(v) || 0) : (parseFloat(v) || 0);
  if (f === "material" && v === "Generic" && it.index_mode !== "fixed") {   // keep the current index as the fixed value
    const ni = nodeValue(S.sel); it.index_mode = "fixed"; if (ni) it.n_real = +ni.n.toFixed(6);   // k stays the "added" k; absorption α is kept separately
  }
  if (f === "material") {
    const m = S.matByKey[v];
    if (m && it.layer_type !== "active" && ["dielectric", "metal", "oxide"].includes(m.default_type)) it.layer_type = m.default_type;
  }
  if (f === "thickness_unit") return;
  if (f === "material" || f === "x" || f === "y") {           // auto-named layers follow the composition
    const auto = isAutoName(it); it[f] = v;
    if (auto) it.name = matFormula(it.material, it.x, it.y) || it.material;
    changed(); return;
  }
  it[f] = v; changed();
});
$("#props").addEventListener("click", (e) => {
  const b = e.target.closest(".seg button"); if (!b) return;
  const f = b.parentElement.dataset.seg; const it = getAt(S.sel); const v = b.dataset.v;
  if (it[f] === v) {        // re-clicking "Material model" still clears a leftover fixed k
    if (f === "index_mode" && v === "model" && it.n_imag) { it.n_imag = 0; toast("Cleared the extra k; the material model now sets n and k"); changed(); }
    return;
  }
  if (f === "thickness_unit") {
    // keep the physical thickness when switching units
    const ni = nodeValue(S.sel); const lam = S.design.design_wavelength;
    if (ni && ni.d) it.thickness = v === "nm" ? +ni.d.toFixed(4) : +(ni.d * ni.n / lam).toFixed(6);
  }
  if (f === "index_mode" && v === "fixed") { const ni = nodeValue(S.sel); if (ni) it.n_real = +ni.n.toFixed(6); }
  if (f === "index_mode" && v === "model" && it.n_imag) { toast(`Cleared the fixed k = ${fmt(it.n_imag, 4)}; the material model now sets n and k`); it.n_imag = 0; }
  it[f] = v; changed();
});
$("#design-name").addEventListener("input", () => { S.design.name = $("#design-name").textContent.trim(); persist(); });
$("#design-notes").addEventListener("input", () => { if (S.design) { S.design.notes = $("#design-notes").value; persist(); } });
$("#design-notes").addEventListener("change", () => snapshot());
// Design Notes: shown formatted (alloy and compound subscripts, ^n superscripts); click or Edit for the plain text
function notesView() {
  const v = $("#notes-view"); if (!v) return;
  const t = $("#design-notes").value;
  v.innerHTML = t.trim() ? subHTML(t).replace(/\^(−?-?\d+)/g, "<sup>$1</sup>").replace(/\blambda\b/g, "λ").replace(/(\d) um\b/g, "$1 µm") : '<span class="hint">No notes yet. Click Edit to add some.</span>';
}
function notesEdit(on) {
  if (notesEdit.busy) return;                            // hiding the focused textarea fires its blur: no re-entry
  notesEdit.busy = true;
  try { notesEditNow(on); } finally { notesEdit.busy = false; }
}
function notesEditNow(on) {
  $("#design-notes").style.display = on ? "" : "none"; $("#notes-view").style.display = on ? "none" : "";
  $("#notes-edit").textContent = on ? "Done" : "Edit";
  if (on) $("#design-notes").focus(); else notesView();
}
$("#notes-edit").addEventListener("click", () => notesEdit($("#design-notes").style.display === "none"));
$("#notes-view").addEventListener("click", () => { if (!getSelection().toString()) notesEdit(true); });
$("#design-notes").addEventListener("blur", (e) => { if (e.relatedTarget !== $("#notes-edit")) notesEdit(false); });
$("#design-temp").addEventListener("change", (e) => {
  e.target.dataset.good = String(S.design.temperature);
  const v = readNum(e.target, { min: -273.15, minEx: true, max: 1000, label: "Temperature", unit: "°C" });
  if (v === S.design.temperature) return;
  S.design.temperature = v; changed();
  if (v < -73 || v > 227) toast(`T = ${v} °C is outside 200–500 K, where the temperature-dependent index models are fitted; results there are extrapolated.`, true);
});
$("#design-lambda").addEventListener("change", (e) => {
  e.target.dataset.good = String(S.design.design_wavelength);
  const v = readNum(e.target, { min: 100, max: 20000, label: "Design wavelength", unit: "nm" });
  if (v === S.design.design_wavelength) return;
  S.design.design_wavelength = v; changed();
});

/* ------------------------------------------------------------------ field plot */
// remember each plot's axis ranges after every full redraw, for the Reset button
// Plot text: Unicode super/subscript characters (cm⁻¹, 10¹⁸, λ₀) come from mixed fallback fonts in the plot's SVG text
// and look uneven, so every title, axis title and legend name is converted to Plotly's <sup>/<sub> markup
const SUP_MAP = { "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁻": "−", "⁺": "+" };
const SUB_MAP = { "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4", "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9", "₋": "−", "ₓ": "x", "ᵢ": "i", "ₜ": "t", "ₕ": "h", "ₛ": "s", "ₘ": "m" };
function plotText(s) {
  return String(s).replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]+/g, (m) => `<sup>${[...m].map((c) => SUP_MAP[c]).join("")}</sup>`)
    .replace(/[₀₁₂₃₄₅₆₇₈₉₋ₓᵢₜₕₛₘ]+/g, (m) => `<sub>${[...m].map((c) => SUB_MAP[c]).join("")}</sub>`);
}
function plotTextDeep(o, key) {
  if (typeof o === "string") return key === "text" || key === "name" || key === "title" ? plotText(o) : o;
  if (Array.isArray(o)) return key === "data" ? o.map((t) => plotTextDeep(t)) : o;
  if (o && typeof o === "object" && !(o instanceof HTMLElement)) {
    const r = {}; for (const [k, v] of Object.entries(o)) r[k] = (k === "x" || k === "y" || k === "z") ? v : plotTextDeep(v, k);
    return r;
  }
  return o;
}
const _plotlyReact = Plotly.react;
Plotly.react = function (el, ...args) {
  if (args.length) args[0] = plotTextDeep(args[0], "data");
  if (args.length > 1) args[1] = plotTextDeep(args[1]);
  const [data, layout, config] = args;
  try { el._last = { data, layout: JSON.stringify(layout || {}), config }; } catch (_) { /* */ }
  return Promise.resolve(_plotlyReact.call(Plotly, el, ...args)).then((gd) => {
    const g = gd || el, L = g._fullLayout || {}; const home = {};
    for (const ax of Object.keys(L).filter((a) => /^[xy]axis\d*$/.test(a))) if (L[ax] && Array.isArray(L[ax].range)) home[ax] = L[ax].range.slice();
    g._home = home;
    if (g._autoLegend) placeLegend(g);
    return g;
  });
};
// legend inside the axes, in the corner where it covers the fewest data points
function placeLegend(el) {
  const L = el._fullLayout; if (!L || !L.showlegend) return;
  const lg = el.querySelector(".legend"); if (!lg) return;
  const bb = lg.getBBox ? lg.getBBox() : null; const xa = L.xaxis, ya = L.yaxis; if (!bb || !xa || !ya) return;
  // work in pixels; the legend box is padded so a curve running along its edge also counts as covered
  const W = xa._length, Hh = ya._length, PAD = 10;
  const px = (ax, v, len) => { const r = ax.range; const t = ax.type === "log" ? Math.log10(Math.max(v, 1e-300)) : v; return (t - r[0]) / (r[1] - r[0]) * len; };
  const corners = [["right", "top", 0.99, 0.98], ["left", "top", 0.01, 0.98], ["right", "bottom", 0.99, 0.02], ["left", "bottom", 0.01, 0.02]];
  // polylines of every visible trace, in plot pixels (y up)
  const lines = [];
  for (const tr of el.data || []) {
    if (tr.visible === false || tr.visible === "legendonly" || !tr.x || !tr.y) continue;
    const yax = tr.yaxis === "y2" ? L.yaxis2 : ya; if (!yax) continue;
    const step = Math.max(1, Math.floor(tr.x.length / 2000)); const pts = [];
    for (let i = 0; i < tr.x.length; i += step) {
      const v = tr.y[i]; if (v == null || !Number.isFinite(+v)) { pts.push(null); continue; }
      pts.push([px(xa, +tr.x[i], W), px(yax, +v, Hh)]);
    }
    lines.push(pts);
  }
  let best = null;
  for (const [xan, yan, x, y] of corners) {
    const bw = bb.width, bh = bb.height;
    const x0 = (xan === "right" ? x * W - bw : x * W) - PAD, x1 = x0 + bw + 2 * PAD;
    const y0 = (yan === "top" ? y * Hh - bh : y * Hh) - PAD, y1 = y0 + bh + 2 * PAD;
    const inside = (p) => p[0] >= x0 && p[0] <= x1 && p[1] >= y0 && p[1] <= y1;
    let n = 0;   // length (px) of curve inside the padded box, plus a little for each point
    for (const pts of lines) for (let i = 0; i < pts.length; i++) {
      const p = pts[i]; if (!p) continue;
      if (inside(p)) n += 3;
      const q = pts[i + 1]; if (!q) continue;
      const len = Math.hypot(q[0] - p[0], q[1] - p[1]); const k = Math.min(200, Math.ceil(len / 2));
      if (k <= 1) { if (inside(p)) n += len; continue; }
      for (let j = 0; j < k; j++) { const t = (j + 0.5) / k; if (inside([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])])) n += len / k; }
    }
    if (!best || n < best.n - 1e-6) best = { n, xan, yan, x, y };
    if (n === 0) break;
  }
  const cur = L.legend;
  if (!best) return;
  // every corner hides a real stretch of curve (dense phase plots): put the legend under the plot instead
  if (best.n > 40) {
    if (cur.yref === "container") return;
    const h = bb.height + 12;
    plotQueue(el, () => Plotly.relayout(el, { "legend.xref": "paper", "legend.x": 0, "legend.xanchor": "left", "legend.yref": "container", "legend.y": 0.01, "legend.yanchor": "bottom",
      "margin.b": (L.margin?.b || 50) + h }));
    return;
  }
  if (cur.xanchor !== best.xan || cur.yanchor !== best.yan)
    plotQueue(el, () => Plotly.relayout(el, { "legend.x": best.x, "legend.xanchor": best.xan, "legend.y": best.y, "legend.yanchor": best.yan }));
}
// wrap long legend text at about `width` characters (Plotly legends do not wrap on their own)
function wrapLegend(html, width = 34) {
  html = html.replace(/ = /g, "&nbsp;=&nbsp;");          // keep "λ0 = 980 nm" on one line
  html = html.replace(/(\d) nm/g, "$1&nbsp;nm");
  return html.split("<br>").map((line) => {
    const words = line.split(" "); const out = []; let cur = "";
    const vis = (s) => s.replace(/<[^>]+>/g, "").replace(/&[a-z]+;/g, "x").length;
    for (const w of words) { if (cur && vis(cur) + 1 + vis(w) > width) { out.push(cur); cur = w; } else cur = cur ? cur + " " + w : w; }
    if (cur) out.push(cur); return out.join("<br>");
  }).join("<br>");
}
// alloy formula with subscripted compositions: Al0.90Ga0.10As -> Al<sub>0.90</sub>Ga<sub>0.10</sub>As
function subFormula(f) { return String(f).replace(/([A-Za-z])(\d*\.\d+|\d+)/g, "$1<sub>$2</sub>"); }
// run relayouts on one plot one after another
function plotQueue(el, fn) { el._q = (el._q || Promise.resolve()).then(fn).catch((e) => console.warn(e)); return el._q; }
window.plotQueue = plotQueue;
const PLOT_FONT = { family: "Inter, Arial, sans-serif", size: 13, color: "#18202b" };
const PLOT_CONFIG = { responsive: true, displaylogo: false, doubleClick: false, toImageButtonOptions: { format: "png", scale: 4, filename: "vcsel_plot" },
  modeBarButtonsToRemove: ["lasso2d", "select2d"], displayModeBar: false };   // labeled toolbar above each plot instead (stackviz.js)
function xmap(z, P) {
  const units = $("#f-units").value; const origin = $("#f-origin").value;
  const tot = P.total_thickness;
  const zz = origin === "top" ? z : tot - z;
  return units === "um" ? zz / 1000 : zz;
}
function plotField() {
  const P = S.profile; const el = $("#plot-field"); if (!P) return;
  const show = $("#f-show").value; const units = $("#f-units").value;
  const traces = []; const A = S.analysis;
  const nx = P.z.map((z) => xmap(z, P));
  if (show !== "E2" || !A) traces.push({ x: nx, y: P.n, name: "refractive index n", type: "scatter", mode: "lines",
    line: { color: "#1f5fae", width: 1.4, shape: "linear" }, yaxis: A && show === "both" ? "y2" : "y", hovertemplate: "n = %{y:.5f}<extra></extra>" });
  if (A && show !== "n") {
    const f = A.field;
    traces.push({ x: f.z.map((z) => xmap(z, P)), y: f.E2, name: "|E|²", type: "scatter", mode: "lines", line: { color: "#d9480f", width: 1.5 },
      yaxis: "y", hovertemplate: "|E|² = %{y:.5g}<extra></extra>" });
    const side = typeof mlFieldTrace === "function" ? mlFieldTrace(P) : null; if (side) traces.push(side);
  }
  const shapes = []; const annotations = [];
  if ($("#f-shade").checked) {
    for (const L of P.layers) {
      let color = null;
      if (L.type === "active") color = "rgba(224,49,49,0.18)";
      else if (L.role === "top_dbr" || L.role === "bottom_dbr") continue;
      if (!color) continue;
      const a = xmap(L.z0, P), b = xmap(L.z1, P);
      shapes.push({ type: "rect", xref: "x", yref: "paper", x0: Math.min(a, b), x1: Math.max(a, b), y0: 0, y1: 1, fillcolor: color, line: { width: 0 }, layer: "below" });
    }
  }
  const nv = P.n.filter((v) => Number.isFinite(v)); const nmin = Math.min(...nv), nmax = Math.max(...nv), ns = Math.max(nmax - nmin, 0.05);
  const nRange = [nmin - 0.05 * ns, nmax + 0.06 * ns];
  const xl = `${$("#f-origin").value === "top" ? "Depth from top surface" : "Height above substrate"} (${units === "um" ? "µm" : "nm"})`;
  const normTxt = { bottom: "normalized to substrate", top: "normalized to exit medium", peak: "normalized to peak" }[$("#f-norm").value];
  const layout = {
    font: PLOT_FONT, margin: { l: 70, r: 70, t: 34, b: 56 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff",
    xaxis: { title: { text: xl }, zeroline: false, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5" },
    yaxis: { title: { text: A && show !== "n" ? `|E|² (${normTxt})` : "Refractive index n" }, zeroline: false, showline: true, mirror: !(A && show === "both"), linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5", rangemode: A && show !== "n" ? "tozero" : "normal", range: A && show !== "n" ? undefined : nRange },
    yaxis2: { title: { text: "Refractive index n", font: { color: "#1f5fae" } }, overlaying: "y", side: "right", showgrid: false, showline: true, linecolor: "#444", ticks: "outside", tickfont: { color: "#1f5fae" }, range: nRange },
    // legend between the title and the axes, so it never covers the curves (also in exported figures)
    legend: { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)", borderwidth: 0 }, shapes, annotations,
  };
  renderKpis();                       // before plotting, so the plot gets its final height
  S.fieldShapes = shapes;
  layout.shapes = shapes.concat(selShapes(P)); el._selKey = JSON.stringify(layout.shapes);
  Plotly.react(el, traces, layout, PLOT_CONFIG);
}
// faint blue band on the Field plot over the item open in the layer editor (every repeat of it)
function selShapes(P) {
  const open = typeof ED === "undefined" || !ED.float || ED.open;
  if (!open || !P || !S.design || !S.sel) return [];
  const sel = S.sel, key = sel.join("/"), out = [];
  const band = (a, b) => out.push({ type: "rect", xref: "x", yref: "paper", x0: Math.min(a, b), x1: Math.max(a, b), y0: 0, y1: 1,
    fillcolor: "rgba(28,126,214,0.20)", line: { width: 1, color: "rgba(28,126,214,0.55)" }, layer: "below" });
  if (sel[0] === "top") { band(xmap(P.z[0], P), xmap(0, P)); return out; }
  if (sel[0] === "sub") { band(xmap(P.total_thickness, P), xmap(P.z[P.z.length - 1], P)); return out; }
  // tree path of every layer item, by its depth-first index; the engine tags each calculated layer with
  // that index ("node"), so graded groups and graded layers (several calculated layers per item) map correctly
  const nodePath = [];
  const walk = (items, pre) => items.forEach((it, i) => {
    const q = [...pre, i];
    if (it.kind === "group") walk(it.children, q); else nodePath.push(q.join("/"));
  });
  walk(S.design.stack, ["stack"]);
  let run = null;                                   // merge neighboring selected layers into one band
  P.layers.forEach((L, j) => {
    const pth = nodePath[L.node] ?? "";
    const hit = pth !== "" && (pth === key || pth.startsWith(key + "/"));
    if (hit) run = run ? [run[0], L.z1] : [L.z0, L.z1];
    if ((!hit || j === P.layers.length - 1) && run) { band(xmap(run[0], P), xmap(run[1], P)); run = null; }
  });
  return out;
}
function selHighlight() {
  const el = $("#plot-field"); if (!el || !el.data || !S.profile) return;
  const shapes = (S.fieldShapes || []).concat(selShapes(S.profile));
  const key = JSON.stringify(shapes); if (el._selKey === key) return; el._selKey = key;
  plotQueue(el, () => Plotly.relayout(el, { shapes }));
}
window.selHighlight = selHighlight;
// keep plots fitted to their boxes when the layout around them changes (tabs, KPI rows, window size)
if (window.ResizeObserver) {
  const ro = new ResizeObserver((entries) => entries.forEach((en) => {
    const el = en.target; if (!(el.data && el.offsetParent)) return;
    Plotly.Plots.resize(el);
    // the best legend spot depends on the plot's size (browser zoom, window size): look again once resizing settles
    if (el._autoLegend) {
      clearTimeout(el._legTimer);
      el._legTimer = setTimeout(() => {
        if (!el.offsetParent || !el._fullLayout) return;
        if (el._fullLayout.legend && el._fullLayout.legend.yref === "container" && el._last) {
          Plotly.react(el, el._last.data, JSON.parse(el._last.layout), el._last.config);   // undo the under-plot move, then re-place
        } else placeLegend(el);
      }, 250);
    }
  }));
  ["#plot-field", "#plot-refl", "#plot-sweep", "#plot-mat", "#plot-dbr", "#plot-dbr-pairs", "#plot-ar-gain", "#plot-ar-li", "#plot-ar-spec", "#plot-ap-radial", "#plot-ap-map", "#plot-ap-3d", "#plot-ap-cut", "#plot-ap-vsd"].forEach((sel) => { const el = $(sel); if (el) ro.observe(el); });
}
function kpi(k, v, u = "") { return `<div class="kpi"><div class="k">${k}</div><div class="v">${v}<span class="u">${u}</span></div></div>`; }
function renderKpis() {
  const el = $("#field-summary"); const A = S.analysis;
  if (!A) { el.innerHTML = hasActive() ? "" : '<div class="note">No active layer in the structure — showing the index profile only.</div>'; return; }
  const r = A.results;
  el.innerHTML = [kpi("Lasing wavelength", fmt(r.wavelength, 7), "nm"), kpi("Threshold material gain", fmt(r.threshold_gain, 6), "cm⁻¹"),
    kpi("Threshold modal gain Γg<sub>th</sub>", fmt(r.modal_gain, 5), "cm⁻¹"), kpi("Confinement Γ", fmt(r.confinement, 5)),
    kpi("Gain enhancement Γ<sub>enh</sub>", fmt(r.enhancement, 5)), kpi("α<sub>i</sub> / α<sub>m</sub>", `${fmt(r.alpha_i, 4)} / ${fmt(r.alpha_m, 4)}`, "cm⁻¹"),
    kpi("External efficiency (top / bottom)", `${fmt(r.ext_eff_top, 4)} / ${fmt(r.ext_eff_bottom, 4)}`),
    kpi("Peak |E|² / |E|² at active", `${fmt(r.peak_E2, 5)} / ${fmt(r.E2_active_max, 5)}`)].join("");
}
["#f-show", "#f-origin", "#f-units", "#f-shade"].forEach((s) => $(s).addEventListener("change", plotField));
$("#f-norm").addEventListener("change", busy(() => runAnalysis()));
$("#eta-i").addEventListener("change", busy(() => { readNum("#eta-i", { min: 0, minEx: true, max: 1, label: "Internal efficiency ηᵢ", def: 0.8 }); runAnalysis(); }));

/* ------------------------------------------------------------------ reflectance */
const PART_LABEL = { top_dbr: "Top DBR (from cavity)", bottom_dbr: "Bottom DBR (from cavity)", full_top: "Whole wafer, from top", full_bottom: "Whole wafer, from substrate" };
const PART_COLOR = { top_dbr: "#1f5fae", bottom_dbr: "#d9480f", full_top: "#2b8a3e", full_bottom: "#862e9c" };
function runRefl() {
  if (!S.design) return;
  const parts = $$(".r-part:checked").map((c) => c.value);
  if (!parts.length) { toast("Pick at least one spectrum."); return; }
  const lam0 = S.design.design_wavelength;
  const [lo, hi] = readRange("#r-min", "#r-max", lam0);
  const pts = readNum("#r-pts", { min: 51, max: 20001, int: true, label: "Points", def: 2001 });
  const opts = { lambda_min: lo, lambda_max: hi, points: pts, parts, threshold: stopThr("#r-thr") };
  try { S.refl = call("reflectance", designJSON(), JSON.stringify(opts)); } catch (e) { toast(e.message, true); return; }
  if (typeof msAfterRefl === "function") msAfterRefl();
  plotRefl();
}
function plotRefl() {
  const R = S.refl; if (!R) return; const mode = $("#r-mode").value; const traces = []; const errs = []; const notes = [];
  for (const [p, sp] of Object.entries(R.spectra)) {
    if (sp.error) { errs.push(`${PART_LABEL[p]}: ${sp.error}`); continue; }
    if (sp.note) notes.push(`${PART_LABEL[p]}: ${sp.note}`);
    const base = { x: sp.wavelength, type: "scatter", mode: "lines", name: PART_LABEL[p], line: { color: PART_COLOR[p], width: 1.6 } };
    if (mode === "R" || mode === "both") traces.push({ ...base, y: sp.R, hovertemplate: "R = %{y:.6f}<extra>" + PART_LABEL[p] + "</extra>" });
    if (mode === "T") traces.push({ ...base, y: sp.T, hovertemplate: "T = %{y:.4g}<extra></extra>" });
    if (mode === "logR") traces.push({ ...base, y: sp.R.map((r) => (r == null ? null : Math.max(r, 1e-12))), hovertemplate: "R = %{y:.4g}<extra>" + PART_LABEL[p] + "</extra>" });
    if (mode === "loss") traces.push({ ...base, y: sp.R.map((r) => (r == null ? null : Math.max(1 - r, 1e-12))), hovertemplate: "1−R = %{y:.4g}<extra></extra>" });
    if (mode === "phase" || mode === "both") traces.push({ ...base, y: sp.phase_deg, yaxis: mode === "both" ? "y2" : "y", showlegend: mode !== "both",
      line: { color: PART_COLOR[p], width: 1.2, dash: mode === "both" ? "dot" : "solid" }, hovertemplate: "φ = %{y:.2f}°<extra></extra>" });
  }
  if (typeof msTraces === "function") traces.push(...msTraces(mode));
  const yt = { R: "Reflectance R", logR: "Reflectance R (log scale)", T: "Transmission T", loss: "1 − R", phase: "Phase of r (deg)", both: "Reflectance R" }[mode];
  const layout = {
    font: PLOT_FONT, margin: { l: 70, r: mode === "both" ? 70 : 24, t: 14, b: 56 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: legendOn("#tab-refl"),
    xaxis: { title: { text: "Wavelength (nm)" }, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5", zeroline: false },
    yaxis: { title: { text: yt }, showline: true, mirror: mode !== "both", linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5", zeroline: false,
      type: mode === "loss" || mode === "logR" ? "log" : "linear", range: mode === "R" || mode === "both" ? [0, 1.02] : undefined, exponentformat: "power" },
    yaxis2: { title: { text: "Phase (deg, dotted)" }, overlaying: "y", side: "right", showgrid: false, range: [-180, 180], showline: true, linecolor: "#444", ticks: "outside" },
    // inside the axes, in a corner the curves rarely reach: R (and phase) plots upper left, outside the
    // stopband where the side lobes stay low; 1 − R and T plots lower left
    legend: { x: 0.01, xanchor: "left", y: mode === "loss" || mode === "T" || mode === "logR" ? 0.02 : 0.98, yanchor: mode === "loss" || mode === "T" || mode === "logR" ? "bottom" : "top",
      bgcolor: "rgba(255,255,255,0.88)", bordercolor: "#ced4da", borderwidth: 1, font: { size: 11.5 },
      title: { text: wrapLegend(`${subHTML(S.design.name || "Design")}, λ<sub>design</sub> = ${R.design_wavelength} nm`), font: { size: 11.5 } } },
    shapes: [{ type: "line", x0: R.design_wavelength, x1: R.design_wavelength, yref: "paper", y0: 0, y1: 1, line: { color: "#868e96", width: 1, dash: "dash" } }],
    // spectra that could not be computed: say why right on the plot, not only in the table below
    annotations: errs.map((e, i) => ({ xref: "paper", yref: "paper", x: 0.5, y: 0.5 - i * 0.16, showarrow: false, align: "center", width: 520,
      text: esc(e).replace(/(.{1,80})(\s|$)/g, "$1<br>"), font: { size: 12.5, color: "#b35c00" }, bgcolor: "#fff8e6", bordercolor: "#f0c36d", borderpad: 6 })),
  };
  $("#plot-refl")._autoLegend = true;
  Plotly.react($("#plot-refl"), traces, layout, PLOT_CONFIG);
  const rows = Object.entries(R.spectra).filter(([, sp]) => !sp.error).map(([p, sp]) => `<tr><td><span class="sw" style="display:inline-block;background:${PART_COLOR[p]}"></span> ${PART_LABEL[p]}</td>
    <td class="n">${fmt(sp.at_design.R, 7)}</td><td class="n">${fmt(sp.at_design.phase_deg, 4)}</td><td class="n">${fmt(sp.at_design.T, 4)}</td>
    <td class="n">${fmt(sp.stopband.R_max, 7)}</td><td class="n">${fmt(sp.stopband.lambda_at_max, 6)}</td>${stopCells(sp.stopband)}</tr>`);
  const thr = R.spectra && Object.values(R.spectra).find((s) => s.stopband)?.stopband.threshold;
  $("#refl-table").innerHTML = `<table class="t"><thead><tr><th>Spectrum</th><th class="r">R at λ<sub>design</sub></th><th class="r">phase (°)</th><th class="r">T at λ<sub>design</sub></th><th class="r">R<sub>max</sub></th><th class="r">λ at R<sub>max</sub> (nm)</th><th class="r">stopband, R ≥ ${thr ?? 0.99} (nm)</th><th class="r">width (nm)</th><th class="r">center (nm)</th></tr></thead><tbody>${rows.join("")}</tbody></table>
    <p class="note">The top of a DBR stopband is very flat, so λ at R<sub>max</sub> can sit several nm from the design wavelength when the two mirror materials absorb differently (the standing wave moves from the low-index layers on the short-wavelength side to the high-index layers on the long side). The stopband center is the better measure of where the mirror is centered.</p>
    ${notes.map((e) => `<p class="note">${esc(e)}</p>`).join("")}${errs.map((e) => `<p class="note" style="color:var(--warn)">${esc(e)}</p>`).join("")}`;
  if (typeof msTable === "function") msTable();
}
$("#btn-refl").addEventListener("click", busy(() => runRefl(), "Computing spectra…"));
["#r-min", "#r-max", "#r-pts"].forEach((sel) => $(sel).addEventListener("change", busy(() => runRefl(), "Computing spectra…")));
$("#r-mode").addEventListener("change", plotRefl);
$("#r-thr").addEventListener("change", busy(() => { readNum("#r-thr", { min: 0, minEx: true, max: 0.999999, label: "Stopband threshold", def: 0.99 }); runRefl(); }, "Computing spectra…"));
$("#tab-refl .legend-tog").addEventListener("change", plotRefl);
function stopThr(sel) { const v = parseFloat($(sel).value); return Number.isFinite(v) && v > 0 && v < 1 ? v : 0.99; }
function stopCells(st) {
  if (st.edge_short == null) return `<td class="n" colspan="3">R stays below ${st.threshold}</td>`;
  return `<td class="n">${fmt(st.edge_short, 5)} – ${fmt(st.edge_long, 5)}</td><td class="n">${fmt(st.width_nm, 4)}</td><td class="n">${fmt(st.center, 5)}</td>`;
}
$$(".r-part").forEach((c) => c.addEventListener("change", busy(() => runRefl(), "Computing spectra…")));

/* ------------------------------------------------------------------ results table */
const RES = [
  ["Operating point", [
    ["wavelength", "Lasing wavelength", "nm", "Wavelength at which the structure supports an outgoing-only field with gain"],
    ["threshold_gain", "Threshold material gain g<sub>th</sub>", "cm⁻¹", "Gain applied uniformly to all active layers", "Gth (cm^-1)"],
    ["modal_gain", "Threshold modal gain Γg<sub>th</sub>", "cm⁻¹", "Γ × g<sub>th</sub> (= α<sub>i</sub> + α<sub>m</sub> with the linear conversion)"],
    ["photon_energy", "Photon energy", "eV"], ["lifetime_ps", "Photon lifetime τ<sub>p</sub>", "ps", "stored energy / power lost (absorption + output), with the group index n<sub>g</sub> of each layer"]]],
  ["Round-trip budget (fractions per round trip)", [
    ["rt_gain", "Round-trip gain", "", "2 g<sub>th</sub> L<sub>a</sub> Γ<sub>enh</sub>", "round trip gain"],
    ["rt_loss", "Round-trip internal loss", "", "absorption in all passive layers", "round trip loss"],
    ["rt_transmission", "Round-trip transmission (mirror loss)", "", "power leaving top + bottom", "round trip transmission"],
    ["rt_transmission_top", "   … through top", "", "", "transmission up"], ["rt_transmission_bottom", "   … through bottom", "", "", "transmission down"]]],
  ["Losses per unit length (using the energy-based L below)", [
    ["alpha_i", "Internal loss α<sub>i</sub>", "cm⁻¹", "RT loss / 2L (linear) or −ln(1 − RT loss)/2L (exact)"], ["alpha_m", "Mirror loss α<sub>m</sub>", "cm⁻¹", "(1/2L) ln(1/(R<sub>top</sub>R<sub>bottom</sub>))"],
    ["alpha_m_top", "   … top mirror", "cm⁻¹"], ["alpha_m_bottom", "   … bottom mirror", "cm⁻¹"],
    ["alpha_total", "Total loss α<sub>i</sub> + α<sub>m</sub>", "cm⁻¹", "equals Γg<sub>th</sub> with the linear conversion; with the exact one it is larger by about T/2 of the largest round-trip fraction T (Manual 9.3)"],
    ["R_top", "Effective R<sub>top</sub>", "", "exp(−trans. up) (linear) or 1 − trans. up (exact)"], ["R_bottom", "Effective R<sub>bottom</sub>", "", "exp(−trans. down) (linear) or 1 − trans. down (exact)"]]],
  ["Confinement", [
    ["active_thickness", "Active thickness L<sub>a</sub>", "nm", "sum of active layers", "active thickness (nm)"],
    ["enhancement", "Gain enhancement Γ<sub>enh</sub>", "", "⟨|E|²⟩ over active ÷ local standing-wave mean", "gain enhancement"],
    ["confinement", "Confinement Γ (energy-weighted)", "", "share of the stored energy in the active layers: ∫<sub>a</sub> n n<sub>g</sub>|E|² ÷ ∫<sub>stack</sub> n n<sub>g</sub>|E|² (dispersive, default; wells taken as n<sub>g</sub> = n) or the same with n² (Γ weighting option above); the course-notes Γ = Γ<sub>enh</sub>L<sub>a</sub>/L is further up"],
    ["effective_length", "Energy length L<sub>E</sub> = Γ<sub>enh</sub>L<sub>a</sub>/Γ", "nm", "the length that makes Γ = Γ<sub>enh</sub>L<sub>a</sub>/L exact with the energy-weighted Γ; the per-length losses below use it. Not the Coldren effective cavity length (Mirrors section)"],
    ["@L_cav_between", "Cavity length (between the DBRs)", "nm", "physical thickness of all layers between the Top DBR and Bottom DBR groups"],
    ["@cavity_optical_waves", "Cavity optical thickness", "λ", "Σ n d / λ<sub>las</sub> over the layers between the DBR groups (1 = one-wavelength cavity)"]]],
  ["Mirrors at λ<sub>las</sub>", [
    ["@top.periods", "Top DBR periods", "", "repeats of the Top DBR group"],
    ["@R_top_passive", "Top DBR reflectance (from cavity)", "", "passive mirror, light incident from the cavity layer next to it"],
    ["@top.L_eff_phase", "Top DBR penetration depth", "nm", "computed: ½|dφ/dβ| of the mirror's actual reflection phase, β = 2πn/λ in the cavity layer next to it; valid for any mirror and includes material dispersion (group delay), so it is typically 10–15% longer than the dispersion-free Coldren A7.25 value in the hand-check section below"],
    ["@bottom.periods", "Bottom DBR periods", "", "repeats of the Bottom DBR group"],
    ["@R_bottom_passive", "Bottom DBR reflectance (from cavity)", "", "passive mirror, light incident from the cavity layer next to it"],
    ["@bottom.L_eff_phase", "Bottom DBR penetration depth", "nm", "computed from the reflection phase, as above"],
    ["@phase.L", "Effective cavity length L (Coldren)", "nm", "L<sub>cav</sub> + L<sub>pen,top</sub> + L<sub>pen,bot</sub>, with the computed penetration depths (compare the energy length L<sub>E</sub> above)"]]],
  ["Efficiency", [
    ["internal_efficiency", "Internal efficiency η<sub>i</sub>", "", "input"],
    ["ext_eff", "External differential efficiency", "", "η<sub>i</sub> × RT transmission / RT gain", "external efficiency"],
    ["ext_eff_top", "   … top", "", "", "external efficiency top"], ["ext_eff_bottom", "   … bottom", "", "", "external efficiency bottom"],
    ["slope_top", "Slope efficiency, top", "W/A"], ["slope_bottom", "Slope efficiency, bottom", "W/A"]]],
  ["Standing-wave field", [
    ["peak_E2", "Peak |E|²", "", "normalized as selected on the Field tab", "peak E2"],
    ["E2_active_max", "|E|² at active (max)", "", "", "E2 at active"], ["E2_active_mean", "|E|² at active (mean)", ""],
    ["E2_top", "|E|² in exit medium", "", "", "E2 top"], ["E2_bottom", "|E|² in substrate", "", "", "E2 bottom"],
    ["avg_index_rms", "Average index (|E|²-weighted rms)", "", "Vertical's 'avg core index'"], ["avg_cavity_index", "Average cavity index", "", "thickness-weighted, between DBR groups"]]],
];
function cavityRows(C, showV) {
  const span = showV ? 5 : 4;
  let h = `<tr class="sec course-toggle" title="Click to show or hide"><td colspan="${span}">${S.showCourse ? "▾" : "▸"} Hand-calculation cross-check: penetration-depth model (course notes, Coldren &amp; Corzine App. 7)</td></tr>`;
  if (!S.showCourse) return h + `<tr><td colspan="${span}" class="def">The textbook estimate L = L<sub>cav</sub> + L<sub>eff,1</sub> + L<sub>eff,2</sub>, Γ = Γ<sub>enh</sub>L<sub>a</sub>/L, used to check hand calculations. It differs from the exact values in this table because it replaces the mirrors by penetration depths; the exact values come from the computed field. Click the heading to show it.</td></tr>`;
  if (!C || !C.complete) return h + `<tr><td colspan="${span}" class="def">${esc(C?.note || "Not available.")}</td></tr>`;
  // course-notes model with Coldren A7.25 depths; the depths from the computed mirror phase are the check row
  const K = C.coldren, KV = C.coldren_vertical_enh || {}, P = C.phase || {};
  const row = (label, v, unit, def, vv) => `<tr><td>${label}</td><td class="n">${fmt(v, 6)}</td><td>${unit}</td>${showV ? `<td class="n">${vv === undefined ? "" : fmt(vv, 6)}</td>` : ""}<td class="def">${def}</td></tr>`;
  const half = Math.round(2 * K.chi) / 2;
  h += row("Cavity length L<sub>cav</sub>", C.L_cav, "nm", "physical thickness between the DBRs (active + barriers + SCH)");
  h += row(`Top DBR penetration L<sub>eff,1</sub>`, K.L_eff_top, "nm", "Coldren A7.25 (exact for a quarter-wave stack, delay measured in the mirror's average index n̄ = λ/2Λ); see the mirror table below");
  h += row(`Bottom DBR penetration L<sub>eff,2</sub>`, K.L_eff_bottom, "nm", "Coldren A7.25");
  h += row("Effective cavity length L", K.L, "nm", "L<sub>cav</sub> + L<sub>eff,1</sub> + L<sub>eff,2</sub>");
  h += row("Confinement factor Γ", K.confinement, "", "Γ<sub>enh</sub> L<sub>a</sub> / L (Vertical column: Vertical's Γ<sub>enh</sub> and round-trip values)", KV.confinement);
  h += row("Modal gain Γg<sub>th</sub>", K.modal_gain, "cm⁻¹", K.rt_model === "linear" ? "Γ g<sub>th</sub> = ⟨α<sub>i</sub>⟩ + α<sub>m</sub>" : `Γ g<sub>th</sub>; ⟨α<sub>i</sub>⟩ + α<sub>m</sub> (exact) = ${fmt(K.alpha_total, 6)}`, KV.modal_gain);
  const lin = K.rt_model === "linear", X = K.alt, xn = lin ? "exact" : "linear";
  h += row("Internal loss ⟨α<sub>i</sub>⟩", K.alpha_i, "cm⁻¹", `${lin ? "RT loss / 2L (linear, as Vertical)" : "−ln(1 − RT loss)/2L (exact)"}; ${xn}: ${fmt(X.alpha_i, 6)}`, KV.alpha_i);
  h += row("Mirror loss α<sub>m</sub>", K.alpha_m, "cm⁻¹", `(1/L) ln(1/√(R<sub>up</sub>R<sub>down</sub>))${lin ? " = RT transmission / 2L" : ""}; ${xn}: ${fmt(X.alpha_m, 6)}`, KV.alpha_m);
  h += row("R<sub>up</sub>", K.R_up, "", `${lin ? "exp(−trans. up)" : "1 − trans. up"}; ${xn}: ${fmt(X.R_up, 7)}. Passive top DBR from the cavity: ${fmt(C.R_top_passive, 7)}`, KV.R_up);
  h += row("R<sub>down</sub>", K.R_down, "", `${lin ? "exp(−trans. down)" : "1 − trans. down"}; ${xn}: ${fmt(X.R_down, 7)}. Passive bottom DBR from the cavity: ${fmt(C.R_bottom_passive, 7)}`, KV.R_down);
  h += row("Cavity optical thickness χ", K.chi, "λ", `L n<sub>eff</sub>/λ<sub>0</sub>, n<sub>eff</sub> = average core index. Nearest half-wave multiple: ${half}`, KV.chi);
  if (P.L !== undefined) h += row("L using phase penetration depths", P.L, "nm", `check: ½|dφ/dβ| of the computed mirror reflection with β = 2πn<sub>cav</sub>/λ, measured in the cavity layer next to each mirror (top ${fmt(P.L_eff_top, 5)}, bottom ${fmt(P.L_eff_bottom, 5)} nm); Γ = ${fmt(P.confinement, 5)}. For an ideal quarter-wave mirror next to its high-index layer this equals A7.25 × n̄/n<sub>cav</sub>`);
  h += `<tr class="sec"><td colspan="${span}">DBR penetration depths at λ<sub>las</sub></td></tr>`;
  h += `<tr><td colspan="${span}" style="padding:0 0 6px"><table class="t"><thead><tr><th>Mirror</th><th class="r">periods m</th><th class="r">Λ (nm)</th><th class="r">n<sub>1</sub> / n<sub>2</sub></th><th class="r">r</th><th class="r">m<sub>eff</sub></th><th class="r">κ (cm⁻¹)</th><th class="r">L<sub>eff</sub> A7.25</th><th class="r">tanh(2mr)/2κ</th><th class="r">Λ/4r</th><th class="r">λ/4Δn</th><th class="r">phase ½|dφ/dβ|</th></tr></thead><tbody>${
    [C.top, C.bottom].map((m) => `<tr><td>${subHTML(m.name)}${m.cavity_side_high ? ' <span class="badge">high-index layer next to cavity counted in L<sub>cav</sub></span>' : ""}${m.layers_per_period !== 2 ? ` <span class="badge">${m.layers_per_period} layers/period: n<sub>1</sub>, n<sub>2</sub> = min, max</span>` : ""}</td><td class="n">${m.periods}</td><td class="n">${fmt(m.period_nm, 6)}</td><td class="n">${fmt(m.n_low, 5)} / ${fmt(m.n_high, 5)}</td><td class="n">${fmt(m.r, 5)}</td><td class="n">${fmt(m.m_eff, 5)}</td><td class="n">${fmt(m.kappa_cm, 5)}</td><td class="n"><b>${fmt(m.L_eff, 5)}</b></td><td class="n">${fmt(m.L_eff_tanh, 5)}</td><td class="n">${fmt(m.L_eff_long, 5)}</td><td class="n">${fmt(m.L_eff_lambda, 5)}</td><td class="n">${fmt(m.L_eff_phase, 5)}</td></tr>`).join("")}</tbody></table></td></tr>`;
  return h;
}
function renderResults() {
  const el = $("#results"); const A = S.analysis;
  if (!A) { el.innerHTML = `<p class="note" style="padding-top:12px">${hasActive() ? "Run the analysis (▶ Analyze)." : "No active layer in the structure. Set Layer type = active on the gain layers."}</p>`; return; }
  const r = A.results; const V = r.vertical || {}; const showV = $("#res-vertical").checked;
  let h = `<table class="t res-table"><colgroup><col style="width:${showV ? 24 : 28}%"><col style="width:${showV ? 17 : 20}%"><col style="width:9%">${showV ? '<col style="width:17%">' : ""}<col></colgroup><thead><tr><th>Quantity</th><th class="r">Value</th><th>Unit</th>${showV ? '<th class="r">Vertical convention</th>' : ""}<th>Definition</th></tr></thead><tbody>`;
  for (const [sec, rows] of RES) {
    h += `<tr class="sec"><td colspan="${showV ? 5 : 4}">${sec}</td></tr>`;
    for (const [key, label, unit, def, vkey] of rows) {
      const val = key.startsWith("@") ? key.slice(1).split(".").reduce((o, k) => (o == null ? undefined : o[k]), r.cavity) : r[key];
      if (key.startsWith("@") && val == null) continue;
      h += `<tr><td>${label}</td><td class="n">${fmt(val, 6)}</td><td>${unit || ""}</td>${showV ? `<td class="n">${vkey && V[vkey] !== undefined ? fmt(V[vkey], 6) : ""}</td>` : ""}<td class="def">${def || ""}</td></tr>`;
    }
  }
  h += `<tr class="sec"><td colspan="${showV ? 5 : 4}">Internal loss by region (fraction per round trip)</td></tr>`;
  for (const b of r.loss_breakdown) h += `<tr><td>${subHTML(b.region)}</td><td class="n">${fmt(b.rt_loss, 5)}</td><td></td>${showV ? "<td></td>" : ""}<td class="def">${fmt(b.alpha_cm, 4)} cm⁻¹ of α<sub>i</sub></td></tr>`;
  h += roughnessRows(r, showV ? 5 : 4);
  h += `<tr class="sec"><td colspan="${showV ? 5 : 4}">Transfer matrix at λ<sub>las</sub> (characteristic [E,H] matrix, substrate → top${r.roughness_model ? ", smooth interfaces" : ""})</td></tr>`;
  ["m11", "m12", "m21", "m22"].forEach((m, i) => {
    const c = r.matrix[i], cv = r.matrix_vertical[i];
    h += `<tr><td>${m}</td><td class="n cx">${fmt(c[0], 6)} ${c[1] < 0 ? "−" : "+"} ${fmt(Math.abs(c[1]), 6)}i</td><td></td>${showV ? `<td class="n cx">${fmt(cv[0], 6)} ${cv[1] < 0 ? "−" : "+"} ${fmt(Math.abs(cv[1]), 6)}i</td>` : ""}<td class="def">${i === 0 ? "this program: exp(−iωt), k&gt;0 = loss; Vertical column: Vertical's sign convention" : ""}</td></tr>`;
  });
  h += cavityRows(r.cavity, showV);
  h += `</tbody></table><p class="note">Solved in ${fmt(A.ms, 3)} ms. “Vertical convention” reproduces Vertical's numerical rules (|E|² sampled at the chosen point spacing, Γ<sub>enh</sub> relative to peak|E|²/2, transmission split by |E|² at the boundaries) for cross-checking old results; the Value column is the exact energy balance. See Help &amp; Theory.</p>`;
  el.innerHTML = h;
}
/* ---- interface roughness (design-wide setting, Results tab; off by default) */
function rgFromDesign() {
  const r = (S.design && S.design.roughness) || {};
  $("#rg-on").checked = !!r.enabled;
  if (r.sigma_nm != null) { $("#rg-sigma").value = r.sigma_nm; $("#rg-sigma").dataset.good = String(r.sigma_nm); }
  $("#rg-profile").value = r.profile || "uniform";
  $("#rg-model").value = r.model || "debye_waller";
  for (const id of ["#rg-sigma", "#rg-profile", "#rg-model"]) $(id).disabled = !r.enabled;
}
function rgToDesign() {
  if (!S.design) return;
  const on = $("#rg-on").checked;
  if (!on && !S.design.roughness) { rgFromDesign(); return; }          // never used: keep the file unchanged
  const sigma = readNum("#rg-sigma", { min: 0, max: 100, label: "Roughness σ", unit: "nm", def: 1 });
  S.design.roughness = { enabled: on, model: $("#rg-model").value, sigma_nm: sigma == null ? 1 : sigma, profile: $("#rg-profile").value };
  rgFromDesign(); changed();
}
for (const id of ["#rg-on", "#rg-sigma", "#rg-profile", "#rg-model"]) $(id).addEventListener("change", rgToDesign);
function roughnessRows(r, span) {
  if (!r.roughness_model) return "";
  const R = S.design.roughness || {};
  const mod = r.roughness_model === "nevot_croce" ? "Névot–Croce" : "Debye–Waller";
  let h = `<tr class="sec"><td colspan="${span}">Interface scattering (${mod}, σ = ${fmt(+R.sigma_nm, 3)} nm ${R.profile === "growing" ? "at the top surface, growing" : "uniform"})</td></tr>`;
  h += `<tr><td>Interface scattering α<sub>s</sub></td><td class="n">${fmt(r.alpha_scatter, 5)}</td><td>cm⁻¹</td>${span === 5 ? "<td></td>" : ""}<td class="def">part of ⟨α<sub>i</sub>⟩ (Coldren: internal loss = absorption + scattering); round-trip fraction ${fmt(r.rt_scatter, 5)}${r.roughness_model === "nevot_croce" ? ". Névot–Croce conserves power to second order in σ, so this is near zero (it can be slightly negative); its effect is the weaker mirror reflection, seen in α<sub>m</sub>" : ""}</td></tr>`;
  const top = [...r.scatter_interfaces].sort((a, b) => Math.abs(b.rt_loss) - Math.abs(a.rt_loss)).slice(0, 8);
  for (const it of top) h += `<tr><td>${subHTML(it.above)} / ${subHTML(it.below)}</td><td class="n">${fmt(it.rt_loss, 4)}</td><td></td>${span === 5 ? "<td></td>" : ""}<td class="def">σ = ${fmt(it.sigma_nm, 3)} nm${r.rt_scatter ? `, ${fmt(100 * it.rt_loss / r.rt_scatter, 3)} % of the scattering` : ""}</td></tr>`;
  if (r.scatter_interfaces.length > top.length) h += `<tr><td colspan="${span}" class="def">${r.scatter_interfaces.length - top.length} more rough interfaces; the CSV lists all of them.</td></tr>`;
  return h;
}
$("#res-vertical").addEventListener("change", renderResults);
$("#results").addEventListener("click", (e) => { if (e.target.closest(".course-toggle")) { S.showCourse = !S.showCourse; renderResults(); } });
$("#rt-model").addEventListener("change", busy(() => { runAnalysis(false); persistOpts(); }));
$("#gamma-model").addEventListener("change", busy(() => { runAnalysis(false); persistOpts(); }));
$("#f-sp-p").addEventListener("change", busy(() => { readNum("#f-sp-p", { min: 0.01, max: 1000, label: "Passive sampling", unit: "nm", def: 1 }); runAnalysis(false); persistOpts(); }));
$("#f-sp-a").addEventListener("change", busy(() => { readNum("#f-sp-a", { min: 0.001, max: 100, label: "Active sampling", unit: "nm", def: 0.02 }); runAnalysis(false); persistOpts(); }));
function persistOpts() { try { localStorage.setItem("vcsel-sim-opts-v2", JSON.stringify({ rt: $("#rt-model").value, gm: $("#gamma-model").value, sp: $("#f-sp-p").value, sa: $("#f-sp-a").value })); } catch (_) { /* */ } }
(function restoreOpts() { try { const o = JSON.parse(localStorage.getItem("vcsel-sim-opts-v2") || "null"); if (o) { $("#rt-model").value = o.rt || "exact"; $("#gamma-model").value = o.gm || "dispersive"; $("#f-sp-p").value = o.sp || 1; $("#f-sp-a").value = o.sa || 0.02; } } catch (_) { /* */ } })();

/* ------------------------------------------------------------------ layer table */
function renderLayerTable() {
  try { S.layerRows = call("layer_table", designJSON()).layers; } catch (e) { toast(e.message, true); return; }
  const cols = [["index", "#"], ["path", "Layer"], ["material", "Material"], ["x", "x"], ["type", "Type"], ["thickness_nm", "d (nm)"], ["z_top_nm", "z top (nm)"],
    ["n", "n"], ["k", "k"], ["absorption_cm", "α (cm⁻¹)"], ["optical_thickness_waves", "n·d/λ"], ["bandgap_eV", "E<sub>g</sub> (eV)"], ["doping_cm3", "doping (cm⁻³)"]];
  // quaternaries need y as well as x
  if (S.layerRows.some((r) => S.matByKey[r.material]?.y_label)) cols.splice(4, 0, ["y", "y"]);
  $("#layers-note").innerHTML = `${S.layerRows.length} layers at λ = ${S.design.design_wavelength} nm, top → bottom`;
  $("#layer-table").innerHTML = `<table class="t"><thead><tr>${cols.map(([, l]) => `<th>${l}</th>`).join("")}</tr></thead><tbody>${S.layerRows.map((r) =>
    `<tr>${cols.map(([k]) => (typeof r[k] === "number" ? `<td class="n">${k === "index" ? r[k] : fmt(r[k], 6)}</td>` : `<td>${k === "path" || k === "material" ? subHTML(r[k] ?? "") : esc(r[k] ?? "")}</td>`)).join("")}</tr>`).join("")}</tbody></table>`;
}

/* ------------------------------------------------------------------ materials tab */
function initMaterialsTab() {
  $("#m-mat").innerHTML = matOptions("AlGaAs");
  ["#m-mat", "#m-x", "#m-y", "#m-min", "#m-max", "#m-at"].forEach((s) => $(s).addEventListener("change", plotMaterial));
  plotMaterial();
}
function plotMaterial() {
  const key = $("#m-mat").value; const m = S.matByKey[key];
  renderMatRefs(m);
  $("#m-x-l").style.display = m.x_label ? "" : "none"; $("#m-y-l").style.display = m.y_label ? "" : "none";
  if (m.x_label) $("#m-x-l").firstChild.textContent = m.x_label + " ";
  let r; try { r = call("material_index", key, +$("#m-x").value, +$("#m-y").value, +$("#m-min").value, +$("#m-max").value, 500, S.design?.temperature ?? 23); } catch (e) { toast(e.message, true); return; }
  const tr = [{ x: r.wavelength, y: r.n, name: "n", line: { color: "#1f5fae", width: 2 } }];
  if (r.k.some((v) => v > 1e-9)) tr.push({ x: r.wavelength, y: r.k, name: "k", yaxis: "y2", line: { color: "#d9480f", width: 2, dash: "dot" } });
  const shapes = r.bandgap ? [{ type: "line", x0: 1239.842 / r.bandgap, x1: 1239.842 / r.bandgap, yref: "paper", y0: 0, y1: 1, line: { color: "#868e96", dash: "dash", width: 1 } }] : [];
  const cv = (lbl, v) => { const [sym, ...rest] = lbl.trim().split(/\s+/); return `${sym} = ${fmt(v, 4)}${rest.length ? " " + rest.join(" ") : ""}`; };
  const comp = [m.x_label ? cv(m.x_label, +$("#m-x").value) : "", m.y_label ? cv(m.y_label, +$("#m-y").value) : ""].filter(Boolean).join(", ");
  const title = `${labelHTML(m.label)}${comp ? `,&nbsp; ${comp}` : ""}${r.bandgap ? `;&nbsp;&nbsp;band gap E<sub>g</sub> = ${r.bandgap.toFixed(3)} eV (${(1239.842 / r.bandgap).toFixed(1)} nm, dashed line)` : ""}`;
  const at = parseFloat($("#m-at").value);
  if (Number.isFinite(at) && at > 0) {
    try {
      const q = call("material_index", key, +$("#m-x").value, +$("#m-y").value, at, at, 1, S.design?.temperature ?? 23);
      const n = q.n[0], k = q.k[0];
      $("#m-at-out").innerHTML = `n = <b>${fmt(n, 6)}</b>, k = <b>${fmt(k, 4)}</b>${k > 0 ? `, α = 4πk/λ = <b>${fmt(4 * Math.PI * k / (at * 1e-7), 4)}</b> cm⁻¹` : ""}`;
    } catch (e) { $("#m-at-out").textContent = e.message; }
  } else $("#m-at-out").textContent = "";
  Plotly.react($("#plot-mat"), tr, { font: PLOT_FONT, margin: { l: 64, r: 64, t: 30, b: 50 }, title: { text: title, font: { size: 13 }, x: 0.01, xanchor: "left" },
    xaxis: { title: { text: "Wavelength (nm)" }, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5" },
    yaxis: { title: { text: "n" }, showline: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5" },
    yaxis2: { title: { text: "k" }, overlaying: "y", side: "right", showgrid: false, zeroline: false, showline: true, linecolor: "#444", ticks: "outside" },
    legend: { x: 0.99, xanchor: "right", y: 0.98, yanchor: "top", bgcolor: "rgba(255,255,255,0.85)", bordercolor: "#ced4da", borderwidth: 1 }, shapes }, PLOT_CONFIG);
  $("#plot-mat")._autoLegend = true;
}
// reference and notes for the selected material only
function renderMatRefs(m) {
  $("#mat-refs").innerHTML = `<table class="t"><thead><tr><th>Material</th><th>Family</th><th>Model / reference</th><th>Notes</th></tr></thead><tbody><tr><td><b>${labelHTML(m.label)}</b></td><td>${esc(m.category)}</td><td>${esc(m.reference).replace(/\n/g, "<br>")}</td><td class="def">${esc(m.notes || "")}</td></tr></tbody></table>
  <p class="note">Any layer can instead use a fixed n, k (Index source → Fixed), e.g. to enter a measured value. Indices imported from Vertical .vrt files are fixed at the values stored in the file. The manual lists the references for every material.</p>`;
}


/* ------------------------------------------------------------------ DBR Design tab */
const DBR_DEFAULT = { incident: { material: "AlGaAs", x: 0 }, first: { material: "AlGaAs", x: 0.9 }, second: { material: "AlGaAs", x: 0 }, exit: { material: "AlGaAs", x: 0 } };
function initDbrTab() {
  $$(".dbr-medium").forEach((w) => {
    const k = w.dataset.k, d = DBR_DEFAULT[k];
    w.querySelector(".dbr-mat").innerHTML = matOptions(d.material);
    w.querySelector(".dbr-x").value = d.x;
    w.querySelector(".dbr-mat").addEventListener("change", busy(() => { dbrSyncX(w); runDbr(); }));
    w.querySelector(".dbr-x").addEventListener("change", busy(() => runDbr()));
    w.querySelector(".dbr-y").addEventListener("change", busy(() => runDbr()));
    dbrSyncX(w);
  });
  ["#dbr-lam", "#dbr-pairs", "#dbr-min", "#dbr-max", "#dbr-thr", "#dbr-grade", "#dbr-grade-t"].forEach((sel) => $(sel).addEventListener("change", busy(() => runDbr(), "Designing the DBR…")));
  $("#tab-dbr").addEventListener("change", (e) => { if (e.isTrusted && e.target.closest(".dbr-medium, .dbr-sec, #dbr-lam, #dbr-pairs, #dbr-grade, #dbr-grade-t")) { S.dbrAuto = false; dbrSrc("Edited by hand. <b>From design</b> copies the design's own mirror again."); } }, true);
  $("#btn-dbr-addsec").addEventListener("click", () => { S.dbrAuto = false; dbrSrc("Edited by hand. <b>From design</b> copies the design's own mirror again."); dbrAddSection(); });
  $("#btn-dbr-fromdesign").addEventListener("click", busy(() => { if (dbrFromDesign(true)) runDbr(); }, "Designing the DBR…"));
  $("#dbr-pairs-mode").addEventListener("change", plotDbr);
  $("#dbr-role").addEventListener("change", () => { dbrRoleLabels(); if (S.dbrAuto !== false && dbrFromDesign()) withBusy(() => runDbr()); else renderDbrStructure(); });
  dbrRoleLabels();
  $("#dbr-mode").addEventListener("change", plotDbr);
  $("#tab-dbr .legend-tog").addEventListener("change", plotDbr);
  $("#btn-dbr-swap").addEventListener("click", () => {
    const a = $('.dbr-medium[data-k="first"]'), b = $('.dbr-medium[data-k="second"]');
    for (const c of [".dbr-mat", ".dbr-x", ".dbr-y"]) {
      const va = a.querySelector(c).value; a.querySelector(c).value = b.querySelector(c).value; b.querySelector(c).value = va;
    }
    dbrSyncX(a); dbrSyncX(b); withBusy(() => runDbr());
  });
  $("#btn-dbr-insert").addEventListener("click", () => {
    if (!S.dbr) runDbr();
    if (!S.dbr) return;
    const gs = dbrDesign().stack;                          // oriented as drawn: section 1's 1st layer touches the cavity
    const g = gs.find((x) => !/ section \d+$/.test(x.name)) || gs[0];
    let what = "Inserted", kept = 0;
    // section 1 is built in waves (quarter-wave at the tab's λ0); in the stack, waves count at λdesign, so when the
    // two differ its thicknesses go in as nm at λ0, keeping the mirror centered where it was designed
    const lam0 = +$("#dbr-lam").value, lamD = S.design.design_wavelength;
    if (Math.abs(lam0 - lamD) > 1e-9) for (const L of g.children) if ((L.thickness_unit || "nm") === "waves") {
      let n = +L.n_real || 3;
      if (!(L.index_mode === "fixed" || L.material === "Generic"))
        try { n = call("material_index", L.material, +L.x || 0, +L.y || 0, lam0, lam0, 1, S.design.temperature ?? 23).n[0]; } catch (e) { toast(e.message, true); return; }
      L.thickness = +(L.thickness * lam0 / n).toFixed(4); L.thickness_unit = "nm";
    }
    if (g.role === "none") { if (gs.length > 1) { toast("A stand-alone mirror with several sections cannot be inserted; use Save as design.", true); return; } stackAction("insert", g); }
    else {
      // a mirror with a role goes where that mirror belongs: replace all of its existing sections (top-level groups
      // with that role) with the new ones, else at the end of the stack (bottom DBR) or the start (top DBR)
      const st = S.design.stack;
      const old = st.map((it, i) => (it.kind === "group" && it.role === g.role ? i : -1)).filter((i) => i >= 0);
      kept = dbrInherit(gs, dbrGroups(st, g.role));
      for (const x of gs) if (x.name) x.name = x.name.replace(/\b\d+ pairs\b/, `${x.repeats} pairs`);   // names that state the pair count
      tagIds(gs);
      if (old.length) {
        const keep = st[old.find((i) => !/ section \d+$/.test(st[i].name || "")) ?? old[0]].name;
        if (keep && !/ section \d+$/.test(keep)) g.name = keep.replace(/\b\d+ pairs\b/, `${g.repeats} pairs`);
        const at = old[0]; for (const i of old.slice().reverse()) st.splice(i, 1);
        st.splice(at, 0, ...gs); S.sel = ["stack", at + gs.indexOf(g)];
        what = "Replaced the " + (g.role === "bottom_dbr" ? "bottom" : "top") + " DBR" + (old.length > 1 ? ` (${old.length} sections)` : "") + " with";
      }
      else if (g.role === "bottom_dbr") { st.push(...gs); S.sel = ["stack", st.length - gs.length]; }
      else { st.unshift(...gs); S.sel = ["stack", gs.indexOf(g)]; }
      changed();
    }
    const note = kept === gs.length ? " (the design's own layers, with the pair count from this tab)"
      : (kept ? ` (${kept} unchanged section${kept > 1 ? "s keep" : " keeps"} the design's own layers)` : "")
        + (Math.abs(lam0 - lamD) > 1e-9 && kept < gs.length ? ` (new layers are quarter-wave at their λ0, thicknesses in nm)` : "");
    const more = gs.length > 1 ? ` + ${gs.filter((x) => x !== g).map((x) => x.repeats).join(" + ")} pairs in ${gs.length - 1} more section${gs.length > 2 ? "s" : ""}` : "";
    toast(`${what} ${g.name}: ${g.repeats} pairs${more}${note}. Undo (Ctrl+Z) restores the previous stack.`, false, 7000);
  });
  $("#btn-dbr-csv").addEventListener("click", () => {
    if (!S.dbr) return;
    const D = S.dbr, sp = D.spectrum;
    const dd = dbrDesign(), gr = $("#dbr-grade").value !== "none" ? `, ${$("#dbr-grade-t").value} nm ${$("#dbr-grade").value} grades` : "";
    let t = `# quarter-wave ${dd.name}${gr}\n# ${dbrSpec("first").name} / ${dbrSpec("second").name}, incident ${dbrSpec("incident").name}, exit ${dbrSpec("exit").name}\nwavelength_nm,R,T,phase_deg\n`;
    for (let i = 0; i < sp.wavelength.length; i++) t += `${sp.wavelength[i]},${sp.R[i]},${sp.T[i]},${sp.phase_deg[i]}\n`;
    t += `\npairs,R_at_lambda0\n` + D.R_vs_pairs.map((r, i) => `${i + 1},${r}`).join("\n") + "\n";
    download(`dbr_${$("#dbr-pairs").value}pairs.csv`, t);
  });
}
// The tab builds bare layers (material, composition, thickness). When they replace a mirror that is already in the
// design, each new layer takes the other properties of the old layer with the same material and composition
// (name, layer type, doping, absorption model, real-index-only, fixed index ...), so that the doping and free-carrier
// absorption of the design's mirror are kept. Sections are matched in order (section 1 = old group touching the cavity).
function dbrInherit(gs, oldGroups) {
  const v = dbrView(); const olds = v.up ? oldGroups.slice().reverse() : oldGroups.slice();   // cavity outwards
  const news = v.up ? gs.slice().reverse() : gs.slice();
  const same = (a, b) => (a.material === "Generic" || a.index_mode === "fixed"
    ? (b.material === "Generic" || b.index_mode === "fixed") && Math.abs((+a.n_real || 0) - (+b.n_real || 0)) < 1e-9
    : a.material === b.material && Math.abs((+a.x || 0) - (+b.x || 0)) < 1e-9 && Math.abs((+a.y || 0) - (+b.y || 0)) < 1e-9);
  const leaves = (g) => g.children.filter((c) => c.kind === "layer" && !c.grade);
  const KEEP = ["kind", "material", "x", "y", "thickness", "thickness_unit", "grade", "_id"];
  // λ0 and grading of each new section, cavity outwards, as set in the tab
  const lams = [+$("#dbr-lam").value, ...dbrSecRows().map((r) => +$(".dbr-sl", r).value)];
  const gsig = (gr) => (gr && gr.profile && gr.profile !== "none" && +gr.thickness_nm ? `${gr.profile}:${(+gr.thickness_nm).toFixed(3)}` : "");
  const lamD = S.design.design_wavelength;
  news.forEach((ng, i) => {
    // a section left as it came from the design (same two layers in the same order, same λ0 and grading) keeps the
    // design's own layers, thicknesses and graded layers; only its pair count is taken from the tab
    const og = olds[i], pr = og && dbrPair(og);
    if (pr) {
      const kids = pr.kids;
      if (ng.children.length === 2 && same(ng.children[0], kids[0]) && same(ng.children[1], kids[1])
          && Math.abs(lams[i] - dbrBragg(pr, lamD)) < 1e-6 && gsig(ng.grading) === gsig(pr.grading)) {
        const rep = ng.repeats; for (const k of Object.keys(ng)) delete ng[k];
        Object.assign(ng, stripIds(og)); ng.repeats = rep; ng._kept = true;
        return;
      }
    }
    const pool = [olds[i], ...olds].filter(Boolean);
    let hit = false;
    ng.children.forEach((c, j) => {
      let src = null;
      for (const og of pool) { src = leaves(og).find((L) => same(c, L)); if (src) break; }
      if (!src) return;
      hit = true;
      const cp = stripIds(src);
      for (const k of Object.keys(cp)) if (!KEEP.includes(k)) c[k] = cp[k];
    });
    if (olds[i]) {
      for (const k of ["apertured", "color", "marked"]) if (olds[i][k] !== undefined) ng[k] = olds[i][k];
      if (hit && olds[i].name && i > 0) ng.name = olds[i].name;
    }
  });
  const kept = gs.filter((g) => g._kept).length; gs.forEach((g) => delete g._kept);
  return kept;
}
// Fill the DBR tab from the design: the mirror group for the chosen view (its two layers, pair count), the
// cavity layer next to it and the exit medium, at λdesign. Used until the user edits the tab, and by "From design".
function dbrLeaves(items, out = [], grp = null) {
  for (const it of items) { if (it.kind === "group") dbrLeaves(it.children, out, grp || (it.role === "top_dbr" || it.role === "bottom_dbr" ? it : null)); else out.push({ L: it, g: grp }); }
  return out;
}
function dbrFindGroup(items, role) {
  for (const it of items) if (it.kind === "group") { if (it.role === role) return it; const g = dbrFindGroup(it.children, role); if (g) return g; }
  return null;
}
function dbrSetMedium(k, L) {
  const w = $(`.dbr-medium[data-k="${k}"]`); if (!w || !L) return;
  const fixed = L.index_mode === "fixed" || L.material === "Generic";
  w.querySelector(".dbr-mat").value = fixed ? "Generic" : L.material;
  w.querySelector(".dbr-x").value = fixed ? (L.n_real ?? 3) : (L.x ?? 0);
  w.querySelector(".dbr-y").value = L.y ?? 0;
  dbrSyncX(w);
}
// The two layers and grading of a mirror group, or null if the group is not a simple pair: either two layers
// (with the group's own graded interfaces, if any), or four layers A, grade, B, grade where the two grades are
// graded layers of the same alloy and thickness in nm (as in the published-device templates).
function dbrPair(g) {
  const ch = g.children;
  if (ch.some((c) => c.kind === "group")) return null;
  if (ch.length === 2) return { kids: ch, grading: isGraded(g) ? g.grading : null };
  if (ch.length === 4) {
    const [a, ga, b, gb] = ch, same = ch.every((c) => c.material === a.material);
    const nm = (L) => (L.thickness_unit || "nm") === "nm";
    if (same && !a.grade && !b.grade && ga.grade && gb.grade && nm(ga) && nm(gb) && Math.abs(ga.thickness - gb.thickness) < 1e-6
        && ga.grade.profile === gb.grade.profile && ["linear", "biparabolic"].includes(ga.grade.profile || "linear"))
      return { kids: [a, b], grading: { profile: ga.grade.profile || "linear", thickness_nm: +ga.thickness, steps: ga.grade.steps, layers: true } };
  }
  return null;
}
function dbrGroups(items, role, out = []) {
  for (const it of items) if (it.kind === "group") { if (it.role === role) out.push(it); else dbrGroups(it.children, role, out); }
  return out;
}
function dbrSrc(html) { const e = $("#dbr-src"); if (e) e.innerHTML = html; }
// Bragg wavelength of one period (2 Σ n d at that wavelength, iterated for dispersion); graded layers count with
// the mean index of the two layers they join
function dbrBragg(pr, lamD) {
  const T = S.design?.temperature ?? 23;
  const nOf = (L, lam) => {
    if (L.index_mode === "fixed" || L.material === "Generic") return +L.n_real || 3;
    try { return call("material_index", L.material, +L.x || 0, +L.y || 0, lam, lam, 1, T).n[0]; } catch (_) { return NaN; }
  };
  const [a, b] = pr.kids; let lam = lamD;
  for (let it = 0; it < 3; it++) {
    const na = nOf(a, lam), nb = nOf(b, lam);
    const d = (L, n) => ((L.thickness_unit || "nm") === "waves" ? (+L.thickness * lamD) / nOf(L, lamD) : +L.thickness) * n;
    let opt = d(a, na) + d(b, nb);
    if (pr.grading && pr.grading.layers) opt += 2 * pr.grading.thickness_nm * (na + nb) / 2;
    const next = 2 * opt; if (!Number.isFinite(next)) return lamD; lam = next;
  }
  return Math.abs(lam - lamD) < 0.5 ? lamD : +lam.toFixed(1);
}
function dbrFromDesign(explicit = false) {
  if (!S.design) return false;
  const v = dbrView(); const role = v.up ? "top_dbr" : "bottom_dbr", side = v.up ? "top" : "bottom";
  // the mirror's sections in order from the cavity outwards (a top DBR's last group touches the cavity)
  const all = dbrGroups(S.design.stack, role); if (v.up) all.reverse();
  const prs = all.map(dbrPair);
  const bad = all.find((g, i) => !prs[i]);
  if (!all.length || bad) {
    const why = !all.length ? `The design has no group with role ${v.up ? "Top" : "Bottom"} DBR`
      : `The design's ${subHTML(bad.name || side + " DBR")} is not a two-layer pair (${bad.children.length} items)`;
    if (explicit) toast(`${why}, so there is nothing to copy (mark the mirror group's role as ${v.up ? "Top" : "Bottom"} DBR).`, true);
    dbrSrc(`${why}, so the settings below are <b>not</b> taken from this design.`);
    return false;
  }
  const g = all[0], pr = prs[0];
  const leaves = dbrLeaves(S.design.stack);
  const idx = leaves.map((x, i) => (x.g === g ? i : -1)).filter((i) => i >= 0);
  // 1st layer = the one that touches the cavity: the top child of a bottom DBR, the bottom child of a top DBR
  const orient = (p) => (v.up ? [p.kids[1], p.kids[0]] : [p.kids[0], p.kids[1]]);
  const [first, second] = orient(pr);
  const cav = v.up ? leaves[idx[idx.length - 1] + 1]?.L : leaves[idx[0] - 1]?.L;
  const inc = v.cavity ? cav : (v.up ? S.design.substrate : S.design.top);
  const ext = v.up ? S.design.top : S.design.substrate;
  dbrSetMedium("first", first); dbrSetMedium("second", second); dbrSetMedium("incident", inc || first); dbrSetMedium("exit", ext);
  const lam = S.design.design_wavelength;
  $("#dbr-lam").value = dbrBragg(pr, lam); $("#dbr-lam").dataset.good = $("#dbr-lam").value;
  $("#dbr-pairs").value = Math.min(Math.max(1, g.repeats | 0), DBR_MAX_PAIRS); $("#dbr-pairs").dataset.good = $("#dbr-pairs").value;
  $("#dbr-min").value = Math.round(lam * 0.8); $("#dbr-max").value = Math.round(lam * 1.2);
  $("#dbr-min").dataset.good = $("#dbr-min").value; $("#dbr-max").dataset.good = $("#dbr-max").value;
  $("#dbr-grade").value = pr.grading ? pr.grading.profile : "none";
  if (pr.grading) $("#dbr-grade-t").value = fmt(+pr.grading.thickness_nm, 4);
  $("#dbr-grade-t").disabled = !pr.grading;
  dbrSecRows().forEach((r) => r.remove());
  all.slice(1).forEach((gk, i) => {
    const [a, b] = orient(prs[i + 1]);
    const gi = prs[i + 1].grading, same = JSON.stringify(gi && [gi.profile, +gi.thickness_nm]) === JSON.stringify(pr.grading && [pr.grading.profile, +pr.grading.thickness_nm]);
    dbrAddSection({ first: a, second: b, pairs: Math.min(Math.max(1, gk.repeats | 0), DBR_MAX_PAIRS), lambda0: dbrBragg(prs[i + 1], lam),
      grading: same ? "same" : gi ? { profile: gi.profile, thickness_nm: +gi.thickness_nm } : null }, false);
  });
  const gname = (x) => x.name || side + " DBR";
  const gtxt = pr.grading ? `${fmt(+pr.grading.thickness_nm, 4)} nm ${pr.grading.profile === "biparabolic" ? "bi-parabolic" : "linear"} grades` : "";
  const det = [new RegExp(`\\b${g.repeats} pairs`).test(gname(g)) ? "" : `${g.repeats} pairs`,
    pr.grading && new RegExp(`\\b${fmt(+pr.grading.thickness_nm, 4)} nm`).test(gname(g)) ? "" : gtxt].filter(Boolean).join(", ");
  let msg = all.length > 1
    ? `Taken from the design's ${side} DBR, ${all.length} sections from the cavity outwards: ${all.map((x) => `<b>${subHTML(gname(x))}</b>`).join(", ")}${gtxt ? ` (section 1: ${gtxt})` : ""}.`
    : `Taken from the design's <b>${subHTML(gname(g))}</b>${det ? ` (${det})` : ""}.`;
  if (prs.some((p) => p.grading && p.grading.layers))
    msg += ` Its grades are graded layers with their own thicknesses; here they are drawn as interface grades with the Bragg period kept, so R is a close approximation.`;
  dbrSrc(msg);
  S.dbrAuto = true;
  return true;
}
function dbrRoleLabels() {
  const v = dbrView();
  const lbl = (k, t, tip) => { const b = $(`.dbr-medium[data-k="${k}"] .dbr-lbl`); b.textContent = t; b.title = tip; };
  lbl("incident", v.cavity ? "Cavity side" : "Incident", v.cavity ? "The cavity layer next to the mirror; light arrives from here" : "Medium the light arrives from");
  lbl("first", "1st layer", v.cavity ? "The mirror layer that touches the cavity" : "The mirror layer that touches the incident medium");
  lbl("exit", v.cavity ? (v.up ? "Exit (top)" : "Exit (substrate)") : "Exit", v.up ? "Medium above the mirror" : "Medium below the mirror");
  // a stand-alone mirror is an optical element of its own (filter, coating), not part of the VCSEL stack
  const ins = $("#btn-dbr-insert"); ins.disabled = !v.cavity;
  ins.title = v.cavity ? "Replaces the stack's existing " + (v.up ? "top" : "bottom") + " DBR group (or goes just " + (v.up ? "below the exit medium" : "above the substrate")
    + " if there is none), with the 1st layer next to the cavity. Undo restores the old stack."
    : "Stand-alone mirrors are not inserted into the VCSEL; choose Top DBR or Bottom DBR to insert. Save as design keeps a stand-alone mirror as its own file.";
}
function dbrSyncX(w) {
  const m = S.matByKey[w.querySelector(".dbr-mat").value]; const x = w.querySelector(".dbr-x");
  const generic = m && m.key === "Generic";
  x.style.display = m && (m.x_label || generic) ? "" : "none";
  x.title = generic ? "refractive index n" : (m && m.x_label) || "";
  x.placeholder = generic ? "n" : "x";
  const xl = w.querySelector(".dbr-xl");
  xl.style.display = x.style.display;
  xl.textContent = generic ? "n =" : `${((m && m.x_label) || "x").trim().split(/\s/)[0]} =`;
  xl.title = x.title;
  const y = w.querySelector(".dbr-y"), yl = w.querySelector(".dbr-yl");
  const hasY = !!(m && m.y_label);
  y.style.display = yl.style.display = hasY ? "" : "none";
  if (hasY) { yl.textContent = `${m.y_label.trim().split(/\s/)[0]} =`; y.title = yl.title = m.y_label; }
  if (generic && +x.value < 1) x.value = 3.0;
}
function dbrSpec(k) {
  const w = $(`.dbr-medium[data-k="${k}"]`); const mat = w.querySelector(".dbr-mat").value; const v = +w.querySelector(".dbr-x").value || 0;
  const m = S.matByKey[mat]; const yv = m && m.y_label ? (+w.querySelector(".dbr-y").value || 0) : 0;
  if (mat === "Generic") return { material: mat, index_mode: "fixed", n_real: v || 3, name: `n=${v}` };
  const lbl = matFormula(mat, v, yv) || (m && m.label) || mat;
  return { material: mat, x: v, y: yv, name: lbl };
}
// Further mirror sections (2, 3, ...), each a row with its own two layers, pairs and λ0. Section 1 is the main
// set of inputs above; section 2 follows it, away from the incident medium, and so on.
const MED_HTML = (k, lbl) => `<span class="dbr-medium" data-k="${k}"><b>${lbl}</b> <select class="dbr-mat"></select> <span class="dbr-xl">x =</span><input type="number" class="dbr-x" step="0.01"><span class="dbr-yl">y =</span><input type="number" class="dbr-y" step="0.01" value="0"></span>`;
function dbrSecRows() { return $$("#dbr-sections .dbr-sec"); }
function dbrAddSection(sec, run = true) {
  const host = $("#dbr-sections"); const n = dbrSecRows().length + 2;
  const id = "s" + Date.now().toString(36) + Math.random().toString(36).slice(2, 6);
  const row = document.createElement("div"); row.className = "plot-opts dbr-sec"; row.dataset.id = id;
  row.innerHTML = `<b class="dbr-secn">Section ${n}</b> ${MED_HTML(id + "a", "1st")} ${MED_HTML(id + "b", "2nd")}
    <label>Pairs <input type="number" class="dbr-sp" min="1" max="500" step="1" style="width:56px"></label>
    <label><span>λ<sub>0</sub></span> <input type="number" class="dbr-sl" step="0.1" style="width:76px"> nm</label>
    <label title="Graded interfaces in this section (same alloy on both layers), with its Bragg period kept">Grading <select class="dbr-sg"><option value="same">as section 1</option><option value="none">abrupt</option><option value="linear">linear</option><option value="biparabolic">bi-parabolic</option></select></label>
    <label class="dbr-sgt-w" hidden><input type="number" class="dbr-sgt" min="0" step="1" style="width:56px"> nm</label>
    <button class="icon dbr-secx" title="Remove this section">✕</button>`;
  host.appendChild(row);
  const lam = +$("#dbr-lam").value || S.design?.design_wavelength || 980;
  const src = sec || { first: dbrSpec("first"), second: dbrSpec("second"), pairs: 10, lambda0: +(lam * 1.06).toFixed(1) };
  [["a", src.first], ["b", src.second]].forEach(([s2, L]) => {
    const w = $(`.dbr-medium[data-k="${id + s2}"]`, row);
    w.querySelector(".dbr-mat").innerHTML = matOptions(L.material);
    dbrSetMedium(id + s2, L);
    w.querySelector(".dbr-mat").addEventListener("change", busy(() => { dbrSyncX(w); runDbr(); }));
    w.querySelector(".dbr-x").addEventListener("change", busy(() => runDbr()));
    w.querySelector(".dbr-y").addEventListener("change", busy(() => runDbr()));
  });
  $(".dbr-sp", row).value = src.pairs; $(".dbr-sl", row).value = src.lambda0;
  const gr = src.grading;                                    // undefined / "same": as section 1; null: abrupt
  $(".dbr-sg", row).value = gr === undefined || gr === "same" ? "same" : gr ? gr.profile : "none";
  $(".dbr-sgt", row).value = gr && gr !== "same" ? fmt(+gr.thickness_nm, 4) : ($("#dbr-grade-t").value || 20);
  const syncG = () => { $(".dbr-sgt-w", row).hidden = !["linear", "biparabolic"].includes($(".dbr-sg", row).value); };
  syncG();
  $(".dbr-sg", row).addEventListener("change", busy(() => { syncG(); runDbr(); })); $(".dbr-sgt", row).addEventListener("change", busy(() => runDbr()));
  $(".dbr-sp", row).addEventListener("change", busy(() => runDbr())); $(".dbr-sl", row).addEventListener("change", busy(() => runDbr()));
  $(".dbr-secx", row).addEventListener("click", busy(() => { row.remove(); dbrSecRows().forEach((r, i) => { $(".dbr-secn", r).textContent = `Section ${i + 2}`; }); S.dbrAuto = false; runDbr(); }));
  if (run) withBusy(() => runDbr(), "Designing the DBR…");
}
function dbrSections() {
  return dbrSecRows().map((r, i) => {
    const id = r.dataset.id;
    const pairs = readNum($(".dbr-sp", r), { min: 1, max: DBR_MAX_PAIRS, int: true, label: `Section ${i + 2} pairs`, def: 10 });
    const lambda0 = readNum($(".dbr-sl", r), { min: 100, max: 20000, label: `Section ${i + 2} λ₀`, unit: "nm", def: +$("#dbr-lam").value });
    const gv = $(".dbr-sg", r).value;
    const grading = gv === "same" ? "same" : gv === "none" ? null
      : { profile: gv, thickness_nm: readNum($(".dbr-sgt", r), { min: 0, max: 200, label: `Section ${i + 2} grading thickness`, unit: "nm", def: 20 }), steps: 10, keep_period: true };
    return { first: dbrSpec(id + "a"), second: dbrSpec(id + "b"), pairs, lambda0, grading };
  });
}
const DBR_MAX_PAIRS = 500;
function runDbr() {
  if (!$("#dbr-lam").value && !$("#dbr-lam").dataset.good) $("#dbr-lam").value = S.design.design_wavelength;
  const lam = readNum("#dbr-lam", { min: 100, max: 20000, label: "DBR λ₀", unit: "nm", def: S.design.design_wavelength });
  const pairs = readNum("#dbr-pairs", { min: 1, max: DBR_MAX_PAIRS, int: true, label: "Pairs", def: 20 });
  if (!$("#dbr-min").value && !$("#dbr-min").dataset.good) $("#dbr-min").value = Math.round(lam * 0.8);
  if (!$("#dbr-max").value && !$("#dbr-max").dataset.good) $("#dbr-max").value = Math.round(lam * 1.2);
  const [lo, hi] = readRange("#dbr-min", "#dbr-max", lam);
  readNum("#dbr-grade-t", { min: 0, max: 200, label: "Grading thickness", unit: "nm", def: 20 });
  const o = { lambda0: lam, pairs, first: dbrSpec("first"), second: dbrSpec("second"), incident: dbrSpec("incident"), exit: dbrSpec("exit"),
    lambda_min: lo, lambda_max: hi, points: 2001, temperature: S.design?.temperature ?? 23, threshold: stopThr("#dbr-thr"), sections: dbrSections() };
  $("#dbr-grade-t").disabled = $("#dbr-grade").value === "none";
  if ($("#dbr-grade").value !== "none") o.grading = { profile: $("#dbr-grade").value, thickness_nm: Math.max(0, +$("#dbr-grade-t").value || 0), steps: 10, keep_period: true };
  try { S.dbr = call("dbr_design", JSON.stringify(o)); } catch (e) { S.dbr = null; toast(e.message, true); return; }
  if (S.dbr.graded_note) toast(S.dbr.graded_note, true, 6000);
  plotDbr();
}
function dbrDesc(withPairs = true) {
  const nm = (k) => { const s = dbrSpec(k); return s.material === "Generic" ? s.name : subFormula(s.name); };
  const gr = S.dbr && $("#dbr-grade").value !== "none" ? `, ${$("#dbr-grade-t").value} nm ${$("#dbr-grade").value === "biparabolic" ? "bi-parabolic" : "linear"} grades` : "";
  const secs = dbrSecRows().map((r) => {
    const gv = $(".dbr-sg", r).value;
    const g = gv === "same" ? "" : gv === "none" ? ", abrupt" : `, ${$(".dbr-sgt", r).value} nm ${gv === "biparabolic" ? "bi-parabolic" : "linear"}`;
    return `${$(".dbr-sp", r).value} at ${$(".dbr-sl", r).value} nm${g}`;
  });
  const more = secs.length ? `<br>+ sections: ${secs.join(", ")}` : "";
  return wrapLegend(`${withPairs ? $("#dbr-pairs").value + "-pair " : ""}${nm("first")}/${nm("second")} DBR${gr}, λ<sub>0</sub> = ${$("#dbr-lam").value} nm${more}<br>from ${nm("incident")}, exit ${nm("exit")}`);
}
function legendOn(tab) { const c = $(`${tab} .legend-tog`); return !c || c.checked; }
function insideLegend(where = "top") {
  return { x: 0.99, xanchor: "right", y: where === "top" ? 0.98 : 0.03, yanchor: where === "top" ? "top" : "bottom",
    bgcolor: "rgba(255,255,255,0.88)", bordercolor: "#ced4da", borderwidth: 1, font: { size: 11.5 } };
}
function plotDbr() {
  const D = S.dbr; if (!D) return;
  const mode = $("#dbr-mode").value; const sp = D.spectrum; const lam0 = +$("#dbr-lam").value;
  const y = mode === "R" ? sp.R : mode === "phase" ? sp.phase_deg : sp.R.map((r) => (r == null ? null : Math.max(1 - r, 1e-12)));
  const yt = { R: "Reflectance R", phase: "Phase of r (deg)", loss: "1 − R" }[mode];
  const desc = dbrDesc();
  $("#plot-dbr")._autoLegend = true; $("#plot-dbr-pairs")._autoLegend = true;
  const blank = sp.R.some((r) => r == null);
  $("#dbr-blank-note").textContent = blank ? `The spectrum is left blank below ${Math.round(Math.max(...sp.wavelength.filter((_, i) => sp.R[i] == null)))} nm, where the incident medium absorbs strongly and reflectance seen from inside it is not defined.` : "";
  Plotly.react($("#plot-dbr"), [{ x: sp.wavelength, y, type: "scatter", mode: "lines", name: desc, line: { color: "#1f5fae", width: 1.8 }, hovertemplate: "%{x:.2f} nm<br>%{y:.6g}<extra></extra>" }], {
    font: PLOT_FONT, margin: { l: 70, r: 24, t: 14, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: legendOn("#tab-dbr"),
    legend: insideLegend(mode === "loss" ? "bottom" : "top"),
    xaxis: { title: { text: "Wavelength (nm)" }, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5", zeroline: false },
    yaxis: { title: { text: yt }, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5", zeroline: false, type: mode === "loss" ? "log" : "linear", range: mode === "R" ? [0, 1.02] : undefined, exponentformat: "power" },
    shapes: [{ type: "line", x0: lam0, x1: lam0, yref: "paper", y0: 0, y1: 1, line: { color: "#868e96", width: 1, dash: "dash" } }],
  }, PLOT_CONFIG);
  const P = D.penetration || {}; const multi = (D.sections || []).length > 0;
  const na = "n/a (several sections)";
  $("#dbr-kpis").innerHTML = [
    kpi(`R at λ<sub>0</sub> (TMM${D.graded ? ", graded" : ""} / analytic${D.graded ? ", abrupt" : ""})`, `${fmt(D.at_design.R, 7)} / ${multi ? "n/a" : fmt(D.R_analytic, 7)}`),
    kpi("1 − R at λ<sub>0</sub>", fmt(1 - D.at_design.R, 4)),
    kpi(`Stopband R ≥ ${D.stopband.threshold} / infinite stack`, `${D.stopband.edge_short == null ? "none" : fmt(D.stopband.width_nm, 4)} / ${multi ? "n/a" : fmt(D.stopband_analytic, 4)}`, "nm"),
    kpi("n<sub>1</sub> / n<sub>2</sub> at λ<sub>0</sub>", `${fmt(D.n_first, 5)} / ${fmt(D.n_second, 5)}`),
    kpi(`d<sub>1</sub> / d<sub>2</sub> (λ/4${multi ? ", section 1" : ""})`, `${fmt(D.d_first, 5)} / ${fmt(D.d_second, 5)}`, "nm"),
    kpi("Period Λ / total", `${fmt(D.period, 5)} nm / ${fmt(D.total_thickness / 1000, 4)}`, "µm"),
    ...(multi ? [kpi("Penetration depth and r, m<sub>eff</sub>, κ", na)] : [
    kpi(`Penetration L<sub>eff</sub> (A7.25${D.graded ? ", abrupt" : ""})`, fmt(P.L_eff, 5), "nm"),
    kpi("tanh(2mr)/2κ · Λ/4r", `${fmt(P.L_eff_tanh, 5)} · ${fmt(P.L_eff_long, 5)}`, "nm"),
    kpi("r · m<sub>eff</sub> · κ", `${fmt(P.r, 4)} · ${fmt(P.m_eff, 4)} · ${fmt(P.kappa_cm, 4)}`, "κ in cm⁻¹")]),
  ].join("");
  const need = Object.entries(D.pairs_needed);
  $("#dbr-table").innerHTML = `<table class="t"><thead><tr><th>Target R at λ<sub>0</sub></th><th class="r">pairs needed</th></tr></thead><tbody>${
    need.map(([t, k]) => `<tr><td>${t}</td><td class="n">${k == null ? `more than ${D.R_vs_pairs.length}` : k}</td></tr>`).join("")}</tbody></table>`;
  const ks = D.R_vs_pairs.map((_, i) => i + 1);
  const pm = $("#dbr-pairs-mode").value, lossP = pm === "loss";
  Plotly.react($("#plot-dbr-pairs"), [{ x: ks, y: lossP ? D.R_vs_pairs.map((r) => Math.max(1 - r, 1e-12)) : D.R_vs_pairs, type: "scatter", mode: "lines+markers", marker: { size: 4 }, line: { color: "#d9480f", width: 1.5 },
    name: dbrDesc(false),
    hovertemplate: lossP ? "%{x} pairs: 1−R = %{y:.3g}<extra></extra>" : "%{x} pairs: R = %{y:.6f}<extra></extra>" }], {
    font: PLOT_FONT, margin: { l: 64, r: 16, t: 28, b: 46 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff",
    title: { text: `${lossP ? "1 − R" : "R"} at λ<sub>0</sub> versus number of pairs${multi ? " in section 1 (other sections fixed)" : ""}`, font: { size: 12 }, x: 0.01, xanchor: "left" },
    showlegend: legendOn("#tab-dbr"), legend: insideLegend(lossP ? "top" : "bottom"),
    xaxis: { title: { text: "pairs" }, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5" },
    yaxis: lossP ? { type: "log", title: { text: "1 − R" }, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5", exponentformat: "power" }
      : { type: "linear", title: { text: "R" }, range: [0, 1.02], showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5" },
    shapes: [{ type: "line", x0: +$("#dbr-pairs").value, x1: +$("#dbr-pairs").value, yref: "paper", y0: 0, y1: 1, line: { color: "#868e96", width: 1, dash: "dash" } }],
    // the curve runs to twice the chosen pairs (at least 40) so the approach to R = 1 is visible
    annotations: [{ x: +$("#dbr-pairs").value, y: lossP ? 0.02 : 0.5, xref: "x", yref: "paper", text: `${$("#dbr-pairs").value} pairs (chosen)`,
      showarrow: false, xanchor: "left", xshift: 4, font: { size: 11, color: "#495057" }, bgcolor: "rgba(255,255,255,0.8)" }],
  }, PLOT_CONFIG);
  renderDbrStructure();
}

/* ------------------------------------------------------------------ tabs, menus, files */
$$("#tabs button").forEach((b) => b.addEventListener("click", () => {
  $$("#tabs button").forEach((x) => x.classList.toggle("active", x === b));
  $$(".tab").forEach((t) => t.classList.toggle("active", t.id === "tab-" + b.dataset.tab));
  const tab = b.dataset.tab;
  document.body.classList.toggle("vx-mode", tab === "vecsel");      // the left column edits the VECSEL chip there
  if (tab === "refl" && !S.refl) withBusy(() => runRefl(), "Computing spectra…");
  if (tab === "dbr" && !S.dbr) withBusy(() => runDbr(), "Designing the DBR…");
  if (tab === "layers") renderLayerTable();
  if (tab === "sweep") swRefresh();
  if (tab === "aperture" && typeof apRun === "function" && !AP.res) withBusy(() => apRun(), "Solving the aperture…");
  if (tab === "about") $("#about").innerHTML = window.ABOUT_HTML || "";
  window.dispatchEvent(new Event("resize"));
}));
// Submenus open on hover and close only after the pointer has been away for a moment, so a diagonal
// move from "Templates" to its list (crossing other items or the gap) does not close it.
const HOVER_MENUS = window.matchMedia("(hover: hover) and (min-width: 641px)");
$$(".submenu").forEach((sm) => {
  let t = null;
  sm.addEventListener("mouseenter", () => {
    if (!HOVER_MENUS.matches) return;
    clearTimeout(t);
    $$(".submenu.open").forEach((x) => { if (x !== sm) x.classList.remove("open"); });
    sm.classList.add("open");
  });
  sm.addEventListener("mouseleave", () => {
    if (!HOVER_MENUS.matches) return;
    clearTimeout(t); t = setTimeout(() => sm.classList.remove("open"), 450);
  });
});
document.addEventListener("click", (e) => {
  const sb = e.target.closest(".submenu-btn");
  if (sb) { const sm = sb.parentElement; if (HOVER_MENUS.matches) sm.classList.add("open"); else sm.classList.toggle("open"); return; }
  if (!e.target.closest(".submenu") || e.target.closest("[data-act]")) $$(".submenu.open").forEach((x) => x.classList.toggle("open", false));
  const m = e.target.closest("[data-menu]");
  $$(".menu-list").forEach((l) => { if (!m || l.id !== "menu-" + m.dataset.menu) l.classList.remove("open"); });
  if (m) $("#menu-" + m.dataset.menu).classList.toggle("open");
});
document.addEventListener("click", (e) => {
  const b = e.target.closest("[data-act]"); if (!b || b.closest(".stack-tools")) return;
  const act = b.dataset.act;
  if (act === "new-blank") setDesign({ name: "New design", design_wavelength: 980, top: newLayer({ name: "Air", material: "Air", thickness: 0, thickness_unit: "nm", layer_type: "other" }),
    substrate: newLayer({ name: "GaAs substrate", thickness: 0, thickness_unit: "nm", layer_type: "n-type" }), stack: [newLayer({ thickness: 0.5 })], notes: "" });
  else if (act.startsWith("tpl-")) loadTemplate(act.slice(4));
  else if (act.startsWith("vxtpl-")) { document.querySelector('#tabs button[data-tab="vecsel"]').click(); vxStart(act.slice(6)); }
  else if (act === "open") $("#file-input").click();
  else if (act === "save") download(`${slug()}.vcsel.json`, JSON.stringify(stripIds(S.design), null, 1), "application/json");
  else if (act === "save-vrt") {
    try {
      const r = call("export_vrt", designJSON(), S.analysis?.results?.threshold_gain ?? 0);
      const bin = atob(r.b64); const bytes = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
      download(`${slug()}.vrt`, bytes, "application/octet-stream");
      toast("Saved for the old Vertical: all layers use fixed n, k at the design wavelength", false, 6000);
    } catch (err) { toast("Could not write the .vrt: " + err.message, true, 6000); }
  }
  else if (act.startsWith("csv-")) exportCSV(act.slice(4));
});
$("#file-input").addEventListener("change", async (e) => {
  const f = e.target.files[0]; if (!f) return; e.target.value = "";
  try {
    if (f.name.toLowerCase().endsWith(".vrt")) {
      const buf = new Uint8Array(await f.arrayBuffer());
      const pyb = S.py.toPy(Array.from(buf));
      const r = JSON.parse(S.api.import_vrt_bytes(pyb, f.name)); pyb.destroy();
      if (!r.ok) throw new Error(String(r.error).replace(/^ValueError: /, ""));   // plain message for input problems
      setDesign(r.design);
      const tp = r.design.top; const fake = /air/i.test(tp.name) && tp.material !== "Air";
      toast(fake ? `Imported ${f.name}. Note: Vertical stored its top "${tp.name}" as n = ${fmt(tp.n_real, 4)} − ${fmt(tp.n_imag, 4)}i, not real air (kept so results match Vertical; set the exit medium to Air for physical results).`
        : `Imported ${f.name} from Vertical`, false, fake ? 12000 : undefined);
    } else {
      const d = JSON.parse(await f.text());
      if (!d.stack || !d.top || !d.substrate) throw new Error("Not a VCSEL design file");
      setDesign(d); toast(`Opened ${f.name}`);
    }
  } catch (err) { toast("Could not open file: " + err.message, true, 6000); }
});
function noActive() {
  const walk = (items) => items.some((it) => (it.kind === "group" ? walk(it.children) : it.layer_type === "active"));
  return !(S.design && walk(S.design.stack));
}
function exportCSV(kind) {
  try {
    if (kind === "field") {
      const A = S.analysis;
      if (!A) throw new Error(noActive() ? "No |E|² field: the design has no active layer, so there is no lasing mode. File ▸ Export CSV ▸ Index profile gives the index profile." : "Run the analysis first");
      const f = A.field; let t = `# ${S.design.name}\n# lasing wavelength ${A.results.wavelength} nm, |E|^2 normalized to ${A.results.normalization}\n# z measured from the top surface (nm)\nz_nm,E2,n\n`;
      for (let i = 0; i < f.z.length; i++) t += `${f.z[i]},${f.E2[i]},${f.n[i]}\n`;
      return download(`${slug()}_field.csv`, t);
    }
    if (kind === "reflectance") {
      if (!S.refl) runRefl(); const R = S.refl; if (!R) throw new Error("No spectra");
      const parts = Object.entries(R.spectra).filter(([, s]) => !s.error);
      let t = `# ${S.design.name}: passive reflectance (no gain)\nwavelength_nm,${parts.map(([p]) => `R_${p},phase_deg_${p},T_${p}`).join(",")}\n`;
      const lam = parts[0][1].wavelength;
      for (let i = 0; i < lam.length; i++) t += `${lam[i]},${parts.map(([, s]) => `${s.R[i]},${s.phase_deg[i]},${s.T[i]}`).join(",")}\n`;
      return download(`${slug()}_reflectance.csv`, t);
    }
    if (kind === "results" && !S.analysis) throw new Error(noActive() ? "No threshold results: the design has no active layer (set Layer type = active on the gain layers)." : "Run the analysis first");
    const payload = kind === "results" ? { results: S.analysis.results } : {};
    const r = call("csv_export", designJSON(), kind, JSON.stringify(payload));
    download(`${slug()}_${kind}.${kind === "inputs" ? "json" : "csv"}`, r.csv, kind === "inputs" ? "application/json" : "text/csv");
  } catch (e) { toast(e.message, true); }
}
$$("[data-export]").forEach((b) => b.addEventListener("click", () => {
  const el = $("#" + b.dataset.export); const fmtx = b.dataset.fmt;
  const w = el.clientWidth, h = el.clientHeight;
  Plotly.downloadImage(el, { format: fmtx, width: w, height: h, scale: fmtx === "png" ? 4 : 1, filename: `${slug()}_${b.dataset.export.replace("plot-", "")}` });
}));
// on the VECSEL tab, Analyze solves the VECSEL; everywhere else the VCSEL
const vxTabOn = () => document.body.classList.contains("vx-mode") && typeof vxRun === "function";
$("#btn-run").addEventListener("click", busy(() => { if (vxTabOn()) { vxRun(); return; } runAnalysis(true); renderStack(); }));
document.addEventListener("keydown", (e) => { if ((e.ctrlKey || e.metaKey) && e.key === "Enter") { e.preventDefault(); withBusy(() => { if (vxTabOn()) vxRun(); else runAnalysis(true); }); } });
$("#btn-tune").addEventListener("click", busy(() => {
  try {
    const r = call("tune_cavity", designJSON(), S.design.design_wavelength);
    const rep = r.report;
    // copy the tuned thicknesses back, keeping ids / selection
    const walkPair = (a, b) => a.forEach((it, i) => { if (it.kind === "group") walkPair(it.children, b[i].children); else it.thickness = b[i].thickness; });
    walkPair(S.design.stack, r.design.stack);
    changed(false); runAll();
    if (rep.converged) toast(`Tuned ${rep.layers.length} ${rep.chosen || "marked layer(s)"} by ×${rep.scale.toFixed(5)}: cavity resonance ${rep.resonance.toFixed(4)} nm`, false, 5000);
    else toast(`Tune cavity failed: no thickness of the ${rep.chosen || "marked layer(s)"} between 2% and 10× of the present value puts the resonance at ${fmt(S.design.design_wavelength, 6)} nm (closest ${rep.resonance.toFixed(2)} nm). The design is unchanged. Mark a thicker layer, or a layer on the other side of the wells.`, true, 9000);
  } catch (e) { toast(e.message, true, 6000); }
}, "Tuning the cavity…"));
function centerWells(objective) {
  withBusy(() => {
    try {
      const r = call("center_wells", designJSON(), S.design.design_wavelength, objective);
      const rep = r.report;
      const walkPair = (a, b) => a.forEach((it, i) => { if (it.kind === "group") walkPair(it.children, b[i].children); else it.thickness = +(+b[i].thickness).toPrecision(9); });
      walkPair(S.design.stack, r.design.stack);
      changed(false); runAll();
      const ch = (x) => `${x.name} ${fmt(x.old, 5)} → ${fmt(x.new, 5)} ${x.unit}`;
      const B = rep.before || {}, Af = rep.after || {};
      const gtxt = (g) => (Number.isFinite(g) ? fmt(g, 5) : "—");
      toast(`${objective === "threshold" ? "Wells placed for the lowest gth" : "Wells centered"}: Γenh ${fmt(B.enhancement, 4)} → ${fmt(Af.enhancement, 4)}, gth ${gtxt(B.g_th)} → ${gtxt(Af.g_th)} cm⁻¹, resonance ${fmt(rep.resonance, 7)} nm. ${[...rep.above, ...rep.below].map(ch).join("; ")}.` +
        (rep.at_limit ? " The upper layer reached its minimum thickness: mark a thicker layer above the wells to center them fully." : "") +
        (rep.note ? " " + rep.note : "") + " Undo reverts it.", !!rep.at_limit, rep.note ? 16000 : 10000);
    } catch (e) { toast(e.message, true, 9000); }
  }, objective === "threshold" ? "Finding the lowest-threshold position…" : "Centering the wells…");
}
$("#cw-enh").addEventListener("click", () => centerWells("enhancement"));
$("#cw-gth").addEventListener("click", () => centerWells("threshold"));

boot();
