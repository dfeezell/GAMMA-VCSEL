/* VECSEL tab (Stage D): vertical-external-cavity surface-emitting lasers.
 * Self-contained: it reads and writes only S.design.vecsel (the chip stack, the external cavity and the pump)
 * and calls the engine's vecsel_analysis / vecsel_field (vcsel_sim/vecsel.py and abcd.py). Nothing here changes
 * the VCSEL results on the other tabs. Loaded after app.js and stackviz.js and uses their globals. */
"use strict";

const VX = { sel: ["stack", 0], res: null, err: null, field: null, info: null, last: null };
const vxEl = (id) => document.getElementById(id);

const VX_LAYOUTS = [
  ["linear", "Linear: chip and one external mirror", "The chip (a gain region on a Bragg mirror) is one end of the cavity; a concave output coupler is the other."],
  ["v_end", "V cavity, chip at one end", "Chip, then a concave fold mirror at an angle, then a flat or curved end mirror. The fold sets a small, astigmatic spot."],
  ["v_fold", "V cavity, chip as the fold", "Two external end mirrors with the chip as the fold mirror between them: the beam meets the chip twice per pass."],
  ["membrane", "Membrane between two mirrors", "A gain membrane with no Bragg mirror, bonded to heat spreaders or free-standing, between two external mirrors; the beam passes through it."],
];
const VX_TEMPLATES = [["kuz1999", "980 nm OPS-VECSEL (Kuznetsov et al. 1999)", "vecsel/ops_980nm_kuznetsov1999.vecsel.json"],
  ["kahle2016", "665 nm AlGaInP MECSEL (Kahle et al. 2016)", "vecsel/mecsel_665nm_kahle2016.vecsel.json"]];
// building blocks for the chip
const VX_PALETTE = {
  layer: { label: "Layer", hint: "single layer (GaAs, quarter wave)", make: () => newLayer() },
  rpg: { label: "RPG period", hint: "8 nm In0.16Ga0.84As well + Al0.08Ga0.92As barrier, about half a wave per period, × 10 (resonant periodic gain)",
    make: () => newGroup({ name: "RPG period", repeats: 10, role: "active", children: [
      newLayer({ name: "In0.16Ga0.84As QW", material: "InGaAs", x: 0.16, thickness: 8, thickness_unit: "nm", layer_type: "active" }),
      newLayer({ name: "Al0.08Ga0.92As barrier", x: 0.08, thickness: 0.47, thickness_unit: "waves" })] }) },
  dbr: { label: "DBR", hint: "GaAs / Al0.80Ga0.20As quarter-wave pair × 30", make: () => newGroup({ name: "Bragg mirror", repeats: 30, role: "bottom_dbr",
    children: [newLayer({ name: "GaAs", x: 0 }), newLayer({ name: "Al0.80Ga0.20As", x: 0.8 })] }) },
  window: { label: "Window", hint: "Al0.30Ga0.70As window layer, three half waves", make: () => newLayer({ name: "Al0.30Ga0.70As window", x: 0.3, thickness: 1.5 }) },
  ar: { label: "AR coat", hint: "quarter-wave antireflection coating, fixed n = 1.86", make: () => newLayer({ name: "AR coating", material: "Generic", index_mode: "fixed", n_real: 1.86, layer_type: "dielectric" }) },
  spreader: { label: "Heat spreader", hint: "diamond, 300 µm (layers over 20 µm are treated incoherently)", make: () => newLayer({ name: "Diamond heat spreader", material: "Diamond", thickness: 300000, thickness_unit: "nm", layer_type: "dielectric" }) },
  group: { label: "Group", hint: "repeated block to drop layers into", make: () => newGroup({ name: "Group", repeats: 1, children: [] }) },
};

// stable starting cavities for each layout (oc: output-coupler reflectance, %)
const VX_PRESETS = {
  linear: (oc) => ({ L1_mm: 40, m1: { R_mm: 50, R_pct: oc } }),
  v_end: (oc) => ({ L1_mm: 45, L2_mm: 40, angle_deg: 10, m1: { R_mm: 100, R_pct: 99.9 }, m2: { R_mm: null, R_pct: oc } }),
  v_fold: (oc) => ({ L1_mm: 50, L2_mm: 50, angle_deg: 10, m1: { R_mm: null, R_pct: oc }, m2: { R_mm: 150, R_pct: 99.9 } }),
  membrane: (oc) => ({ L1_mm: 5, L2_mm: 30, m1: { R_mm: null, R_pct: 99.9 }, m2: { R_mm: 50, R_pct: oc } }),
};
const VX_PRESET_TXT = {
  linear: "40 mm to a 50 mm radius output coupler",
  v_end: "45 mm to a 100 mm radius fold mirror at 10°, then 40 mm to a flat output coupler",
  v_fold: "a flat output coupler 50 mm from the chip, folding at 10° to a 150 mm radius end mirror 50 mm away",
  membrane: "a flat mirror 5 mm from the membrane and a 50 mm radius output coupler 30 mm on the other side",
};

/* ------------------------------------------------------------------ the chip stack (its own tree) */
function vxV() { return S.design && S.design.vecsel && S.design.vecsel.chip ? S.design.vecsel : null; }
function vxChip() { const v = vxV(); return v ? v.chip : null; }
function vxGetAt(path) {
  const c = vxChip(); if (!c) return null;
  if (path[0] === "top") return c.top;
  if (path[0] === "sub") return c.substrate;
  let items = c.stack, it = null;
  for (let i = 1; i < path.length; i++) { it = items[path[i]]; if (!it) return null; items = it.children; }
  return it;
}
function vxParent(path) { let items = vxChip().stack; for (let i = 1; i < path.length - 1; i++) items = items[path[i]].children; return items; }
function vxFind(obj, items = vxChip().stack, path = ["stack"]) {
  for (let i = 0; i < items.length; i++) {
    if (items[i] === obj) return [...path, i];
    if (items[i].kind === "group") { const r = vxFind(obj, items[i].children, [...path, i]); if (r) return r; }
  }
  return null;
}
// depth-first index of a layer node (node_info lists the layer nodes in this order)
function vxNode(path) {
  if (!VX.info) return null;
  if (path[0] === "top") return VX.info.top; if (path[0] === "sub") return VX.info.substrate;
  const target = vxGetAt(path); let k = 0, hit = -1;
  const walk = (items) => items.forEach((it) => { if (it.kind === "group") walk(it.children); else { if (it === target) hit = k; k++; } });
  walk(vxChip().stack);
  return hit >= 0 ? VX.info.nodes[hit] : null;
}

const vxAuto = debounce(() => { if (vxActive()) withBusy(vxRun, "Solving the VECSEL…"); }, 300);
function vxActive() { const b = document.querySelector('#tabs button[data-tab="vecsel"]'); return !!(b && b.classList.contains("active")); }
// an edit on this tab: keep undo and autosave, re-solve this tab only (the VCSEL results don't depend on it)
function vxChanged(rerun = true) {
  S.dirty = true; snapshot(); persist();
  VX.last = JSON.stringify(stripIds(S.design && S.design.vecsel || null));   // this tab is up to date with it (undo then differs)
  VX.res = null; VX.field = null; vxInfo(); vxRenderBuilder(); vxRenderProps();
  if (rerun) vxAuto();
}
function vxInfo() {
  VX.info = null; const c = vxChip();
  if (c) { try { VX.info = call("node_info", JSON.stringify(stripIds(c))); } catch (e) { VX.err = e.message; } }
  vxFoot();
}
// footer of the chip panel (as the VCSEL stack's): layers, thickness, and the last solve
function vxFoot() {
  const el = vxEl("vx-foot"); if (!el) return;
  const ni = VX.info, th = VX.res && VX.res.threshold;
  el.innerHTML = vxV() && ni ? `<span><b>${ni.n_layers}</b> layers</span><span>total <b>${fmt(ni.total_nm / 1000, 4)}</b> µm</span>
    ${th && Number.isFinite(th.lasing_nm) ? `<span>λ<sub>las</sub> <b>${fmt(th.lasing_nm, 5)}</b> nm</span><span>g<sub>th</sub> <b>${fmt(th.g_eff_th_cm, 4)}</b> cm⁻¹</span>` : ""}` : "";
}
// called by app.js after every design change (load, undo, main-stack edits): re-solve only if this tab's data changed
function vxDesignChanged() {
  if (!vxEl("tab-vecsel")) return;
  const js = JSON.stringify(stripIds(S.design && S.design.vecsel || null));
  if (js === VX.last) return;
  VX.last = js; VX.res = null; VX.field = null;
  vxFromDesign();
  if (vxActive()) vxAuto(); else vxRender();
}

/* drop a building block or move a node inside the chip (as dgDrop does for the main stack) */
function vxDrop(src, targetKey, where) {
  const c = vxChip(); if (!c) return;
  let obj, srcList = null, srcIdx = -1;
  if (src.kind === "move") {
    const sp = parsePath(src.key); obj = vxGetAt(sp); if (!obj) return; srcList = vxParent(sp); srcIdx = sp[sp.length - 1];
    if (targetKey === src.key || targetKey.startsWith(src.key + ",")) return;
  } else { const P = VX_PALETTE[src.tpl]; if (!P) return; obj = P.make(); tagIds([obj]); }
  let tlist, tobj = null, intoStart = false;
  if (targetKey === "top") { tlist = c.stack; intoStart = true; }
  else if (targetKey === "sub" || targetKey === "stack") tlist = c.stack;
  else {
    const tp = parsePath(targetKey); const t = vxGetAt(tp); if (!t) return;
    if (where === "into" && t.kind === "group") { tlist = t.children; intoStart = true; }
    else { tlist = vxParent(tp); tobj = t; }
  }
  if (srcList) srcList.splice(srcIdx, 1);
  const idx = intoStart ? 0 : tobj ? tlist.indexOf(tobj) + (where === "after" ? 1 : 0) : tlist.length;
  tlist.splice(idx, 0, obj);
  VX.sel = vxFind(obj) || ["top"];
  vxChanged();
  if (src.kind !== "move") toast(`Added ${VX_PALETTE[src.tpl].label.toLowerCase()} to the chip — edit it below the stack`);
}
function vxAct(act) {
  const c = vxChip(); if (!c) return;
  const path = VX.sel, inStack = path[0] === "stack" && path.length > 1;
  const sel = inStack ? vxGetAt(path) : null;
  const list = inStack ? vxParent(path) : c.stack;
  const idx = inStack ? path[path.length - 1] : (path[0] === "top" ? -1 : c.stack.length - 1);
  const base = inStack ? path.slice(0, -1) : ["stack"];
  const insertAfter = (obj) => { tagIds([obj]); list.splice(idx + 1, 0, obj); VX.sel = [...base, idx + 1]; };
  switch (act) {
    case "add-layer": insertAfter(newLayer(sel && sel.kind === "layer" ? stripIds(sel) : {})); break;
    case "add-group": insertAfter(newGroup({ name: "Group", repeats: 2 })); break;
    case "dup": if (!sel) return; insertAfter(stripIds(sel)); break;
    case "del": if (!sel) return; list.splice(idx, 1); VX.sel = list.length ? [...base, Math.min(idx, list.length - 1)] : (base.length > 1 ? base : ["top"]); break;
    case "up": if (!sel || idx === 0) return; [list[idx - 1], list[idx]] = [list[idx], list[idx - 1]]; VX.sel = [...base, idx - 1]; break;
    case "down": if (!sel || idx >= list.length - 1) return; [list[idx + 1], list[idx]] = [list[idx], list[idx + 1]]; VX.sel = [...base, idx + 1]; break;
    default: return;
  }
  vxChanged();
}

/* ------------------------------------------------------------------ chip builder (drag and drop) */
function vxRenderBuilder() {
  const host = vxEl("vx-stack"); if (!host) return;
  const c = vxChip();
  if (!c) { host.innerHTML = ""; return; }
  const keep = $(".dg-blocks", host)?.scrollTop || 0;
  const pal = Object.entries(VX_PALETTE).map(([k, p]) => `<span class="chip" draggable="true" data-tpl="${k}" title="Drag into the chip: ${esc(p.hint)}">${esc(p.label)}</span>`).join("");
  host.innerHTML = `<div class="dg-palette"><span class="dg-hint">Drag in:</span>${pal}</div>
    <div class="dg-body"><div class="dg-blocks">${diagramHTML(c, VX.info, { selKey: VX.sel.join(","), editable: true, labels: ["cavity side", "back side (heat sink)"] })}</div></div>`;
  const blocks = $(".dg-blocks", host);
  if (DG.scale === "fit") fitBlocks(blocks);
  blocks.scrollTop = keep;
}
function vxSelect(p) { VX.sel = p; vxRenderBuilder(); vxRenderProps(); }

/* property form of the selected chip layer / group / boundary */
function vxRenderProps() {
  const el = vxEl("vx-props"); if (!el) return;
  const it = vxChip() && vxGetAt(VX.sel);
  const tools = `<div class="vx-tools">${[["add-layer", "+ Layer"], ["add-group", "+ Group"], ["dup", "Duplicate"], ["del", "Delete"], ["up", "▲"], ["down", "▼"]]
    .map(([a, l]) => `<button class="btn sm" data-vxact="${a}" ${(!it || VX.sel[0] !== "stack") && !["add-layer", "add-group"].includes(a) ? "disabled" : ""}>${l}</button>`).join("")}</div>`;
  if (!it) { el.innerHTML = tools + '<p class="note">Select a layer or group of the chip.</p>'; return; }
  const bnd = VX.sel[0] !== "stack";
  if (it.kind === "group") {
    el.innerHTML = tools + `<div class="form">
      <label>Group name</label><input type="text" data-f="name" value="${esc(it.name)}">
      <label>Repetitions</label><input type="number" min="0" step="1" data-f="repeats" value="${it.repeats}">
      <label>Role</label><select data-f="role">${ROLES.map(([v, l]) => `<option value="${v}" ${v === it.role ? "selected" : ""}>${l}</option>`).join("")}</select></div>`;
    return;
  }
  const m = S.matByKey[it.material] || {}; const ni = vxNode(VX.sel);
  const fixed = it.index_mode === "fixed" || it.material === "Generic";
  el.innerHTML = tools + `<div class="form">
    <label>${bnd ? (VX.sel[0] === "top" ? "Cavity-side medium" : "Back side (heat sink)") : "Layer name"}</label><input type="text" data-f="name" value="${esc(it.name)}">
    <label>Material</label><select data-f="material">${matOptions(it.material)}</select>
    ${m.x_label ? `<label>${esc(m.x_label)}</label><input type="number" step="0.01" min="${m.x_range?.[0] ?? 0}" max="${m.x_range?.[1] ?? 1}" data-f="x" value="${it.x}">` : ""}
    ${m.y_label ? `<label>${esc(m.y_label)}</label><input type="number" step="0.01" data-f="y" value="${it.y}">` : ""}
    <label>Index</label><div class="pair">${it.material === "Generic" ? '<span class="hint">fixed n (Generic)</span>' : `<label class="hint"><input type="checkbox" data-f="fixed" ${fixed ? "checked" : ""}> fixed n instead of the material model</label>`}</div>
    ${fixed ? `<label>n (real)</label><input type="number" step="0.0001" data-f="n_real" value="${it.n_real}">` : `<label>n at λ<sub>design</sub></label><div class="hint">${ni ? `${fmt(ni.n, 6)} + ${fmt(ni.k, 3)} i` : "—"}</div>`}
    <label>k (added)</label><input type="number" step="0.0001" data-f="n_imag" value="${it.n_imag || 0}">
    ${bnd ? "" : `<label>Thickness</label><div class="pair"><input type="number" step="any" data-f="thickness" value="${it.thickness}" style="width:110px">
      <select data-f="thickness_unit" style="width:auto"><option value="nm" ${it.thickness_unit === "nm" ? "selected" : ""}>nm</option><option value="waves" ${it.thickness_unit === "waves" ? "selected" : ""}>waves</option></select>
      <span class="hint">${ni ? `${fmt(ni.d, 6)} nm${ni.d > 20000 ? " (thick: incoherent)" : ""}` : ""}</span></div>
    <label>Layer type</label><select data-f="layer_type">${LAYER_TYPES.map(([v, l]) => `<option value="${v}" ${v === it.layer_type ? "selected" : ""}>${l}</option>`).join("")}</select>
    <label>Absorption α</label><div class="pair"><input type="number" step="0.1" data-f="absorption" value="${it.absorption || 0}"><span class="hint">cm⁻¹${it.layer_type === "active" ? " (background; the threshold gain is added on top)" : ""}</span></div>`}
    ${m.reference ? `<div class="full hint">Model: ${esc(m.reference).split("\n")[0]}</div>` : ""}</div>`;
}
function vxPropChange(e) {
  const t = e.target, f = t.dataset.f; if (!f) return;
  const it = vxGetAt(VX.sel); if (!it) return;
  if (f === "fixed") { it.index_mode = t.checked ? "fixed" : "model"; if (t.checked && !(it.n_real > 0)) it.n_real = vxNode(VX.sel)?.n || 3.5; }
  else if (f === "material") { it.material = t.value; if (t.value === "Generic") { it.index_mode = "fixed"; if (!(it.n_real > 0)) it.n_real = 3.5; } }
  else if (["name", "role", "thickness_unit", "layer_type"].includes(f)) it[f] = t.value;
  else {
    const v = Number(t.value);
    if (!Number.isFinite(v) || (f === "repeats" && (v < 0 || !Number.isInteger(v))) || (f === "thickness" && v < 0)) { toast(`Enter a valid number for ${f.replace("_", " ")}.`, true); vxRenderProps(); return; }
    it[f] = v;
  }
  vxChanged();
}

/* ------------------------------------------------------------------ cavity and pump settings */
const VX_FIELDS = [["vx-L1", "cavity", "L1_mm"], ["vx-L2", "cavity", "L2_mm"], ["vx-ang", "cavity", "angle_deg"],
  ["vx-m1R", "m1", "R_mm"], ["vx-m1p", "m1", "R_pct"], ["vx-m2R", "m2", "R_mm"], ["vx-m2p", "m2", "R_pct"],
  ["vx-prad", "pump", "radius_um"], ["vx-palpha", "pump", "outside_alpha_cm"], ["vx-loss", "", "loss_pct"], ["vx-win", "", "window_nm"]];
function vxFromDesign() {
  const v = vxV();
  vxEl("vx-body").style.display = v ? "" : "none";
  vxEl("vx-clear").style.display = v ? "" : "none";
  vxEl("vx-side-empty").style.display = v ? "none" : "";
  document.body.classList.toggle("vx-none", !v);
  vxEl("vx-chip-name").innerHTML = v ? subHTML(v.chip.name || "VECSEL chip") : "VECSEL chip";
  if (!v) { vxEl("vx-out").innerHTML = ""; vxEl("vx-stack").innerHTML = ""; vxFoot(); return; }
  tagIds(v.chip.stack);
  v.cavity = v.cavity || {}; v.cavity.m1 = v.cavity.m1 || {}; v.cavity.m2 = v.cavity.m2 || {}; v.pump = v.pump || {};
  if (!vxGetAt(VX.sel)) VX.sel = v.chip.stack.length ? ["stack", 0] : ["top"];
  vxEl("vx-layout").value = v.layout || "linear";
  vxEl("vx-lam").value = v.chip.design_wavelength;
  vxEl("vx-pshape").value = v.pump.shape || "tophat";
  vxEl("vx-coh").checked = !!v.coherent_spreaders;
  const box = (o, k) => (o[k] == null ? "" : o[k]);
  VX_FIELDS.forEach(([id, sec, k]) => { const o = sec === "cavity" ? v.cavity : sec === "m1" ? v.cavity.m1 : sec === "m2" ? v.cavity.m2 : sec === "pump" ? v.pump : v; vxEl(id).value = box(o, k); });
  vxLayoutUI(); vxInfo(); vxRenderBuilder(); vxRenderProps();
}
function vxToDesign(changedId) {
  const v = vxV(); if (!v) return false;
  for (const [id, sec, k] of VX_FIELDS) {
    if (changedId && id !== changedId) continue;
    const o = sec === "cavity" ? v.cavity : sec === "m1" ? v.cavity.m1 : sec === "m2" ? v.cavity.m2 : sec === "pump" ? v.pump : v;
    const raw = vxEl(id).value.trim();
    if (raw === "" && (k === "R_mm" || k === "outside_alpha_cm" || k === "loss_pct")) { o[k] = k === "R_mm" ? null : 0; continue; }
    const x = Number(raw);
    const bad = !Number.isFinite(x) || (k === "R_pct" && (x <= 0 || x > 100)) || (["L1_mm", "L2_mm", "window_nm"].includes(k) && x <= 0) || (k !== "R_mm" && k !== "angle_deg" && x < 0);
    if (bad) { toast(k === "R_pct" ? "A mirror reflectance must be above 0 and at most 100 %." : "Enter a positive number.", true); vxEl(id).value = o[k] ?? ""; return false; }
    o[k] = x;
  }
  return true;
}
function vxLayoutUI() {
  const lay = vxEl("vx-layout").value;
  const two = lay !== "linear";
  $$(".vx-two").forEach((e) => (e.style.display = two ? "" : "none"));
  $$(".vx-ang").forEach((e) => (e.style.display = lay === "v_end" || lay === "v_fold" ? "" : "none"));
  const n = { linear: ["output coupler", ""], v_end: ["fold mirror", "end mirror"], v_fold: ["end mirror 1", "end mirror 2"], membrane: ["mirror 1", "mirror 2"] }[lay];
  vxEl("vx-m1-lab").textContent = n[0][0].toUpperCase() + n[0].slice(1); vxEl("vx-m2-lab").textContent = n[1] ? n[1][0].toUpperCase() + n[1].slice(1) : "";
  vxEl("vx-L1-lab").textContent = lay === "linear" || lay === "v_end" ? "Chip → " + n[0] : lay === "v_fold" ? "End mirror 1 → chip" : "Mirror 1 → chip";
  vxEl("vx-L2-lab").textContent = lay === "v_end" ? "Fold → end mirror" : lay === "v_fold" ? "Chip → end mirror 2" : "Chip → mirror 2";
  vxEl("vx-layout").title = (VX_LAYOUTS.find((x) => x[0] === lay) || [])[2] || "";
}

function vxStart(kind) {
  if (kind === "copy") {
    const d = stripIds(S.design);
    S.design.vecsel = { name: (d.name || "Design") + " chip in an external cavity", layout: "linear", window_nm: 30, loss_pct: 0.5,
      chip: { name: d.name, design_wavelength: d.design_wavelength, temperature: d.temperature, top: newLayer({ name: "Air", material: "Air", thickness: 0, thickness_unit: "nm", layer_type: "other" }), substrate: d.substrate, stack: d.stack },
      cavity: { L1_mm: 40, m1: { R_mm: 50, R_pct: 98 } }, pump: { shape: "tophat", radius_um: 80 } };
    VX.sel = ["stack", 0]; vxFromDesign(); vxChanged();
    toast("The chip is a copy of the main stack (top medium set to air). Remove its top mirror to make it a VECSEL chip; edits here don't change the main stack.", false, 9000);
    return;
  }
  const t = VX_TEMPLATES.find((x) => x[0] === kind); if (!t) return;
  fetch("examples/" + t[2], { cache: "no-cache" }).then((r) => r.json()).then((d) => {
    S.design.vecsel = d.vecsel; VX.sel = ["stack", 0]; vxFromDesign(); vxChanged();
    toast(`Loaded the ${t[1]} VECSEL; the rest of the design is unchanged. Undo reverts it.`, false, 6000);
  }).catch((e) => toast("Could not load the template: " + e.message, true));
}

/* ------------------------------------------------------------------ solve and show */
function vxRun() {
  VX.res = null; VX.err = null; VX.field = null;
  const v = vxV(); VX.last = JSON.stringify(stripIds(S.design && S.design.vecsel || null));
  if (v) {
    const js = JSON.stringify({ vecsel: stripIds(v) });
    try { VX.res = call("vecsel_analysis", js, "{}"); } catch (e) { VX.err = e.message; }
    const th = VX.res && VX.res.threshold;
    try { VX.field = call("vecsel_field", js, th && th.lasing_nm ? th.lasing_nm : v.chip.design_wavelength, th && Number.isFinite(th.g_eff_th_cm) ? th.g_eff_th_cm : 0); } catch (e) { VX.field = null; }
  }
  vxRender();
}
const VX_PLOTS = ["plot-vx-refl", "plot-vx-gth", "plot-vx-field", "plot-vx-beam", "plot-vx-gdd"];
function vxRender() {
  const out = vxEl("vx-out"); if (!out) return;
  vxFoot();
  const hide = () => VX_PLOTS.forEach((id) => { const e = vxEl(id); e.parentElement.style.display = "none"; Plotly.purge(e); });
  vxCavitySVG();
  if (!vxV()) { out.innerHTML = '<p class="note">No VECSEL in this design yet. Start from the template above, or use the main stack’s layers as the chip. The VECSEL is saved in the same design file and changes none of the VCSEL results.</p>'; hide(); return; }
  if (VX.err) { out.innerHTML = `<p class="note" style="color:#c92a2a">${richText(VX.err)}</p>`; hide(); return; }
  const r = VX.res; if (!r) { out.innerHTML = '<p class="note">Computing…</p>'; hide(); return; }
  const f = (x, d = 3) => (x == null || !Number.isFinite(x) ? "—" : fmt(x, d));   // fmt keeps d + 2 significant digits
  const th = r.threshold, ch = r.chip, cav = r.cavity, T = cav.planes.tangential, Sg = cav.planes.sagittal;
  const kL = th.lasing_nm != null ? ch.lam_nm.findIndex((l) => l === th.lasing_nm) : -1;
  const at = (arr) => (kL >= 0 && arr ? arr[kL] : null);
  const trans = r.layout === "membrane";
  const row = (lab, v, u, def) => `<tr><td>${lab}</td><td class="n">${v}</td><td>${u || ""}</td><td class="def">${def || ""}</td></tr>`;
  let h = `<div class="ap-flag-row"><div class="ap-flag ${cav.stable ? "guiding" : "anti-guiding"}">${cav.stable ? "Stable cavity" : "Unstable cavity"}${th.lasing_nm ? ` · lasing at ${f(th.lasing_nm, 5)} nm` : ""}</div><button class="btn sm" id="vx-csv" title="Spectra and threshold of this tab as CSV">CSV</button></div>`;
  h += `<table class="t res-table"><colgroup><col style="width:32%"><col style="width:16%"><col style="width:11%"><col></colgroup><thead><tr><th>Quantity</th><th class="r">Value</th><th>Unit</th><th>Definition</th></tr></thead><tbody>`;
  h += `<tr class="sec"><td colspan="4">Threshold</td></tr>`;
  h += row("Lasing wavelength", f(th.lasing_nm, 5), "nm", "wavelength of the lowest threshold in the window (external-cavity modes are dense, so only the gain condition matters)");
  h += row("Threshold well gain, plane wave", f(th.g_eff_th_cm, 2), "cm⁻¹", "material gain in the wells at which the round trip closes (chip, mirrors and loss); gain inside the chip by transfer matrix");
  if (r.modes.length) h += row("Threshold well gain, TEM₀₀", f(r.modes[0].g_th_cm, 2), "cm⁻¹", `plane-wave value ÷ overlap with the pump spot Γ<sub>xy</sub> = ${f(r.modes[0].gamma_xy, 2)}${r.pump_radius_um ? `, plus the unpumped wells' loss outside it` : ""}`);
  h += row("Longitudinal confinement Γ<sub>z</sub>", f(at(ch.gamma_z), 2), "", `${trans ? "single-pass" : "double-pass"} gain length of the chip ÷ (${trans ? 1 : 2} × total well thickness ${f(ch.well_nm, 4)} nm); 2 = wells on antinodes, no microcavity`);
  h += row("Chip microcavity resonance", f(ch.res_nm, 5), "nm", "wavelength of the largest Γ<sub>z</sub> in the window");
  if (!trans) h += row("Chip group-delay dispersion", f(at(ch.gdd_fs2), 2), "fs²", "d²φ/dω² of the chip reflection at the lasing wavelength (unpumped)");
  h += row("Round-trip loss", f(100 * (1 - Math.exp(-r.ln_loss_rt)), 2), "%", "external mirrors and intracavity loss, without the chip");
  h += row("Round-trip time / cold photon lifetime", `${f(r.round_trip_ps)} / ${f(r.tau_p_ps / 1000)}`, "ps / ns", "lifetime with the chip unpumped (wells absorbing if their α is set)");
  h += `<tr class="sec"><td colspan="4">Cavity (Gaussian beam)</td></tr>`;
  h += row("Optical length / free spectral range", `${f(cav.L_opt_mm, 4)} / ${f(cav.fsr_ghz)}`, "mm / GHz", "FSR = c / 2L<sub>opt</sub>");
  h += row("Mode radius on the chip (tangential / sagittal)", `${f(r.spot_chip_um.tangential)} / ${f(r.spot_chip_um.sagittal)}`, "µm", `1/e² intensity radius; pump radius ${f(r.pump_radius_um)} µm`);
  h += row("Stability m = (A + D)/2 (tangential / sagittal)", `${f(T.m, 2)} / ${f(Sg.m, 2)}`, "", "stable for |m| &lt; 1");
  const gs = (P) => (P.stable ? (P.gouy_rt_rad / (2 * Math.PI)) % 1 : NaN);
  h += row("Transverse-mode spacing (tangential / sagittal)", `${f(gs(T), 2)} / ${f(gs(Sg), 2)}`, "FSR", "Gouy phase per round trip ÷ 2π: the frequency step of each transverse order, modulo the FSR");
  h += `</tbody></table>`;
  h += `<table class="t"><thead><tr><th>Element</th><th class="r">Mode radius, tangential (µm)</th><th class="r">Sagittal (µm)</th><th class="r">R (%)</th><th class="r">Loss per round trip (%)</th></tr></thead><tbody>`;
  T.spots.forEach((s, i) => {
    const nm = cav.names[s.index] || ""; if (!nm) return;             // spaces between the elements
    const mi = r.mirrors.find((x) => x.index === s.index);
    h += `<tr><td>${esc(nm)}</td><td class="n">${f(s.w_um)}</td><td class="n">${f(Sg.spots[i].w_um)}</td><td class="n">${mi ? f(mi.R_pct, 3) : ""}</td><td class="n">${mi ? f(100 * (1 - Math.exp(-mi.ln_loss)), 2) : ""}</td></tr>`;
  });
  h += `</tbody></table>`;
  if (r.modes.length) {
    h += `<table class="t"><thead><tr><th>Mode</th><th class="r">Offset (FSR)</th><th class="r">Offset (GHz)</th><th class="r">Overlap with pump Γ<sub>xy</sub></th><th class="r">Threshold well gain (cm⁻¹)</th></tr></thead><tbody>`;
    r.modes.forEach((m) => { h += `<tr><td>TEM<sub>${m.p}${m.q}</sub></td><td class="n">${f(m.offset_fsr, 2)}</td><td class="n">${f(m.offset_ghz, 2)}</td><td class="n">${f(m.gamma_xy, 2)}</td><td class="n">${f(m.g_th_cm, 2)}</td></tr>`; });
    h += `</tbody></table>`;
  }
  if (r.warnings.length) h += r.warnings.map((w) => `<p class="note" style="color:#a61e4d">${esc(w)}</p>`).join("");
  out.innerHTML = h;
  vxEl("vx-csv").addEventListener("click", vxCSV);
  VX_PLOTS.forEach((id) => (vxEl(id).parentElement.style.display = ""));
  vxPlots(r);
}

function vxPlots(r) {
  const ch = r.chip, th = r.threshold, trans = r.layout === "membrane";
  // axes as on the other tabs: frame, ticks outside (so tick labels of the two axes never touch), automargin
  const ax = (t, o = {}) => Object.assign({ title: { text: t, standoff: 10 }, automargin: true, showline: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5", zeroline: false }, o);
  const top = { orientation: "h", x: 1, xanchor: "right", y: 1.02, yanchor: "bottom", bgcolor: "rgba(255,255,255,0)" };   // legend above the frame, right of the title
  const lay = (title, x, y, extra = {}) => Object.assign({ font: PLOT_FONT, margin: { l: 68, r: 24, t: 34, b: 52 }, title: { text: title, font: { size: 13 }, x: 0.01, xanchor: "left", y: 0.985, yanchor: "top" },
    xaxis: ax(x, { mirror: true }), yaxis: ax(y, { mirror: true }), showlegend: false }, extra);
  const lasing = th.lasing_nm ? [{ type: "line", xref: "x", yref: "paper", x0: th.lasing_nm, x1: th.lasing_nm, y0: 0, y1: 1, line: { color: "#868e96", dash: "dot", width: 1 } }] : [];
  Plotly.react(vxEl("plot-vx-refl"), [
    { x: ch.lam_nm, y: (trans ? ch.T : ch.R).map((v) => 100 * v), mode: "lines", line: { color: "#1c7ed6", width: 2 }, name: trans ? "T (unpumped)" : "R (unpumped)", hovertemplate: "%{x:.2f} nm<br>%{y:.4f} %<extra></extra>" },
    { x: ch.lam_nm, y: ch.gamma_z, mode: "lines", yaxis: "y2", line: { color: "#d9480f", width: 2, dash: "dash" }, name: "Γ<sub>z</sub>", hovertemplate: "%{x:.2f} nm<br>Γz = %{y:.3f}<extra></extra>" }],
    lay(trans ? "Chip transmission and Γ<sub>z</sub>" : "Chip reflectance and Γ<sub>z</sub>", "Wavelength (nm)", trans ? "Transmission (%)" : "Reflectance (%)", {
      yaxis: ax(trans ? "Transmission (%)" : "Reflectance (%)", { title: { text: trans ? "Transmission (%)" : "Reflectance (%)", font: { color: "#1c7ed6" }, standoff: 10 } }),
      yaxis2: ax("Γz", { title: { text: "Γ<sub>z</sub>", font: { color: "#d9480f" }, standoff: 10 }, overlaying: "y", side: "right", rangemode: "tozero", gridcolor: "rgba(0,0,0,0)" }), shapes: lasing,
      showlegend: true, legend: top, margin: { l: 68, r: 64, t: 54, b: 52 } }), PLOT_CONFIG);
  Plotly.react(vxEl("plot-vx-gth"), [{ x: th.lam_nm, y: th.g_eff_cm, mode: "lines", line: { color: "#37b24d", width: 2 }, hovertemplate: "%{x:.2f} nm<br>%{y:.1f} cm⁻¹<extra></extra>" }],
    lay("Threshold well gain (plane wave)", "Wavelength (nm)", "Gain (cm⁻¹)", { shapes: lasing, yaxis: ax("Gain (cm⁻¹)", { mirror: true, rangemode: "tozero" }) }), PLOT_CONFIG);
  const F = VX.field;
  if (F && F.z_nm) {
    const z = F.z_nm.map((x) => x / 1000);
    const wells = (F.layers || []).filter((L) => L.shown !== false).reduce((acc, L) => { acc.z += L.d_nm; if (L.active) acc.s.push({ type: "rect", xref: "x", yref: "paper", x0: (acc.z - L.d_nm) / 1000, x1: acc.z / 1000, y0: 0, y1: 1, fillcolor: "rgba(217,72,15,0.15)", line: { width: 0 } }); return acc; }, { z: 0, s: [] }).s;
    Plotly.react(vxEl("plot-vx-field"), [
      { x: z, y: F.E2, mode: "lines", line: { color: "#7048e8", width: 1.6 }, hovertemplate: "%{x:.4f} µm<br>|E|² = %{y:.3f}<extra></extra>" },
      { x: z, y: F.n, mode: "lines", yaxis: "y2", line: { color: "#495057", width: 1.2 }, hovertemplate: "%{x:.4f} µm<br>n = %{y:.4f}<extra></extra>" }],
      lay(`Field in the chip at ${fmt(F.lambda_nm || r.threshold.lasing_nm || 0, 6)} nm (wells shaded)`, "Depth from the cavity side (µm)", "|E|² (incident = 1)", {
        yaxis: ax("|E|²", { title: { text: "|E|² (incident = 1)", font: { color: "#7048e8" }, standoff: 10 }, rangemode: "tozero" }),
        yaxis2: ax("n", { title: { text: "n", font: { color: "#495057" }, standoff: 10 }, overlaying: "y", side: "right", gridcolor: "rgba(0,0,0,0)" }), shapes: wells, margin: { l: 68, r: 64, t: 34, b: 52 } }), PLOT_CONFIG);
  } else { vxEl("plot-vx-field").parentElement.style.display = "none"; Plotly.purge(vxEl("plot-vx-field")); }
  const cav = r.cavity;
  if (cav.stable) {
    const P = cav.planes, astig = P.tangential.w_um.some((w, i) => Math.abs(w - P.sagittal.w_um[i]) > 1e-6 * w);
    const tr = [{ x: P.tangential.z_mm, y: P.tangential.w_um, mode: "lines", line: { color: "#1c7ed6", width: 2 }, name: astig ? "tangential" : "mode radius", hovertemplate: "%{x:.2f} mm<br>w = %{y:.1f} µm<extra></extra>" }];
    if (astig) tr.push({ x: P.sagittal.z_mm, y: P.sagittal.w_um, mode: "lines", line: { color: "#d9480f", width: 2, dash: "dash" }, name: "sagittal", hovertemplate: "%{x:.2f} mm<br>w = %{y:.1f} µm<extra></extra>" });
    const pos = vxElementPositions(); const marks = pos.map((p) => ({ type: "line", xref: "x", yref: "paper", x0: p.z, x1: p.z, y0: 0, y1: 1, line: { color: "#adb5bd", width: 1 } }));
    const zEnd = pos[pos.length - 1].z;     // element names inside the frame at the bottom, clear of the legend above it
    const notes = pos.map((p) => ({ xref: "x", yref: "paper", x: p.z, y: 0.02, text: p.name, showarrow: false, yanchor: "bottom",
      xanchor: p.z <= 0 ? "left" : p.z >= zEnd ? "right" : "center", xshift: p.z <= 0 ? 3 : p.z >= zEnd ? -3 : 0, bgcolor: "rgba(255,255,255,0.85)", font: { size: 11, color: "#495057" } }));
    Plotly.react(vxEl("plot-vx-beam"), tr, lay("Mode radius along the cavity (1/e² intensity)", "Position along the beam (mm)", "Radius (µm)", {
      shapes: marks, annotations: notes, showlegend: astig, legend: top, margin: { l: 68, r: 30, t: astig ? 54 : 34, b: 52 }, yaxis: ax("Radius (µm)", { mirror: true, rangemode: "tozero" }) }), PLOT_CONFIG);
  } else { vxEl("plot-vx-beam").parentElement.style.display = "none"; Plotly.purge(vxEl("plot-vx-beam")); }
  if (!trans && ch.gdd_fs2) {
    Plotly.react(vxEl("plot-vx-gdd"), [{ x: ch.lam_nm, y: ch.gdd_fs2, mode: "lines", line: { color: "#0ca678", width: 2 }, hovertemplate: "%{x:.2f} nm<br>%{y:.1f} fs²<extra></extra>" }],
      lay("Chip group-delay dispersion (unpumped)", "Wavelength (nm)", "GDD (fs²)", { shapes: lasing }), PLOT_CONFIG);
  } else { vxEl("plot-vx-gdd").parentElement.style.display = "none"; Plotly.purge(vxEl("plot-vx-gdd")); }
}
// where each element sits along the unfolded beam (mm), for the beam plot
function vxElementPositions() {
  const v = vxV(), c = v.cavity || {}, lay = v.layout || "linear", L1 = +c.L1_mm || 0, L2 = +c.L2_mm || 0;
  const names = { linear: ["chip", "output coupler"], v_end: ["chip", "fold", "end mirror"], v_fold: ["mirror 1", "chip", "mirror 2"], membrane: ["mirror 1", "chip", "mirror 2"] }[lay];
  const z = lay === "linear" ? [0, L1] : [0, L1, L1 + L2];
  return z.map((zz, i) => ({ z: zz, name: names[i] }));
}

/* schematic of the cavity layout (not to scale) */
function vxCavitySVG() {
  const host = vxEl("vx-cav"); const v = vxV(); if (!host) return;
  if (!v) { host.innerHTML = ""; return; }
  const lay = v.layout || "linear", c = v.cavity || {}, W = 470, H = 150;   // drawn in a 150-high frame, shifted 20 down
  const mir = (x, y, ang, R, lab, sub) => {      // mirror centered at (x, y), surface normal at angle ang (deg)
    const r = 22, curved = R != null && R !== "" && +R !== 0;
    const d = curved ? `M ${-4} ${-r} Q ${8} 0 ${-4} ${r}` : `M 0 ${-r} L 0 ${r}`;
    return `<g transform="translate(${x},${y}) rotate(${ang})"><path d="${d}" stroke="#343a40" stroke-width="4" fill="none"/></g>
      <text x="${x}" y="${y + (y > H / 2 ? 38 : -42)}" text-anchor="middle" font-size="11" fill="#343a40">${esc(lab)}</text>
      <text x="${x}" y="${y + (y > H / 2 ? 51 : -29)}" text-anchor="middle" font-size="10" fill="#868e96">${curved ? `R = ${fmt(+R, 4)} mm` : "flat"}${sub ? `, ${sub}` : ""}</text>`;
  };
  const chipG = (x, y, ang, membrane) => membrane
    ? `<g transform="translate(${x},${y})"><rect x="-4" y="-26" width="8" height="52" fill="#f59f00"/><rect x="-14" y="-26" width="10" height="52" fill="#a5d8ff" opacity="0.8"/><rect x="4" y="-26" width="10" height="52" fill="#a5d8ff" opacity="0.8"/></g><text x="${x}" y="${y + 40}" text-anchor="middle" font-size="11" fill="#343a40">chip</text>`
    : `<g transform="translate(${x},${y}) rotate(${ang})"><rect x="-6" y="-24" width="6" height="48" fill="#f59f00"/><rect x="0" y="-24" width="7" height="48" fill="#868e96"/><rect x="7" y="-28" width="9" height="56" fill="#ced4da"/></g>
       <text x="${x}" y="${y + (y > H / 2 ? 44 : -36)}" text-anchor="middle" font-size="11" fill="#343a40">chip</text>`;
  const beam = (pts) => `<polyline points="${pts.map((p) => p.join(",")).join(" ")}" fill="none" stroke="#e03131" stroke-width="2" opacity="0.8"/>`;
  const len = (x1, y1, x2, y2, t, dy = -6) => `<text x="${(x1 + x2) / 2}" y="${(y1 + y2) / 2 + dy}" text-anchor="middle" font-size="11" fill="#1c7ed6">${t}</text>`;
  const pct = (m) => (m && m.R_pct != null ? `${fmt(+m.R_pct, 4)} %` : "");
  let g = "";
  const L1 = `${fmt(+c.L1_mm || 0, 4)} mm`, L2 = `${fmt(+c.L2_mm || 0, 4)} mm`;
  if (lay === "linear") {
    g = beam([[60, 75], [400, 75]]) + chipG(52, 75, 180) + mir(408, 75, 180, c.m1?.R_mm, "output coupler", pct(c.m1)) + len(60, 75, 400, 75, L1);
  } else if (lay === "v_end") {
    g = beam([[60, 110], [400, 75], [60, 40]]) + chipG(52, 112, 186) + mir(408, 75, 180, c.m1?.R_mm, "fold", pct(c.m1)) + mir(52, 38, 174, c.m2?.R_mm, "end mirror", pct(c.m2))
      + len(60, 110, 400, 75, L1, 16) + len(60, 40, 400, 75, L2, -8) + `<text x="300" y="80" font-size="10" fill="#868e96">${fmt(+c.angle_deg || 0, 3)}°</text>`;
  } else if (lay === "v_fold") {
    g = beam([[60, 40], [400, 75], [60, 110]]) + mir(52, 38, 174, c.m1?.R_mm, "mirror 1", pct(c.m1)) + chipG(410, 75, 0) + mir(52, 112, 186, c.m2?.R_mm, "mirror 2", pct(c.m2))
      + len(60, 40, 400, 75, L1, -8) + len(60, 110, 400, 75, L2, 16) + `<text x="320" y="80" font-size="10" fill="#868e96">${fmt(+c.angle_deg || 0, 3)}°</text>`;
  } else {
    g = beam([[60, 75], [400, 75]]) + mir(52, 75, 0, c.m1?.R_mm, "mirror 1", pct(c.m1)) + chipG(230, 75, 0, true) + mir(408, 75, 180, c.m2?.R_mm, "mirror 2", pct(c.m2))
      + len(60, 75, 222, 75, L1) + len(238, 75, 400, 75, L2);
  }
  host.innerHTML = `<svg viewBox="0 0 ${W} ${H + 42}" width="100%" style="max-width:${W}px;display:block" role="img" aria-label="Cavity layout (not to scale)"><g transform="translate(0,22)">${g}</g></svg><div class="hint" style="padding:0 4px">Not to scale. Orange: gain region; grey: Bragg mirror and heat sink; blue: heat spreaders.</div>`;
}

function vxCSV() {
  const r = VX.res; if (!r) return;
  const ch = r.chip, th = r.threshold, trans = r.layout === "membrane";
  let s = `# GAMMA-VCSEL VECSEL tab: ${(vxV().name || "").replace(/\n/g, " ")}\n# layout ${r.layout}; lasing ${th.lasing_nm ?? ""} nm; threshold well gain ${th.g_eff_th_cm ?? ""} cm^-1 (plane wave)\n`;
  s += `wavelength_nm,${trans ? "T_chip" : "R_chip"},gamma_z,gain_length_um,threshold_well_gain_cm-1${trans ? "" : ",gdd_fs2"}\n`;
  ch.lam_nm.forEach((l, i) => { s += `${l},${trans ? ch.T[i] : ch.R[i]},${ch.gamma_z[i]},${ch.l_eff_um[i]},${th.g_eff_cm[i] ?? ""}${trans ? "" : "," + (ch.gdd_fs2 ? ch.gdd_fs2[i] : "")}\n`; });
  s += `\nmode,offset_fsr,offset_ghz,gamma_xy,threshold_well_gain_cm-1\n`;
  r.modes.forEach((m) => { s += `TEM${m.p}${m.q},${m.offset_fsr},${m.offset_ghz},${m.gamma_xy},${m.g_th_cm}\n`; });
  download(`${slug()}_vecsel.csv`, s);
}

function initVecselTab() {
  if (!vxEl("tab-vecsel")) return;
  vxEl("vx-tpl").innerHTML = `<option value="">choose…</option>` + VX_TEMPLATES.map(([k, l]) => `<option value="${k}">${esc(l)}</option>`).join("");
  vxEl("vx-tpl").addEventListener("change", (e) => { const k = e.target.value; e.target.value = ""; if (k) vxStart(k); });
  vxEl("vx-copy").addEventListener("click", () => vxStart("copy"));
  vxEl("vx-clear").addEventListener("click", () => { if (!S.design) return; delete S.design.vecsel; vxFromDesign(); vxChanged(false); vxRender(); toast("VECSEL removed from the design. Undo restores it.", false, 5000); });
  vxEl("vx-layout").innerHTML = VX_LAYOUTS.map(([k, l]) => `<option value="${k}">${esc(l)}</option>`).join("");
  vxEl("vx-layout").addEventListener("change", (e) => {
    const v = vxV(); if (!v) return; v.layout = e.target.value;
    // a new layout starts from a stable cavity of typical size (the old lengths rarely suit it); undo restores them
    const oc = (v.cavity && v.cavity.m1 && v.cavity.m1.R_pct) || 98;
    v.cavity = JSON.parse(JSON.stringify(VX_PRESETS[v.layout](oc)));
    vxFromDesign(); vxChanged();
    toast(`Starting values for this layout: ${VX_PRESET_TXT[v.layout]}. Edit them as needed; undo restores the previous cavity.`, false, 8000);
  });
  vxEl("vx-lam").addEventListener("change", (e) => { const v = vxV(); const x = Number(e.target.value); if (!v) return; if (!(x > 0)) { toast("Enter a positive wavelength.", true); e.target.value = v.chip.design_wavelength; return; } v.chip.design_wavelength = x; vxChanged(); });
  vxEl("vx-pshape").addEventListener("change", (e) => { const v = vxV(); if (!v) return; v.pump.shape = e.target.value; vxChanged(); });
  vxEl("vx-coh").addEventListener("change", (e) => { const v = vxV(); if (!v) return; if (e.target.checked) v.coherent_spreaders = true; else delete v.coherent_spreaders; vxChanged(); });
  VX_FIELDS.forEach(([id]) => vxEl(id).addEventListener("change", () => { if (vxToDesign(id)) vxChanged(); }));
  vxEl("vx-props").addEventListener("change", vxPropChange);
  vxEl("vx-props").addEventListener("click", (e) => { const b = e.target.closest("[data-vxact]"); if (b) vxAct(b.dataset.vxact); });
  const host = vxEl("vx-stack");
  bindDiagram(host, { editable: true, onSelect: vxSelect, getAt: vxGetAt, changed: () => vxChanged(), drop: vxDrop });
  host.addEventListener("dragstart", (e) => {
    const chip = e.target.closest(".chip[data-tpl]"); if (!chip) return;
    DG.drag = { kind: "tpl", tpl: chip.dataset.tpl, root: host }; e.dataTransfer.effectAllowed = "copy"; e.dataTransfer.setData("text/plain", chip.dataset.tpl);
  });
  VX_PLOTS.forEach((id) => addPlotBar(vxEl(id)));
  vxEl("vx-wide").addEventListener("click", () => { $("#btn-wide").click(); vxEl("vx-wide").classList.toggle("on", document.body.classList.contains("wide-stack")); setTimeout(vxRenderBuilder, 50); });
  window.addEventListener("resize", debounce(() => { if (vxActive()) vxRenderBuilder(); }, 150));
  document.querySelector('#tabs button[data-tab="vecsel"]').addEventListener("click", () => {
    if (vxV() && !VX.res && !VX.err) withBusy(vxRun, "Solving the VECSEL…"); else vxRender();
    setTimeout(() => { vxRenderBuilder(); }, 0);           // the builder fits its panel once the tab is visible
  });
  vxFromDesign(); vxRender();
}
