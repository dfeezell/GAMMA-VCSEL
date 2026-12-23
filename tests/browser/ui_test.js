#!/usr/bin/env node
/* Automated browser test of the GAMMA-VCSEL user interface.
 *
 * Drives index.html in headless Chromium (Playwright) and checks, for every template and every tab, that the
 * page runs without script errors, that plots are drawn and their text does not overlap, that panels do not
 * overflow, and that no NaN / undefined values are shown; then it exercises the main workflows (editing and
 * undo, save / reopen, .vrt import, CSV exports, Tune cavity, DBR insert, Sweep, Gain & Current, roughness,
 * Design Notes, Materials) and repeats the layout checks at browser zoom levels from 80% to 150%.
 *
 * The engine is the repository's own Python package: tests/browser/server.py serves the site and answers the
 * engine calls, and pyodide_shim.js replaces Pyodide (pass --pyodide to load the real Pyodide from its CDN).
 *
 *   npm install playwright            # once (or use a global install: NODE_PATH=$(npm root -g))
 *   node tests/browser/ui_test.js     # all checks, about 3-5 minutes
 *   node tests/browser/ui_test.js --quick          # two templates only
 *   node tests/browser/ui_test.js --only=field,dbr # some tabs only
 *   PLOTLY_JS=/path/plotly.min.js node ...         # use a local Plotly (no network)
 *
 * Exit code 0 when every check passes; the failures are listed at the end. Screenshots of failures go to
 * tests/browser/out/ (ignored by git).
 */
"use strict";
const path = require("path");
const fs = require("fs");
const { spawn } = require("child_process");
const { chromium } = require("playwright");

const REPO = path.resolve(__dirname, "..", "..");
const OUT = path.join(__dirname, "out");
const args = process.argv.slice(2);
const opt = (k) => { const a = args.find((x) => x === `--${k}` || x.startsWith(`--${k}=`)); return a ? (a.includes("=") ? a.split("=")[1] : true) : null; };
const PORT = +(opt("port") || 8799);
const QUICK = !!opt("quick"), REAL_PYODIDE = !!opt("pyodide"), ONLY = opt("only") ? String(opt("only")).split(",") : null;
const URL0 = `http://127.0.0.1:${PORT}/index.html`;

const failures = [], notes = [];
let checks = 0;
function fail(where, what) { failures.push(`${where}: ${what}`); console.log(`  FAIL ${where}: ${what}`); }
function ok(cond, where, what) { checks++; if (!cond) fail(where, what); return !!cond; }
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

async function startServer() {
  const py = process.env.PYTHON || "python3";
  const srv = spawn(py, [path.join(__dirname, "server.py"), String(PORT)], { stdio: ["ignore", "pipe", "inherit"] });
  await new Promise((res, rej) => { srv.stdout.once("data", res); srv.once("exit", (c) => rej(new Error(`server exited (${c})`))); });
  return srv;
}

// wait until the page is idle: no busy indicator and no pending work for a moment
async function idle(p, extra = 150) {
  await p.waitForFunction(() => typeof BUSY !== "undefined" && BUSY.n === 0, null, { timeout: 120000 });
  await sleep(extra);
  await p.waitForFunction(() => BUSY.n === 0, null, { timeout: 120000 });
}

/* ---------- checks that run inside the page ---------- */
// For every visible plot in `root`: size, drawn data, and overlapping text (titles, tick labels, legend,
// annotations). For the panel: horizontal overflow, empty content, NaN / undefined shown.
function pageChecks(rootSel) {
  const out = [];
  const root = document.querySelector(rootSel);
  if (!root) return [`no element ${rootSel}`];
  const vis = (el) => !!(el.offsetParent || el.getClientRects().length) && getComputedStyle(el).visibility !== "hidden";
  // plots
  for (const gd of root.querySelectorAll(".js-plotly-plot")) {
    if (!vis(gd)) continue;
    const id = gd.id || "plot";
    const r = gd.getBoundingClientRect();
    if (r.width < 120 || r.height < 100) out.push(`${id} is ${Math.round(r.width)}×${Math.round(r.height)} px`);
    const pts = (gd.data || []).reduce((n, t) => n + (t.visible === false ? 0 : Math.max((t.x || []).length, (t.y || []).length, (t.z || []).length)), 0);
    if (!pts) out.push(`${id} has no data`);
    // text boxes by group; overlap between different groups is a defect
    const groups = [];
    const add = (sel, name) => gd.querySelectorAll(sel).forEach((el) => {
      if (!vis(el) || !el.textContent.trim()) return;
      const b = el.getBoundingClientRect(); if (b.width < 1 || b.height < 1) return;
      groups.push({ name, b, t: el.textContent.trim().slice(0, 30) });
    });
    add(".g-gtitle text", "title"); add(".g-xtitle text", "x title"); add(".g-ytitle text", "y title");
    add(".g-y2title text", "y2 title"); add(".xtick text", "x ticks"); add(".ytick text", "y ticks");
    add(".y2tick text", "y2 ticks"); add(".legend text", "legend"); add(".annotation text", "annotation");
    const ov = (a, b) => Math.max(0, Math.min(a.right, b.right) - Math.max(a.left, b.left)) * Math.max(0, Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top));
    const seen = new Set();
    for (let i = 0; i < groups.length; i++) for (let j = i + 1; j < groups.length; j++) {
      const A = groups[i], B = groups[j]; if (A.name === B.name) continue;
      const a = ov(A.b, B.b); const small = Math.min(A.b.width * A.b.height, B.b.width * B.b.height);
      if (a > 6 && a > 0.08 * small) {
        const k = `${A.name}|${B.name}`; if (seen.has(k)) continue; seen.add(k);
        out.push(`${id}: ${A.name} "${A.t}" overlaps ${B.name} "${B.t}"`);
      }
    }
    // text cut off at the plot edge
    for (const g of groups) if (g.b.left < r.left - 2 || g.b.right > r.right + 2 || g.b.top < r.top - 2 || g.b.bottom > r.bottom + 2) {
      out.push(`${id}: ${g.name} "${g.t}" runs outside the plot box`); break;
    }
  }
  // HTML legend / tables / KPI text overlap is rare; overflow is not
  if (root.scrollWidth > root.clientWidth + 2) out.push(`${rootSel} scrolls sideways (${root.scrollWidth} > ${root.clientWidth} px)`);
  const de = document.scrollingElement;
  if (de.scrollWidth > de.clientWidth + 2) out.push(`page scrolls sideways (${de.scrollWidth} > ${de.clientWidth} px)`);
  const txt = root.innerText || "";
  if (txt.trim().length < 15) out.push(`${rootSel} is (almost) empty`);
  const prose = /tab-(about|notes)/.test(rootSel);      // free text: "null" or "undefined" are ordinary words there
  const bad = prose ? null : txt.match(/(^|[\s(=:])(NaN|undefined|null|Infinity|\[object Object\])(?=[\s),;.]|$)/m);
  if (bad) out.push(`${rootSel} shows "${bad[2]}" near "${txt.slice(Math.max(0, bad.index - 40), bad.index + 20).replace(/\s+/g, " ")}"`);
  // controls that overlap one another (labels running into inputs at narrow widths)
  const ctr = [...root.querySelectorAll(".plot-opts label, .plot-opts button, .plot-opts select")].filter(vis).map((el) => el.getBoundingClientRect());
  for (let i = 0; i < ctr.length; i++) for (let j = i + 1; j < ctr.length; j++) {
    const a = ctr[i], b = ctr[j];
    const w = Math.min(a.right, b.right) - Math.max(a.left, b.left), h = Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top);
    const inside = (a.left >= b.left - 1 && a.right <= b.right + 1 && a.top >= b.top - 1 && a.bottom <= b.bottom + 1) || (b.left >= a.left - 1 && b.right <= a.right + 1 && b.top >= a.top - 1 && b.bottom <= a.bottom + 1);
    if (w > 3 && h > 3 && !inside) { out.push(`${rootSel}: two controls overlap`); i = ctr.length; break; }
  }
  return out;
}

async function checkArea(p, where, rootSel, shot) {
  const probs = await p.evaluate(pageChecks, rootSel);
  checks++;
  for (const m of probs) fail(where, m);
  if (probs.length && shot) { fs.mkdirSync(OUT, { recursive: true }); await p.screenshot({ path: path.join(OUT, `${shot}.png`) }).catch(() => {}); }
  return probs.length === 0;
}

async function errToast(p) {
  return p.evaluate(() => { const t = document.querySelector("#toast"); return t && /\bshow\b/.test(t.className) && /\berr\b/.test(t.className) ? t.textContent : ""; });
}
async function clearToast(p) { await p.evaluate(() => { const t = document.querySelector("#toast"); if (t) t.className = "toast"; }); }

async function loadTemplate(p, act) {
  await clearToast(p);
  await p.evaluate((a) => { window.__an = S.analysis; document.querySelector(`[data-act="${a}"]`).click(); }, act);
  // a template is fetched first, so wait for its own analysis (a new result object), then for the page to settle
  await p.waitForFunction(() => S.analysis !== window.__an || (S.design && !S.analysis), null, { timeout: 60000 }).catch(() => {});
  await idle(p, 300);
}
async function tab(p, name) { await p.click(`[data-tab="${name}"]`); await idle(p, 250); }

/* ---------- main ---------- */
(async () => {
  const srv = await startServer();
  const browser = await chromium.launch();
  const ctx = await browser.newContext({ viewport: { width: 1400, height: 860 }, acceptDownloads: true });
  const p = await ctx.newPage();
  const pageErrors = [];
  p.on("pageerror", (e) => pageErrors.push(e.message + " @ " + String(e.stack || "").split("\n").slice(1, 4).join(" < ")));
  p.on("console", (m) => { if (m.type() === "error" && !/favicon|ERR_|Failed to load resource/.test(m.text())) pageErrors.push("console: " + m.text()); });
  // plain downloads instead of the Save-as dialog, so the test can read the files
  await p.addInitScript(() => { try { delete window.showSaveFilePicker; window.showSaveFilePicker = undefined; } catch (_) { /* */ } });
  if (!REAL_PYODIDE) await p.route(/pyodide\.js/, (r) => r.fulfill({ path: path.join(__dirname, "pyodide_shim.js"), contentType: "application/javascript" }));
  if (process.env.PLOTLY_JS) await p.route(/plotly(\.min)?\.js/, (r) => r.fulfill({ path: process.env.PLOTLY_JS, contentType: "application/javascript" }));
  await p.route(/fonts\.(googleapis|gstatic)\.com/, (r) => (process.env.PLOTLY_JS ? r.fulfill({ body: "", contentType: "text/css" }) : r.continue()));

  const t0 = Date.now();
  await p.goto(URL0);
  await p.waitForSelector("#loading.hidden", { state: "attached", timeout: REAL_PYODIDE ? 240000 : 60000 });
  await idle(p, 500);
  ok(!pageErrors.length, "start-up", "script errors: " + pageErrors.join(" | "));
  pageErrors.length = 0;

  let tpls = await p.evaluate(() => [...document.querySelectorAll('[data-act^="tpl-"]')].map((e) => ({ act: e.dataset.act, name: e.textContent.trim() })));
  ok(tpls.length >= 10, "templates", `only ${tpls.length} templates in the menu`);
  if (QUICK) tpls = tpls.filter((t) => /gaas_980|gan_418/.test(t.act));
  const TABS = ["field", "refl", "dbr", "sweep", "results", "active", "aperture", "vecsel", "layers", "materials", "notes", "about"].filter((t) => !ONLY || ONLY.includes(t));

  /* 1. every template, every tab */
  console.log(`1. ${tpls.length} templates × ${TABS.length} tabs`);
  for (const t of tpls) {
    const where = t.act.replace("tpl-", "");
    await loadTemplate(p, t.act);
    const st = await p.evaluate(() => ({ name: S.design && S.design.name, a: S.analysis && S.analysis.results, lamD: S.design && S.design.design_wavelength, act: hasActive() }));
    ok(st.name, where, "no design loaded");
    if (st.act && ok(st.a, where, "no analysis result")) {
      ok(Number.isFinite(st.a.threshold_gain) && st.a.threshold_gain > 0, where, `threshold gain ${st.a.threshold_gain}`);
      ok(Math.abs(st.a.wavelength - st.lamD) < 0.03 * st.lamD, where, `lasing λ ${st.a.wavelength} far from λ_design ${st.lamD}`);
      ok(st.a.confinement > 0 && st.a.confinement < 1, where, `Γ = ${st.a.confinement}`);
    }
    const e = await errToast(p); ok(!e, where, `error message on load: ${e}`);
    await checkArea(p, `${where} / stack`, ".left", `stack_${where}`);
    for (const tb of TABS) {
      await tab(p, tb);
      await checkArea(p, `${where} / ${tb}`, `#tab-${tb}`, `${where}_${tb}`);
      const e2 = await errToast(p); ok(!e2, `${where} / ${tb}`, `error message: ${e2}`); if (e2) await clearToast(p);
    }
    await tab(p, "field");
    if (pageErrors.length) { fail(where, "script errors: " + pageErrors.join(" | ")); pageErrors.length = 0; }
  }

  /* 2. workflows on the 980 nm template */
  console.log("2. workflows");
  await loadTemplate(p, "tpl-gaas_980");
  const g0 = await p.evaluate(() => S.analysis.results.threshold_gain);

  // edit a thickness in the layer editor, then undo / redo
  {
    const w = "edit + undo";
    await p.click('[data-view="list"]').catch(() => {});
    await p.evaluate(() => { const r = document.querySelector('#stack .row[data-path="stack,1"]'); r && r.click(); });
    await idle(p);
    const inp = p.locator('input[data-f="thickness"]').first();
    if (ok(await inp.count(), w, "no thickness box in the layer editor")) {
      const v0 = +(await inp.inputValue());
      await inp.fill(String(v0 * 1.05)); await inp.dispatchEvent("change"); await p.click("#btn-run"); await idle(p, 300);
      const g1 = await p.evaluate(() => S.analysis.results.threshold_gain);
      ok(Math.abs(g1 - g0) > 1e-6, w, "changing a spacer thickness did not change g_th");
      await p.click("#btn-undo"); await p.click("#btn-run"); await idle(p, 300);
      const g2 = await p.evaluate(() => S.analysis.results.threshold_gain);
      ok(Math.abs(g2 - g0) < 1e-9 * g0, w, `undo did not restore g_th (${g2} vs ${g0})`);
      await p.click("#btn-redo"); await p.click("#btn-run"); await idle(p, 300);
      ok(Math.abs((await p.evaluate(() => S.analysis.results.threshold_gain)) - g1) < 1e-9 * g1, w, "redo did not restore the edit");
      await p.click("#btn-undo"); await p.click("#btn-run"); await idle(p, 300);
    }
    await p.keyboard.press("Escape");
  }

  // save, then reopen the saved file
  {
    const w = "save / reopen";
    const dl = p.waitForEvent("download", { timeout: 15000 }).catch(() => null);
    await p.evaluate(() => document.querySelector('[data-act="save"]').click());
    const d = await dl;
    if (ok(d, w, "Save design gave no file")) {
      const f = path.join(OUT, "saved.vcsel.json"); fs.mkdirSync(OUT, { recursive: true }); await d.saveAs(f);
      const saved = JSON.parse(fs.readFileSync(f, "utf8"));
      ok(saved.stack && saved.stack.length, w, "saved file has no stack");
      await loadTemplate(p, "tpl-gan_418_wpe");
      await p.setInputFiles("#file-input", f); await idle(p, 600);
      const g = await p.evaluate(() => S.analysis.results.threshold_gain);
      ok(Math.abs(g - g0) < 1e-9 * g0, w, `reopened design gives g_th ${g}, saved one ${g0}`);
    }
  }

  // every CSV export
  {
    const acts = await p.evaluate(() => [...new Set([...document.querySelectorAll('[data-act^="csv-"]')].map((b) => b.dataset.act))]);
    await tab(p, "refl");
    for (const a of acts) {
      const dl = p.waitForEvent("download", { timeout: 15000 }).catch(() => null);
      await p.evaluate((x) => document.querySelector(`[data-act="${x}"]`).click(), a);
      const d = await dl;
      if (ok(d, "export", `${a} gave no file`)) {
        const f = path.join(OUT, "export.tmp"); await d.saveAs(f);
        const txt = fs.readFileSync(f, "utf8");
        ok(txt.split("\n").length > 3, "export", `${a} file is nearly empty`);
        ok(!/\bNaN\b|undefined/.test(txt), "export", `${a} file contains NaN or undefined`);
      }
    }
    await tab(p, "field");
  }

  // .vrt import (the example files in the repository)
  for (const f of fs.readdirSync(path.join(REPO, "examples")).filter((x) => x.endsWith(".vrt"))) {
    await clearToast(p);
    await p.setInputFiles("#file-input", path.join(REPO, "examples", f)); await idle(p, 600);
    const a = await p.evaluate(() => S.analysis && S.analysis.results);
    ok(a && a.threshold_gain > 0, `import ${f}`, "no threshold after importing");
    await checkArea(p, `import ${f} / field`, "#tab-field", `vrt_${f}`);
  }

  // Tune cavity and Center wells keep the cavity on λ_design
  {
    await loadTemplate(p, "tpl-gaas_980");
    await p.evaluate(() => { S.design.design_wavelength = 975; document.querySelector("#design-lambda").value = 975; });
    await p.click("#btn-tune"); await idle(p, 400);
    const lam = await p.evaluate(() => S.analysis.results.wavelength);
    ok(Math.abs(lam - 975) < 0.05, "tune cavity", `cavity at ${lam} nm after tuning to 975 nm`);
    await p.click("#btn-undo"); await idle(p);
    await loadTemplate(p, "tpl-gaas_980");
    for (const [b, what] of [["#cw-enh", "max Γ_enh"], ["#cw-gth", "min g_th"]]) {
      await p.click("#btn-center"); await p.click(b); await idle(p, 400);
      const e = await errToast(p); ok(!e, `center wells (${what})`, e);
      ok(Math.abs((await p.evaluate(() => S.analysis.results.wavelength)) - 980) < 0.05, `center wells (${what})`, "cavity moved off 980 nm");
      await clearToast(p);
    }
  }

  // DBR tab: inserting the unedited mirror changes nothing
  {
    await loadTemplate(p, "tpl-gaas_980");
    await tab(p, "dbr");
    const before = await p.evaluate(() => designJSON());
    await p.click("#btn-dbr-insert"); await idle(p, 300);
    ok((await p.evaluate(() => designJSON())) === before, "DBR insert", "inserting the unedited DBR changed the design");
  }

  // Sweep: 5 points of the top-DBR pairs
  {
    await tab(p, "sweep");
    await p.fill("#sw-n", "5"); await p.dispatchEvent("#sw-n", "change");
    await p.click("#sw-run");
    await p.waitForFunction(() => SW && SW.data && !SW.running, null, { timeout: 120000 }).catch(() => {});
    await idle(p, 300);
    // the plot is redrawn after the last point; give it a moment
    await p.waitForFunction(() => { const el = document.querySelector("#plot-sweep"); return el.data && Math.max(...el.data.map((t) => (t.x || []).length)) >= 5; }, null, { timeout: 10000 }).catch(() => {});
    const n = await p.evaluate(() => { const el = document.querySelector("#plot-sweep"); return el.data ? Math.max(...el.data.map((t) => (t.x || []).length)) : 0; });
    const info = await p.evaluate(() => JSON.stringify((document.querySelector("#plot-sweep").data || []).map((t) => [t.name, t.x, t.y])).slice(0, 600));
    ok(n >= 5, "sweep", `sweep plot has ${n} points, expected 5: ${info}`);
    await checkArea(p, "sweep (run)", "#tab-sweep", "sweep_run");
  }

  // Gain & Current: on, aperture, every plot view and both Γ models; then off again
  {
    await tab(p, "active");
    await p.check("#ar-on"); await idle(p, 300);
    await p.fill("#ar-d", "10"); await p.press("#ar-d", "Enter"); await idle(p, 300);
    const am = await p.evaluate(() => S.analysis.results.active_model);
    if (ok(am && am.threshold && am.threshold.I_th_mA > 0, "gain & current", "no threshold current")) {
      ok(am.wells && am.wells.thresholds.length >= 7, "gain & current", "no wells comparison");
    }
    for (const v of ["modal", "material", "single"]) for (const m of ["rolloff", "linear"]) {
      await p.selectOption("#ar-gview", v); await p.selectOption("#ar-gmodel", m).catch(() => {}); await idle(p, 300);
      await checkArea(p, `gain & current (${v}, ${m})`, "#tab-active", `ar_${v}_${m}`);
    }
    await p.selectOption("#ar-route", "N"); await idle(p, 300);
    await checkArea(p, "gain & current (N route, no A B C)", "#tab-active", "ar_N");
    await p.selectOption("#ar-route", "J"); await idle(p, 300);
    await p.uncheck("#ar-on"); await idle(p, 300);
    ok(Math.abs((await p.evaluate(() => S.analysis.results.threshold_gain)) - g0) < 1e-9 * g0, "gain & current", "turning the tab on/off changed g_th");
  }

  // interface roughness on raises g_th; off restores it
  {
    await tab(p, "results");
    await p.check("#rg-on"); await p.fill("#rg-sigma", "2"); await p.dispatchEvent("#rg-sigma", "change"); await p.click("#btn-run"); await idle(p, 300);
    const r = await p.evaluate(() => S.analysis.results);
    ok(r.threshold_gain > g0 && r.alpha_scatter > 0, "roughness", `σ = 2 nm: g_th ${r.threshold_gain} (smooth ${g0}), α_scatter ${r.alpha_scatter}`);
    await checkArea(p, "results (roughness on)", "#tab-results", "rough_on");
    await p.uncheck("#rg-on"); await p.click("#btn-run"); await idle(p, 300);
    ok(Math.abs((await p.evaluate(() => S.analysis.results.threshold_gain)) - g0) < 1e-9 * g0, "roughness", "turning roughness off did not restore g_th");
  }

  // Aperture (Phase 2 Stage A): 850 nm template, both oxide layers as an oxide aperture, every aperture type,
  // both lateral-index options; the 1D results must not change
  {
    await loadTemplate(p, "tpl-gaas_850_hs");
    const g850 = await p.evaluate(() => S.analysis.results.threshold_gain);
    await tab(p, "aperture");
    await checkArea(p, "aperture (off)", "#tab-aperture", "ap_off");
    for (let k = 0; k < 2; k++) {
      const id = await p.evaluate(() => apLeaves().find((x) => /oxide aperture/.test(x.L.name) && !x.L.aperture).L._id);
      await p.selectOption("#ap-add", String(id)); await idle(p, 400);
    }
    let r = await p.evaluate(() => AP.res), apErr = await p.evaluate(() => AP.err);
    if (ok(r && r.guiding === "guiding" && r.modes.length >= 1, "aperture", `oxide: ${JSON.stringify({ g: r && r.guiding, n: r && r.modes.length, e: apErr })}`)) {
      ok(r.modes[0].name === "LP01" && r.dlambda > 0 && r.V > 0 && r.vs_diameter, "aperture", "oxide: missing LP01 / V / curves");
    }
    await checkArea(p, "aperture (oxide)", "#tab-aperture", "ap_oxide");
    {
      // tapered oxide: graded modes, the taper drawn as a wedge, and blank taper = abrupt again
      const ti = '#ap-layers input[data-k="taper.length_um"]';
      await p.fill(ti, "1.5"); await p.press(ti, "Enter"); await idle(p, 600);
      const t = await p.evaluate(() => ({ e: AP.err, t: AP.res && AP.res.taper && AP.res.taper.length_um, n: AP.res && AP.res.modes.length, g: AP.res && AP.res.modes[0] && AP.res.modes[0].u, w: !!document.querySelector("#ap-xsec svg polygon title") && [...document.querySelectorAll("#ap-xsec svg polygon title")].some((x) => /taper/.test(x.textContent)), vd: !!(AP.res && AP.res.vs_diameter) }));
      ok(!t.e && t.t === 1.5 && t.n >= 1 && t.g == null && t.w && t.vd, "aperture", `taper: ${JSON.stringify(t)}`);
      await p.fill(ti, ""); await p.press(ti, "Enter"); await idle(p, 600);
      ok(await p.evaluate(() => !AP.res.taper && apLeaves().filter((x) => x.L.aperture).every((x) => !x.L.aperture.taper)), "aperture", "blank taper did not restore the abrupt aperture");
    }
    {
      // mesa sidewall: a third region, the power at the wall per mode, the wall drawn; a BCB-like fill; off again
      await p.check("#ap-mesa-on"); await p.fill("#ap-mesa-d", "8"); await p.press("#ap-mesa-d", "Enter"); await idle(p, 400);
      await p.fill("#ap-mesa-dep", "4"); await p.press("#ap-mesa-dep", "Enter"); await idle(p, 800);
      const m = await p.evaluate(() => ({ e: AP.err, d: AP.res && AP.res.mesa && AP.res.mesa.d_eps, pw: AP.res && AP.res.modes[0] && AP.res.modes[0].p_wall,
        th: [...document.querySelectorAll("#ap-out th")].some((x) => /beyond the wall/.test(x.textContent)), sec: /Mesa sidewall/.test(document.getElementById("ap-out").textContent),
        wall: [...document.querySelectorAll("#ap-xsec svg polyline title")].some((x) => /mesa wall/.test(x.textContent)), dm: /Dmesa = 8/.test(document.querySelector("#ap-xsec svg").textContent.replace(/\s/g, "").replace("Dmesa", "Dmesa ").replace(/ /g, "")) || /mesa/.test(document.querySelector("#ap-xsec svg").textContent) }));
      ok(!m.e && m.d < 0 && m.pw > 0 && m.th && m.sec && m.wall && m.dm, "aperture", `mesa: ${JSON.stringify(m)}`);
      ok(await p.evaluate(() => [...document.querySelectorAll("#ap-xsec svg polyline title")].some((x) => /^LP01$/.test(x.textContent))), "aperture", "cross-section should overlay the lateral mode LP01");
      await p.selectOption('#ap-mesa-fill select[data-k="fill.material"]', "__fixed"); await idle(p, 800);
      const b = await p.evaluate(() => ({ e: AP.err, n: S.design.aperture.mesa.fill.n_real, d: AP.res && AP.res.mesa && AP.res.mesa.d_eps }));
      ok(!b.e && b.n === 1.54 && b.d > m.d && b.d < 0, "aperture", `mesa fill n = 1.54: ${JSON.stringify(b)}`);
      // sidewall roughness: off while sigma is blank; sigma + Lc add a loss column; blank again removes it
      ok(await p.evaluate(() => !(AP.res.mesa && AP.res.mesa.roughness) && ![...document.querySelectorAll("#ap-out th")].some((x) => /Sidewall loss/.test(x.textContent))), "aperture", "sidewall roughness should be off while σ is blank");
      await p.fill("#ap-mesa-lc", "50"); await p.press("#ap-mesa-lc", "Enter"); await p.fill("#ap-mesa-sig", "5"); await p.press("#ap-mesa-sig", "Enter"); await idle(p, 1000);
      const rg = await p.evaluate(() => ({ e: AP.err, r: AP.res && AP.res.mesa && AP.res.mesa.roughness, a: AP.res && AP.res.modes[0] && AP.res.modes[0].alpha_rough,
        th: [...document.querySelectorAll("#ap-out th")].some((x) => /Sidewall loss/.test(x.textContent)), saved: JSON.stringify(S.design.aperture.mesa.roughness) }));
      ok(!rg.e && rg.r && rg.r.sigma_nm === 5 && rg.r.lc_nm === 50 && rg.a > 0 && rg.th && rg.saved === '{"sigma_nm":5,"lc_nm":50}', "aperture", `sidewall roughness: ${JSON.stringify(rg)}`);
      await p.fill("#ap-mesa-sig", ""); await p.press("#ap-mesa-sig", "Enter"); await idle(p, 1000);
      ok(await p.evaluate(() => !AP.err && !(AP.res.mesa && AP.res.mesa.roughness) && !(AP.res.modes[0] && "alpha_rough" in AP.res.modes[0])), "aperture", "blank σ should turn sidewall roughness off");
      await p.fill("#ap-mesa-lc", ""); await p.press("#ap-mesa-lc", "Enter"); await idle(p, 600);
      await checkArea(p, "aperture (mesa)", "#tab-aperture", "ap_mesa");
      await p.uncheck("#ap-mesa-on"); await idle(p, 600);
      ok(await p.evaluate(() => !AP.res.mesa && !AP.err && S.design.aperture.mesa && S.design.aperture.mesa.enabled === false && S.design.aperture.mesa.diameter_um === 8), "aperture", "mesa off did not restore the open cladding (or lost the mesa settings)");
    }
    {
      // optional full solver (aperture-edge loss): off by default, adds a per-mode table when ticked, off again
      ok(await p.evaluate(() => !S.design.aperture.full_solver && !(AP.res && AP.res.full)), "aperture", "full solver should be off by default");
      await p.evaluate(() => { window.__apr = AP.res; });
      await p.fill("#ap-full-n", "1"); await p.press("#ap-full-n", "Enter"); await p.check("#ap-full"); await idle(p, 1500);
      ok(await p.evaluate(() => AP.res === window.__apr), "aperture", "changing the full-solver settings must not re-run Stage A");
      { await p.evaluate(() => { window.__an1 = S.analysis; }); const d0 = await p.inputValue("#ap-d");
        await p.fill("#ap-d", String(+d0 + 1)); await p.press("#ap-d", "Enter"); await idle(p, 1200);
        ok(await p.evaluate(() => S.analysis === window.__an1 && !!AP.res), "aperture", "an aperture edit must re-solve the aperture only, not the 1D analysis");
        await p.fill("#ap-d", d0); await p.press("#ap-d", "Enter"); await idle(p, 1200); }
      ok(await p.evaluate(() => !(AP.res && AP.res.full) && !AP.full && !!document.getElementById("ap-full-run")), "aperture", "ticking Full solver must not start a solve, only offer the Run button");
      await p.click("#ap-full-go"); await idle(p, 1000);
      for (let k = 0; k < 60 && !(await p.evaluate(() => AP.res && AP.res.full)); k++) await p.waitForTimeout(500);
      const f = await p.evaluate(() => ({ e: AP.err, full: !!(AP.res && AP.res.full), m: AP.res && AP.res.modes[0] && { l: AP.res.modes[0].lambda_full, g: AP.res.modes[0].gth_full, g0: AP.res.modes[0].gth, a: AP.res.modes[0].alpha_edge },
        tbl: /Full solution/.test(document.getElementById("ap-out").textContent), saved: S.design.aperture.full_solver === true && S.design.aperture.full_modes === 1 }));
      ok(await p.evaluate(() => /Done in/.test(document.getElementById("ap-full-status").textContent)), "aperture", "full solver status should say Done after a background run");
      ok(!f.e && f.full && f.m && f.m.l > 0 && f.m.g > 0 && Math.abs(f.m.g - f.m.g0) / f.m.g0 < 0.5 && f.tbl && f.saved, "aperture", `full solver: ${JSON.stringify(f)}`);
      { const d0 = await p.inputValue("#ap-d"); await p.fill("#ap-d", String(+d0 + 0.5)); await p.press("#ap-d", "Enter"); await idle(p, 1200);
        ok(await p.evaluate(() => !(AP.res && AP.res.full) && !!document.getElementById("ap-full-run") && getComputedStyle(document.getElementById("ap-full-go")).display !== "none"), "aperture", "after an edit the full solver should offer a Run button, not re-run");
        await p.click("#ap-full-go"); for (let k = 0; k < 60 && !(await p.evaluate(() => AP.res && AP.res.full)); k++) await p.waitForTimeout(500);
        ok(await p.evaluate(() => !!(AP.res && AP.res.full)), "aperture", "the Run full solver button did not run it");
        await p.fill("#ap-d", d0); await p.press("#ap-d", "Enter"); await idle(p, 1200); }
      await p.uncheck("#ap-full"); await idle(p, 800);
      ok(await p.evaluate(() => !S.design.aperture.full_solver && !(AP.res && AP.res.full) && !/Full solution/.test(document.getElementById("ap-out").textContent)), "aperture", "full solver off did not remove the full-solution table");
    }
    ok(await p.evaluate(() => { const h = document.getElementById("ap-xsec"), svg = h && h.querySelector("svg"); return h.style.display !== "none" && svg && svg.querySelectorAll('polygon[stroke="#c92a2a"]').length >= 2 && /D = /.test(svg.textContent) && svg.querySelector("pattern#xsox"); }), "aperture", "cross-section missing, or no outlined aperture layer / diameter label");
    {
      // outside thickness: 0 is allowed (layer absent outside), and "same as inside" restores the default
      const thk = '#ap-layers input[data-k="clad_thickness_nm"]';
      await p.fill(thk, "0"); await p.press(thk, "Enter"); await idle(p, 400);
      const z = await p.evaluate(() => ({ e: AP.err, g: AP.res && AP.res.guiding, t: apLeaves().filter((x) => x.L.aperture).map((x) => x.L.aperture.clad_thickness_nm) }));
      ok(!z.e && z.g && z.t[0] === 0, "aperture", `outside thickness 0: ${JSON.stringify(z)}`);
      ok(await p.locator('#ap-layers [data-act="same"]').count() >= 1, "aperture", "no 'same as inside' button after a thickness is set");
      await p.locator('#ap-layers [data-act="same"]').first().click(); await idle(p, 400);
      const back = await p.evaluate(() => ({ t: apLeaves().filter((x) => x.L.aperture)[0].L.aperture.clad_thickness_nm, v: document.querySelector('#ap-layers input[data-k="clad_thickness_nm"]').value, dl: AP.res && AP.res.dlambda }));
      ok(back.t === undefined && back.v === "" && Math.abs(back.dl - r.dlambda) < 1e-9, "aperture", `'same as inside' did not restore the thickness: ${JSON.stringify(back)}`);
    }
    for (const kind of ["air_gap", "tj_etched", "tj_regrown", "dielectric", "custom", "oxide"]) {
      await p.evaluate((k) => { const sel = document.querySelector('#ap-layers select[data-k="kind"]'); sel.value = k; sel.dispatchEvent(new Event("change")); }, kind);
      await idle(p, 400);
      const e = await errToast(p); ok(!e, `aperture (${kind})`, e); if (e) await clearToast(p);
      // Stage A warnings stay in the results (they are not an error toast)
      const wv = await p.evaluate(() => { const w = (AP.res && AP.res.warnings) || []; const t = document.getElementById("tab-aperture").innerText; return w.every((x) => t.includes(x.slice(0, 40))); });
      ok(wv, `aperture (${kind})`, "a Stage A warning is not shown in the results");
      await checkArea(p, `aperture (${kind})`, "#tab-aperture", `ap_${kind}`);
    }
    // oxide with a custom cladding index (n, k): n = 1.6 must give a slightly smaller step than AlOx (n ~ 1.56)
    const dlAlOx = await p.evaluate(() => AP.res && AP.res.dlambda);
    const setK = async (k, v) => { await p.evaluate(([k, v]) => { const el = document.querySelector(`#ap-layers [data-k="${k}"]`); el.value = v; el.dispatchEvent(new Event("change")); }, [k, v]); await idle(p, 400); };
    await setK("clad_material.material", "__fixed");
    await setK("clad_material.n_real", "1.6");
    r = await p.evaluate(() => AP.res);
    ok(r && r.dlambda > 0 && r.dlambda < dlAlOx && !(await errToast(p)), "aperture", `oxide custom index: Δλ ${r && r.dlambda} vs AlOx ${dlAlOx}`);
    await checkArea(p, "aperture (oxide custom n, k)", "#tab-aperture", "ap_oxide_nk");
    ok(!(await p.evaluate(() => !!document.querySelector('#ap-layers option[value="Generic"]'))), "aperture", "Generic (fixed index) offered as an aperture material");
    await setK("clad_material.material", "AlOx");
    // custom: "replaced by" works at once with the material the menu shows (Air)
    await setK("kind", "custom"); await setK("clad", "replace");
    ok(!(await p.evaluate(() => AP.err)) && (await p.evaluate(() => AP.res && AP.res.dn_eff)) != null, "aperture", "custom 'replaced by' without picking a material gives an error");
    {
      // anti-guided aperture (a higher index outside): leaky modes with a lateral-leakage column, curves still drawn
      // every aperture layer: custom, cladding replaced by n = 3.6 (above the AlGaAs it replaces)
      const setAll = async (k, v) => { for (let i = 0; i < (await p.locator(`#ap-layers [data-k="${k}"]`).count()); i++) { await p.evaluate(([k, v, i]) => { const el = document.querySelectorAll(`#ap-layers [data-k="${k}"]`)[i]; el.value = v; el.dispatchEvent(new Event("change")); }, [k, v, i]); await idle(p, 400); } };
      await setAll("kind", "custom"); await setAll("clad", "replace"); await setAll("clad_material.material", "__fixed"); await setAll("clad_material.n_real", "3.6");
      const d0 = await p.inputValue("#ap-d"); await p.fill("#ap-d", "20"); await p.press("#ap-d", "Enter"); await idle(p, 1500);
      const a = await p.evaluate(() => ({ e: AP.err, g: AP.res && AP.res.guiding, n: AP.res && AP.res.modes.length, lk: AP.res && AP.res.modes.every((m) => m.leaky && m.alpha_leak > 0),
        th: [...document.querySelectorAll("#ap-out th")].some((x) => /Lateral leakage/.test(x.textContent)), note: /leaky/.test(document.getElementById("ap-out").textContent),
        old: /comes in Stage B/.test(document.getElementById("ap-out").textContent), vd: !!(AP.res && AP.res.vs_diameter && AP.res.vs_diameter.lambda.LP01.some((y) => y != null)) }));
      ok(!a.e && a.g === "anti-guiding" && a.n >= 1 && a.lk && a.th && a.note && !a.old && a.vd, "aperture", `anti-guided leaky modes: ${JSON.stringify(a)}`);
      await checkArea(p, "aperture (anti-guided, leaky)", "#tab-aperture", "ap_leaky");
      await p.fill("#ap-d", d0); await p.press("#ap-d", "Enter"); await idle(p, 800);
      await setAll("kind", "oxide");
    }
    await setK("kind", "oxide");
    await p.selectOption("#ap-disp", "hadley"); await idle(p, 400);
    r = await p.evaluate(() => AP.res);
    ok(r && r.dispersion === "hadley" && Math.abs(r.dn_eff - r.dn_hadley) < 0.02 * Math.abs(r.dn_hadley), "aperture", "Hadley option: Δn_eff differs from n̄Δλ/λ");
    await p.selectOption("#ap-disp", "dispersive"); await idle(p, 300);
    await p.selectOption("#ap-mode", "1").catch(() => {}); await idle(p, 300);
    await checkArea(p, "aperture (LP11 map)", "#tab-aperture", "ap_lp11");
    // 3D view and line cut of the selected mode; clicking the map moves the cut
    ok(await p.evaluate(() => { const g = document.getElementById("plot-ap-3d"); return !!(g.data && g.data[0].type === "surface" && g.data[0].z.length > 10); }), "aperture", "3D mode plot missing");
    // 3D: the wheel scrolls the page (no scroll zoom); the toolbar zooms and resets the camera
    ok(await p.evaluate(() => document.getElementById("plot-ap-3d")._context.scrollZoom === false), "aperture", "3D plot still zooms with the mouse wheel");
    const eye0 = await p.evaluate(() => document.getElementById("plot-ap-3d")._fullLayout.scene.camera.eye.x);
    await p.evaluate(() => document.querySelector('#plot-ap-3d').previousElementSibling.querySelector('[data-pb="in"]').click()); await idle(p, 300);
    const eye1 = await p.evaluate(() => document.getElementById("plot-ap-3d")._fullLayout.scene.camera.eye.x);
    await p.evaluate(() => document.querySelector('#plot-ap-3d').previousElementSibling.querySelector('[data-pb="reset"]').click()); await idle(p, 300);
    const eye2 = await p.evaluate(() => document.getElementById("plot-ap-3d")._fullLayout.scene.camera.eye.x);
    ok(Math.abs(eye1 - 0.8 * eye0) < 1e-6 && Math.abs(eye2 - eye0) < 1e-6, "aperture", `3D zoom/reset buttons: eye ${eye0} → ${eye1} → ${eye2}`);
    // the mouse wheel over the 3D plot scrolls the page
    {
      await p.locator("#plot-ap-3d").scrollIntoViewIfNeeded(); await sleep(200);
      const b3 = await p.locator("#plot-ap-3d").boundingBox();
      const sc = () => p.evaluate(() => { let e = document.getElementById("plot-ap-3d"); while (e && !(e.scrollHeight > e.clientHeight + 2 && /auto|scroll/.test(getComputedStyle(e).overflowY))) e = e.parentElement; return e ? e.scrollTop : document.scrollingElement.scrollTop; });
      await p.mouse.move(b3.x + b3.width / 2, b3.y + b3.height / 2);
      const s0 = await sc(); await p.mouse.wheel(0, 250); await sleep(400); const s1 = await sc();
      ok(Math.abs(s1 - s0) > 50, "aperture", `mouse wheel over the 3D plot did not scroll the page (${s0} → ${s1})`);
    }
    // 2D map: compact figure, color bar right beside the square map
    ok(await p.evaluate(() => {
      const g = document.getElementById("plot-ap-map"), L = g._fullLayout, cb = g.querySelector(".colorbar");
      const plotRight = g.querySelector(".nsewdrag").getBoundingClientRect().right;
      return L.width <= g.parentElement.clientWidth + 1 && cb && cb.getBoundingClientRect().left - plotRight < 30;
    }), "aperture", "2D map: color bar not next to the map, or figure wider than the panel");
    ok(await p.evaluate(() => { const g = document.getElementById("plot-ap-radial"); return g._fullLayout.showlegend && g.data.every((t) => /<sub>/.test(t.name)); }), "aperture", "radial plot has no mode legend with subscripts");
    ok(await p.evaluate(() => document.getElementById("plot-ap-vsd")._fullLayout.showlegend), "aperture", "mode-versus-diameter plot has no legend");
    ok(await p.evaluate(() => { const t = document.body.innerText; return /Core stack \(1D\)/.test(t) && /Cladding stack \(1D\)/.test(t) && /Photon lifetime τp \(cold, ps\)|Photon lifetime τ\s*p\s*\(cold, ps\)/.test(t); }), "aperture", "stack column labels or per-mode lifetime column missing");
    let cut = await p.evaluate(() => { const g = document.getElementById("plot-ap-cut"); return g.data && g.data[0].y; });
    ok(cut && cut.length > 100 && Math.max(...cut) > 0.3, "aperture", "line cut missing or empty");
    await p.locator("#plot-ap-map").scrollIntoViewIfNeeded();
    const mb = await p.locator("#plot-ap-map .nsewdrag").first().boundingBox();
    await p.mouse.move(mb.x + mb.width / 2, mb.y + mb.height * 0.3); await sleep(200);
    await p.mouse.click(mb.x + mb.width / 2, mb.y + mb.height * 0.3); await idle(p, 300);
    ok(await p.evaluate(() => AP.cut.dir === "h" && AP.cut.pos > 0.1 && Math.abs(+document.getElementById("ap-cut-pos").value - AP.cut.pos) < 1e-9), "aperture", "clicking the map did not move the line cut");
    await p.selectOption("#ap-cut-dir", "a"); await p.fill("#ap-cut-pos", "90"); await p.press("#ap-cut-pos", "Enter"); await idle(p, 300);
    // LP11 (cos² lφ) is zero along φ = 90°
    cut = await p.evaluate(() => document.getElementById("plot-ap-cut").data[0].y);
    ok(Math.max(...cut) < 1e-6, "aperture", `LP11 cut at φ = 90° should be zero (max ${Math.max(...cut)})`);
    await checkArea(p, "aperture (3D + cut)", "#tab-aperture", "ap_cut");
    await p.selectOption("#ap-cut-dir", "v"); await idle(p, 200);
    ok(await p.evaluate(() => AP.cut.pos === 0 && document.getElementById("ap-cut-pos").value === "0"), "aperture", "switching the line-cut direction did not reset the position to 0");
    await p.selectOption("#ap-cut-dir", "h"); await idle(p, 200);
    const [dl] = await Promise.all([p.waitForEvent("download", { timeout: 15000 }).catch(() => null), p.click("#ap-csv")]);
    ok(dl, "aperture", "CSV export did not download");
    ok(Math.abs((await p.evaluate(() => S.analysis.results.threshold_gain)) - g850) < 1e-9 * g850, "aperture", "the aperture model changed the 1D g_th");
    // saved with the design and restored
    const saved = await p.evaluate(() => designJSON());
    ok(/"aperture":\{"kind":"oxide"/.test(saved) && /"diameter_um":5/.test(saved), "aperture", "aperture settings not in the saved design");
    await p.uncheck("#ap-on"); await idle(p, 300);
    await checkArea(p, "aperture (off again)", "#tab-aperture", "ap_off2");
  }

  // VECSEL (Stage D): published template, every cavity layout, drag-and-drop chip editing, undo, save;
  // the VCSEL results on the other tabs must not change
  {
    await loadTemplate(p, "tpl-gaas_980");
    const g980 = await p.evaluate(() => S.analysis.results.threshold_gain);
    await tab(p, "vecsel");
    ok(await p.evaluate(() => !vxV() && /No VECSEL/.test(document.getElementById("vx-out").textContent)), "vecsel", "a VCSEL template should open with no VECSEL and say so");
    await checkArea(p, "vecsel (empty)", "#tab-vecsel", "vx_empty");
    const solved = async () => { await p.waitForFunction(() => VX.res || VX.err, null, { timeout: 120000 }); await idle(p, 300); };
    await p.selectOption("#vx-tpl", "kuz1999"); await idle(p, 600); await solved();
    let r = await p.evaluate(() => ({ e: VX.err, l: VX.res && VX.res.threshold.lasing_nm, g: VX.res && VX.res.threshold.g_eff_th_cm,
      gz: VX.res && VX.res.chip.gamma_z_design, w: VX.res && VX.res.spot_chip_um.tangential, plots: ["plot-vx-refl", "plot-vx-gth", "plot-vx-field", "plot-vx-beam", "plot-vx-gdd"].filter((id) => document.getElementById(id).data).length }));
    ok(!r.e && Math.abs(r.l - 980) < 2 && r.g > 600 && r.g < 760 && Math.abs(r.gz - 2) < 0.05 && Math.abs(2 * r.w - 112) < 6 && r.plots === 5, "vecsel", `Kuznetsov 1999 template: ${JSON.stringify(r)}`);
    await checkArea(p, "vecsel (Kuznetsov 1999)", "#tab-vecsel", "vx_kuz");
    // the left column edits the chip on this tab; VCSEL-only toolbar controls hide; Analyze solves the VECSEL
    const vis = (sel) => { const e = document.querySelector(sel); return !!e && e.offsetParent !== null; };
    r = await p.evaluate((f) => { const v = new Function("sel", "return (" + f + ")(sel)"); return { stack: v("#stack-panel") || v(".stack-panel"), side: v("#vx-side"), props: v("#vx-side-props"), tune: v("#btn-tune"), lam: v("#design-lambda"), name: document.getElementById("vx-chip-name").textContent, foot: document.getElementById("vx-foot").textContent }; }, vis.toString());
    ok(!r.stack && r.side && r.props && !r.tune && !r.lam && /Kuznetsov/.test(r.name) && /layers/.test(r.foot), "vecsel", `left column shows the chip: ${JSON.stringify(r)}`);
    await p.evaluate(() => { window.__vxOld = VX.res; window.__g = S.analysis.results.threshold_gain; });
    await p.click("#btn-run"); await idle(p, 600); await solved();
    ok(await p.evaluate(() => VX.res && VX.res !== window.__vxOld && S.analysis.results.threshold_gain === window.__g), "vecsel", "Analyze on the VECSEL tab did not re-solve the VECSEL (or changed the VCSEL)");
    await tab(p, "field");
    r = await p.evaluate((f) => { const v = new Function("sel", "return (" + f + ")(sel)"); return { stack: v(".stack-panel"), side: v("#vx-side"), tune: v("#btn-tune") }; }, vis.toString());
    ok(r.stack && !r.side && r.tune, "vecsel", `leaving the VECSEL tab restores the VCSEL stack: ${JSON.stringify(r)}`);
    await tab(p, "vecsel"); await idle(p, 300);
    for (const lay of ["v_end", "v_fold", "membrane", "linear"]) {
      await p.selectOption("#vx-layout", lay); await idle(p, 600); await solved();
      const q = await p.evaluate(() => ({ e: VX.err, st: VX.res && VX.res.cavity.stable, lay: VX.res && VX.res.layout, shown: (VX.res.warnings || []).every((w) => document.getElementById("vx-out").textContent.includes(w.slice(0, 40))) }));
      ok(!q.e && q.st && q.lay === lay && q.shown, `vecsel (${lay})`, JSON.stringify(q));
      const e = await errToast(p); ok(!e, `vecsel (${lay})`, e); if (e) await clearToast(p);
      await checkArea(p, `vecsel (${lay})`, "#tab-vecsel", `vx_${lay}`);
    }
    // drag a heat spreader onto the chip's cavity side, then move a layer by dragging; undo both
    const before = await p.evaluate(() => JSON.stringify(stripIds(vxChip().stack)));
    await p.dragAndDrop('#vx-stack .chip[data-tpl="spreader"]', '#vx-stack .dg-bnd[data-path="top"]'); await idle(p, 600); await solved();
    let d = await p.evaluate(() => ({ n0: vxChip().stack[0].name, m: vxChip().stack[0].material, sel: VX.sel.join(","), e: VX.err, g: VX.res && VX.res.threshold.g_eff_th_cm }));
    ok(d.m === "Diamond" && d.sel === "stack,0" && !d.e && d.g > 0, "vecsel", `drag a heat spreader in: ${JSON.stringify(d)}`);
    await p.evaluate(() => document.getElementById("vx-stack").scrollIntoView({ block: "start" })); await idle(p, 100);   // source and target both in view
    await p.dragAndDrop('#vx-stack .dg-layer[data-path="stack,0"]', '#vx-stack .dg-bnd[data-path="sub"]'); await idle(p, 600);
    d = await p.evaluate(() => { const st = vxChip().stack; return { last: st[st.length - 1].material, first: st[0].material }; });
    ok(d.last === "Diamond" && d.first !== "Diamond", "vecsel", `drag a layer to the back: ${JSON.stringify(d)}`);
    await p.click("#btn-undo"); await idle(p, 300); await p.click("#btn-undo"); await idle(p, 600);
    ok(await p.evaluate((b) => JSON.stringify(stripIds(vxChip().stack)) === b, before), "vecsel", "undo did not restore the chip after two drags");
    // edit a layer in the property form (QW thickness 8 → 9 nm changes Γz), and the main stack is untouched
    const main0 = await p.evaluate(() => JSON.stringify(stripIds(S.design.stack)));
    await p.evaluate(() => vxSelect(["stack", 3, 0])); await idle(p, 200);
    await p.fill('#vx-props input[data-f="thickness"]', "9"); await p.press('#vx-props input[data-f="thickness"]', "Enter"); await idle(p, 600); await solved();
    d = await p.evaluate(() => ({ t: vxChip().stack[3].children[0].thickness, w: VX.res && VX.res.chip.well_nm }));
    ok(d.t === 9 && Math.abs(d.w - 14 * 9) < 1e-6, "vecsel", `property form edit: ${JSON.stringify(d)}`);
    ok(await p.evaluate((m) => JSON.stringify(stripIds(S.design.stack)) === m, main0), "vecsel", "a chip edit changed the main stack");
    // a drag from the main stack's palette must not land in the chip
    await p.click('[data-view="diagram"]').catch(() => {});
    const n1 = await p.evaluate(() => vxChip().stack.length);
    await p.evaluate(() => { const c = document.querySelector('#stack-diagram .chip[data-tpl="layer"]'); const dt = new DataTransfer(); c.dispatchEvent(new DragEvent("dragstart", { bubbles: true, dataTransfer: dt })); const t = document.querySelector('#vx-stack .dg-bnd[data-path="sub"]'); t.dispatchEvent(new DragEvent("drop", { bubbles: true, dataTransfer: dt, clientY: t.getBoundingClientRect().top + 2 })); c.dispatchEvent(new DragEvent("dragend", { bubbles: true, dataTransfer: dt })); });
    await idle(p, 300);
    ok(await p.evaluate((n) => vxChip().stack.length === n, n1), "vecsel", "a block dragged from the main stack's palette was dropped into the chip");
    const [dl] = await Promise.all([p.waitForEvent("download", { timeout: 15000 }).catch(() => null), p.click("#vx-csv")]);
    ok(dl, "vecsel", "CSV export did not download");
    ok(Math.abs((await p.evaluate(() => S.analysis.results.threshold_gain)) - g980) < 1e-9 * g980, "vecsel", "the VECSEL tab changed the VCSEL g_th");
    const saved = await p.evaluate(() => JSON.parse(designJSON()));
    ok(saved.vecsel && saved.vecsel.layout === "linear" && saved.vecsel.chip.stack.length === n1 && !/"_id"/.test(JSON.stringify(saved.vecsel)), "vecsel", "VECSEL not saved with the design");
    await p.click("#vx-clear"); await idle(p, 300);
    ok(await p.evaluate(() => !S.design.vecsel && document.getElementById("vx-body").style.display === "none"), "vecsel", "Remove the VECSEL did not remove it");
    await p.click("#btn-undo"); await idle(p, 600);
    ok(await p.evaluate(() => !!vxV() && document.getElementById("vx-body").style.display !== "none"), "vecsel", "undo did not restore the removed VECSEL");
    // Kahle 2016 MECSEL template; then the coherent heat-spreader option (diamond fringes), off again by undo
    await tab(p, "field");
    await p.evaluate(() => document.querySelector('[data-act="vxtpl-kahle2016"]').click()); await idle(p, 600); await solved();   // File ▸ Templates opens the VECSEL tab
    ok(await p.evaluate(() => document.body.classList.contains("vx-mode") && document.querySelector('#tabs button[data-tab="vecsel"]').classList.contains("active")), "vecsel", "a VECSEL template from the File menu did not open the VECSEL tab");
    r = await p.evaluate(() => ({ e: VX.err, lay: VX.res && VX.res.layout, res: VX.res && VX.res.chip.res_nm, w: VX.res && VX.res.spot_chip_um.tangential, coh: document.getElementById("vx-coh").checked, n: VX.res && VX.res.threshold.lam_nm.length }));
    ok(!r.e && r.lay === "membrane" && Math.abs(r.res - 665) < 3 && Math.abs(2 * r.w - 76) < 2 && !r.coh, "vecsel", `Kahle 2016 template: ${JSON.stringify(r)}`);
    await checkArea(p, "vecsel (Kahle 2016)", "#tab-vecsel", "vx_kahle");
    await p.check("#vx-coh"); await idle(p, 600); await p.waitForFunction((n) => VX.res && VX.res.threshold.lam_nm.length > n, r.n, { timeout: 120000 }); await idle(p, 300);
    d = await p.evaluate(() => ({ e: VX.err, saved: !!vxV().coherent_spreaders, n: VX.res.threshold.lam_nm.length, plots: ["plot-vx-refl", "plot-vx-gth", "plot-vx-field"].filter((id) => document.getElementById(id).data).length }));
    ok(!d.e && d.saved && d.n > 2000 && d.plots === 3, "vecsel", `coherent heat spreaders: ${JSON.stringify(d)}`);
    await checkArea(p, "vecsel (coherent spreaders)", "#tab-vecsel", "vx_coh");
    await p.click("#btn-undo"); await idle(p, 600);
    ok(await p.evaluate(() => !vxV().coherent_spreaders && !document.getElementById("vx-coh").checked), "vecsel", "undo did not turn the coherent option off");
    await tab(p, "field");
  }

  // Measured reflectance: load a "measurement" made from the design with every thickness × 1.02 (in %, µm),
  // fit the scale, apply it (undoable); then the longitudinal mode list on the Results tab
  {
    await loadTemplate(p, "tpl-gaas_980");
    const csv = await p.evaluate(() => {
      const d = JSON.parse(designJSON());
      const sc = (items) => items.forEach((it) => { if (it.kind === "group") { if (it.grading && it.grading.thickness_nm) it.grading.thickness_nm *= 1.02; sc(it.children); } else it.thickness *= 1.02; });
      sc(d.stack);
      const r = call("reflectance", JSON.stringify(d), JSON.stringify({ lambda_min: 850, lambda_max: 1110, points: 1301, parts: ["full_top"] })).spectra.full_top;
      return "# test spectrum\nwavelength_um,R_percent\n" + r.wavelength.map((l, i) => `${l / 1000},${100 * r.R[i]}`).join("\n");
    });
    await tab(p, "refl");
    await p.setInputFiles("#ms-file", { name: "test_meas.csv", mimeType: "text/csv", buffer: Buffer.from(csv) });
    await idle(p, 600);
    const st = await p.evaluate(() => ({ n: MS.data && MS.data.lam.length, cmp: !!MS.cmp, tr: document.querySelector("#plot-refl").data.map((t) => t.name), part: document.querySelector('.r-part[value="full_top"]').checked }));
    ok(st.n > 1000 && st.cmp && st.part && st.tr.some((n) => /Measured/.test(n)), "measured R", JSON.stringify(st));
    await p.click("#ms-fit"); await idle(p, 600);
    const f = await p.evaluate(() => MS.fit && { s: MS.fit.scale, rms: MS.fit.rms_fit, rms0: MS.cmp.rms });
    ok(f && Math.abs(f.s - 1.02) < 2e-4 && f.rms < 0.01 && f.rms0 > 0.05, "measured R fit", JSON.stringify(f));
    await checkArea(p, "reflectance (measured + fit)", "#tab-refl", "refl_measured");
    const t0 = await p.evaluate(() => S.design.stack[0].children ? S.design.stack[0].children[0].thickness : S.design.stack[0].thickness);
    await p.click("#ms-apply"); await idle(p, 600);
    const t1 = await p.evaluate(() => S.design.stack[0].children ? S.design.stack[0].children[0].thickness : S.design.stack[0].thickness);
    ok(Math.abs(t1 / t0 - f.s) < 1e-6, "measured R apply", `thickness ${t0} -> ${t1}, s ${f.s}`);
    await p.click("#btn-undo"); await idle(p, 600);
    const t2 = await p.evaluate(() => S.design.stack[0].children ? S.design.stack[0].children[0].thickness : S.design.stack[0].thickness);
    ok(Math.abs(t2 - t0) < 1e-9 * t0, "measured R undo", `undo gave ${t2}, expected ${t0}`);
    await p.click("#ms-clear"); await idle(p);

    await tab(p, "results");
    await p.click("#ml-run"); await idle(p, 600);
    const m = await p.evaluate(() => MS.modes && { n: MS.modes.modes.length, main: MS.modes.modes.filter((x) => x.main).length, sp: MS.modes.spacing_nm, rows: document.querySelectorAll(".ml-table tbody tr").length });
    ok(m && m.n >= 2 && m.main === 1 && m.sp > 10 && m.rows === m.n, "longitudinal modes", JSON.stringify(m));
    await checkArea(p, "results (mode list)", "#tab-results", "modes");
    // a design with side modes inside the stopband (380 nm, long cavity): show one side mode's field
    await loadTemplate(p, "tpl-gan_380_uv"); await tab(p, "results");
    await p.click("#ml-run"); await idle(p, 600);
    ok(await p.evaluate(() => MS.modes && MS.modes.n_in_stopband >= 2), "longitudinal modes", "380 nm: expected two or more modes in the stopband");
    await p.click("tr:not(.ml-main) .ml-field"); await idle(p, 600);
    const fl = await p.evaluate(() => document.querySelector("#plot-field").data.map((t) => t.name));
    ok(fl.some((n) => /mode at/.test(n)), "longitudinal modes", "side-mode field not drawn: " + fl.join(", "));
    await clearToast(p);
  }

  // Design Notes: edit and keep
  {
    await tab(p, "notes");
    await p.click("#notes-edit");
    await p.fill("#design-notes", "Test note: Al0.3Ga0.7As spacer, 1e18 cm^-3.");
    await p.click("#notes-edit"); await idle(p);
    const h = await p.evaluate(() => [document.querySelector("#notes-view").innerHTML, S.design.notes]);
    ok(/Al<sub>0\.3<\/sub>Ga<sub>0\.7<\/sub>As/.test(h[0]) && /<sup>-3<\/sup>/.test(h[0]), "design notes", "formatted view lacks sub/superscripts");
    ok(h[1].startsWith("Test note"), "design notes", "note not stored in the design");
  }

  // Materials: every material draws n and k without NaN
  {
    await tab(p, "materials");
    const mats = await p.evaluate(() => [...document.querySelectorAll("#m-mat option")].map((o) => o.value));
    for (const m of mats) {
      await p.selectOption("#m-mat", m); await idle(p, 100);
      const r = await p.evaluate(() => { const d = document.querySelector("#plot-mat").data || []; const ys = d.flatMap((t) => t.y || []); return { n: ys.length, bad: ys.filter((v) => v != null && !Number.isFinite(+v)).length }; });
      ok(r.n > 10 && !r.bad, `material ${m}`, `${r.n} points, ${r.bad} not finite`);
      const e = await errToast(p); ok(!e, `material ${m}`, e); if (e) await clearToast(p);
    }
    await checkArea(p, "materials (last)", "#tab-materials", "materials");
  }
  if (pageErrors.length) { fail("workflows", "script errors: " + pageErrors.join(" | ")); pageErrors.length = 0; }

  /* 3. browser zoom: CSS viewport of a 1333 × 740 window at 80% ... 150% zoom */
  console.log("3. zoom levels");
  const zooms = [[80, 1666, 925], [90, 1481, 822], [100, 1333, 740], [110, 1212, 673], [125, 1066, 592], [150, 889, 600]];
  for (const act of ["tpl-gaas_980", "tpl-gan_418_wpe"]) {
    await p.setViewportSize({ width: 1333, height: 740 });
    await loadTemplate(p, act);
    await tab(p, "active"); await p.check("#ar-on"); await p.fill("#ar-d", "10"); await p.press("#ar-d", "Enter"); await idle(p, 300);
    // aperture on: the thinnest top-level passive layer as an etched buried TJ (any template has one)
    await p.evaluate(() => {
      const L = S.design.stack.filter((it) => it.kind !== "group" && it.layer_type !== "active").sort((a, b) => (a.thickness_unit === "nm" ? a.thickness : 1e9) - (b.thickness_unit === "nm" ? b.thickness : 1e9))[0];
      L.aperture = { kind: "tj_etched" }; S.design.aperture = { enabled: true, diameter_um: 6 }; apFromDesign(); changed();
    });
    await idle(p, 300);
    if (TABS.includes("vecsel")) { await tab(p, "vecsel"); await p.selectOption("#vx-tpl", "kuz1999"); await idle(p, 800); await p.waitForFunction(() => VX.res || VX.err, null, { timeout: 120000 }); await idle(p, 300); }
    for (const tb of TABS) {
      await tab(p, tb);
      for (const [z, w, h] of zooms) {
        await p.setViewportSize({ width: w, height: h }); await sleep(450); await idle(p, 150);
        await checkArea(p, `${act.replace("tpl-", "")} / ${tb} @ ${z}%`, `#tab-${tb}`, `zoom_${act}_${tb}_${z}`);
        // the stack panel and the tab panel must not cover each other
        const cover = await p.evaluate(() => {
          const a = document.querySelector(".left").getBoundingClientRect(), b = document.querySelector(".right").getBoundingClientRect();
          return Math.max(0, Math.min(a.right, b.right) - Math.max(a.left, b.left)) * Math.max(0, Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top));
        });
        ok(cover < 4, `${act.replace("tpl-", "")} / ${tb} @ ${z}%`, "stack panel and tab panel overlap");
      }
      await p.setViewportSize({ width: 1333, height: 740 }); await sleep(300);
    }
    await tab(p, "active"); await p.uncheck("#ar-on"); await idle(p);
  }
  if (pageErrors.length) fail("zoom", "script errors: " + pageErrors.join(" | "));

  await browser.close();
  srv.kill();
  console.log(`\n${checks} checks in ${Math.round((Date.now() - t0) / 1000)} s: ${failures.length ? failures.length + " failed" : "all passed"}`);
  if (failures.length) {
    const uniq = [...new Set(failures)];
    console.log(uniq.map((f) => " - " + f).join("\n"));
    console.log(`Screenshots of the failures: ${OUT}`);
  }
  process.exit(failures.length ? 1 : 0);
})().catch((e) => { console.error(e); process.exit(2); });
