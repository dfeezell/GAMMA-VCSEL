/* GAMMA-VCSEL background engine for long solves (the aperture full solver). A second Pyodide instance in a
   Web Worker, so the page stays responsive; loaded on first use. Messages: {id, fn, args, init:{pyodide, base,
   files, ver}} -> {id, out} or {id, error}; {id, stage:"loading"} while the engine starts. */
let ready = null, api = null;

function start(init, id) {
  return (async () => {
    self.postMessage({ id, stage: "loading" });
    importScripts(init.pyodide);
    const py = await loadPyodide();
    await py.loadPackage("numpy");
    py.FS.mkdirTree("/home/pyodide/vcsel_sim");
    for (const f of init.files) {
      const txt = await (await fetch(`${init.base}vcsel_sim/${f}?v=${init.ver}`)).text();
      py.FS.writeFile(`/home/pyodide/vcsel_sim/${f}`, txt);
    }
    py.runPython("import sys; sys.path.insert(0, '/home/pyodide')");
    api = py.pyimport("vcsel_sim.api");
  })();
}

self.onmessage = async (e) => {
  const m = e.data;
  try {
    if (!ready) ready = start(m.init, m.id);
    await ready;
    self.postMessage({ id: m.id, stage: "running" });
    self.postMessage({ id: m.id, out: api[m.fn](...m.args) });
  } catch (err) {
    ready = null;
    self.postMessage({ id: m.id, error: String((err && err.message) || err) });
  }
};
