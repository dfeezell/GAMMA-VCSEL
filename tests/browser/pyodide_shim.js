// Stand-in for Pyodide in the browser tests: forwards every vcsel_sim.api call to tests/browser/server.py
// (synchronous XHR, like the real synchronous Pyodide calls).
globalThis.loadPyodide = async function () {
  const call = (fn, args) => { const x = new XMLHttpRequest(); x.open('POST', '/api/' + fn, false); x.send(JSON.stringify(args)); return x.responseText; };
  const api = new Proxy({}, { get: (_, fn) => (...args) => call(fn, args) });
  return { loadPackage: async () => {}, FS: { mkdirTree() {}, writeFile() {} }, runPython() {}, pyimport: () => api,
    toPy: (arr) => Object.assign(arr, { destroy() {} }) };
};
