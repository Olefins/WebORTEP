/* Persistent worker: load JS once; create a fresh WASM module for each render to isolate Fortran COMMON state. */
importScripts('./ortep.js?v=0.6.2b');
let running = false;
self.onmessage = async ({data}) => {
  if (running) { self.postMessage({ok:false, id:data.id, error:"Worker busy"}); return; }
  running = true;
  const id = data.id;
  const lines = [
    'OrtepInstructions', // input file name
    '2',                 // PostScript output
    '2',                 // landscape
    '11.0',              // page height in inches
    '0',                 // no text listing
    ''                   // quit after drawing
  ];
  const input = new TextEncoder().encode(lines.join('\n') + '\n');
  let position = 0;
  let module;
  let eps = null;
  let engineState = null;
  let population = null;
  const readPopulation = () => { try { population = module.FS.readFile('/webortep-population.txt', {encoding:'utf8'}).trim().split(/\s+/).filter(Boolean).map(Number); } catch (_) {} };
  const logs = [];
  try {
    module = await createOrtepModule({
      noInitialRun: true,
      locateFile: (path, prefix) => prefix + path + (path.endsWith('.wasm') ? '?v=0.6.2b' : ''),
      stdin: () => position < input.length ? input[position++] : null,
      print: s => logs.push(String(s)),
      printErr: s => logs.push(String(s)),
      onExit: () => {
        readPopulation();
        try { engineState = JSON.parse(module.FS.readFile('/ortep-state.json', {encoding:'utf8'})); } catch (e) { logs.push('Engine state unavailable on exit: '+e.message); }
        try { eps = module.FS.readFile('/TEP001.PRN'); }
        catch (e) { logs.push('EPS unavailable on exit: ' + e.message); }
      }
    });
    const normalized = data.instructions.replace(/\r\n?/g, '\n');
    module.FS.writeFile('/OrtepInstructions', normalized, {encoding: 'utf8'});
    // Use exported engine functions, not a temporary file (avoids stale/missing file reads).
    module._webortep_bond_reset();
    let loaded = 0;
    for (const key of data.hiddenBonds || []) {
      const parts = String(key).split(':');
      if (parts.length !== 2 || !parts.every(v => /^\d+$/.test(v))) continue;
      const a = Number(parts[0]), b = Number(parts[1]);
      if (!Number.isSafeInteger(a) || !Number.isSafeInteger(b) || a <= 0 || b <= 0 || a > 2147483647 || b > 2147483647) continue;
      loaded += module._webortep_bond_hide(a, b) ? 1 : 0;
    }
    logs.push('WEBORTEP_BOND_FILTER_LOADED count=' + module._webortep_bond_filter_count());
    try { module.callMain([]); }
    catch (e) { logs.push('Execution ended: ' + String(e)); }
    // The native runtime has exited; do not call exported functions here.
    // ORTEP emits WEBORTEP_BOND_FILTER_SUMMARY through its native exit handler.
    if (!engineState) { try { engineState = JSON.parse(module.FS.readFile('/ortep-state.json', {encoding:'utf8'})); } catch (_) {} }
    if (!eps) {
      try { engineState = JSON.parse(module.FS.readFile('/ortep-state.json', {encoding:'utf8'})); } catch (e) { logs.push('Engine state unavailable on exit: '+e.message); }
        try { eps = module.FS.readFile('/TEP001.PRN'); } catch (_) {}
    }
    if (!eps || !eps.length) throw new Error('No TEP001.PRN produced. See log.');
    if (population === null) readPopulation();
    const bytes = eps.slice();
    self.postMessage({ok:true, id, eps:bytes.buffer, engineState, population, log:logs.join('\n')}, [bytes.buffer]);
  } catch (e) {
    self.postMessage({ok:false, id, error:String(e), log:logs.join('\n')});
  } finally { running = false; }
};
