// Uygulama durumu, proje modeli, geri al/yinele ve olay yolu
export function defaultSettings() {
  return {
    T: 300,
    mesh: { maxSize: 0.25, minAngle: 28, dopingRefine: true, refineLevels: 4, minSize: 0.002, maxNodes: 60000 },
    optics: {
      enabled: false, model: 'beer', spectrum: 'mono', wavelength: 600, intensity: 0.1, suns: 1,
      lambdaMin: 300, lambdaMax: 1100, nLambda: 12, angle: 0, beam: 'plane', beamCenter: 5, beamWidth: 2,
      ppw: 10, sides: 'symmetric', maxNodes: 250000,
    },
    electrical: {
      enabled: true, models: { srh: true, rad: true, auger: true, mobility: true },
      sweep: { enabled: false, electrode: '', start: 0, stop: 1, step: 0.05 }, darkIV: true,
    },
    thermal: {
      enabled: false, mode: 'steady', time: 1e-4, steps: 50, includeElectrical: true, includeOptical: true,
      sides: {
        top: { kind: 'convection', h: 10, Tinf: 300, T: 300, q: 0 },
        bottom: { kind: 'temperature', T: 300, h: 10, Tinf: 300, q: 0 },
        left: { kind: 'adiabatic', T: 300, h: 10, Tinf: 300, q: 0 },
        right: { kind: 'adiabatic', T: 300, h: 10, Tinf: 300, q: 0 },
      },
    },
    // malzeme tepkisi: 'field' = k-uzayı alan teorisi (SCBA + Kubo + COHSEX + fonon öz-enerjisi), 'db' = sabit veritabanı
    physics: { model: 'field', bgn: true, thermoelectric: true, opticalShift: true },
    // k↔r geri besleme: elektrik(T) → ısı → ısıl(κ(T,N)) → T öz-uyum döngüsü
    coupling: { enabled: true, maxIter: 12, tol: 0.01, relax: 0.8, sweep: 'self', compareIso: false },
  };
}

export function defaultProject() {
  return {
    version: 1, name: 'Yeni proje',
    domain: { x0: 0, y0: -0.5, x1: 10, y1: 6 },
    regions: [], bcs: [], cuts: [],
    settings: defaultSettings(),
    materialOverrides: {},
  };
}

// eksik alanları varsayılanlarla tamamla (eski/elle yazılmış dosyalar için)
function deepFill(target, def) {
  for (const k of Object.keys(def)) {
    if (target[k] === undefined || target[k] === null) target[k] = JSON.parse(JSON.stringify(def[k]));
    else if (typeof def[k] === 'object' && !Array.isArray(def[k]) && typeof target[k] === 'object') deepFill(target[k], def[k]);
  }
  return target;
}
export function normalizeProject(p) {
  p = deepFill(p || {}, defaultProject());
  for (const r of p.regions) {
    r.id = r.id || uid('r');
    r.doping = r.doping || [];
    r.name = r.name || 'Bölge';
  }
  for (const b of p.bcs) { b.id = b.id || uid('b'); b.thermal = b.thermal || { kind: 'temperature', T: 300 }; }
  for (const c of p.cuts) { c.id = c.id || uid('c'); }
  return p;
}

let _uid = Date.now() % 100000;
export function uid(prefix = 'o') { return `${prefix}${(_uid++).toString(36)}`; }

export const state = {
  project: defaultProject(),
  selection: null,
  tool: 'select',
  snap: true,
  mode: 'geometry',
  materials: [],
  matByKey: {},
  mesh: null,          // {edges: Float32Array, nodes, triangles}
  results: null,       // ResultsView verisi
  running: false,
  lastMaterial: 'Si',
};

// ------------------------------------------------------------------ olay yolu
const listeners = {};
export function on(ev, fn) { (listeners[ev] = listeners[ev] || []).push(fn); }
export function emit(ev, data) { (listeners[ev] || []).forEach(fn => fn(data)); }

// ------------------------------------------------------------------ geçmiş
const undoStack = [];
const redoStack = [];
let lastSnap = null;
export function snapshot() {
  const s = JSON.stringify(state.project);
  if (s === lastSnap) return;
  if (lastSnap !== null) {
    undoStack.push(lastSnap);
    if (undoStack.length > 200) undoStack.shift();
  }
  lastSnap = s;
  redoStack.length = 0;
  try { localStorage.setItem('optofea.autosave', s); } catch { /* yoksay */ }
}
export function resetHistory() { undoStack.length = 0; redoStack.length = 0; lastSnap = JSON.stringify(state.project); }
export function undo() {
  if (!undoStack.length) return false;
  redoStack.push(lastSnap);
  lastSnap = undoStack.pop();
  state.project = JSON.parse(lastSnap);
  return true;
}
export function redo() {
  if (!redoStack.length) return false;
  undoStack.push(lastSnap);
  lastSnap = redoStack.pop();
  state.project = JSON.parse(lastSnap);
  return true;
}
// Proje değişti: geçmişe kaydet ve herkese haber ver
export function commit(what = 'project') {
  snapshot();
  emit('change', what);
}

// ------------------------------------------------------------------ yardımcılar
export function findObj(id) {
  const p = state.project;
  for (const [kind, arr] of [['region', p.regions], ['bc', p.bcs], ['cut', p.cuts]]) {
    const i = arr.findIndex(o => o.id === id);
    if (i >= 0) return { kind, obj: arr[i], arr, index: i };
  }
  return null;
}
export function matInfo(key) { return state.matByKey[key] || { key, label: key, category: 'semiconductor', color: '#888' }; }
export function electrodeNames() {
  const names = [];
  for (const r of state.project.regions) {
    if (matInfo(r.material).category === 'metal') {
      const n = (r.electrode && r.electrode.name) || r.name;
      if (n && !names.includes(n)) names.push(n);
    }
  }
  return names;
}
export function fmtNum(v, d = 3) {
  if (v === null || v === undefined || !isFinite(v)) return '—';
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) return v.toExponential(d - 1).replace('e+', 'e');
  return Number(v.toPrecision(d + 1)).toString();
}
export function parseNum(s, def = 0) {
  if (typeof s === 'number') return s;
  const v = parseFloat(String(s).replace(',', '.').replace('×10^', 'e').replace('x10^', 'e'));
  return isFinite(v) ? v : def;
}
