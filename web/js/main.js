// Uygulama giriş noktası: modülleri birbirine bağlar
import { api, decodeF32 } from './api.js';
import {
  state, on, emit, commit, resetHistory, undo, redo, normalizeProject, defaultProject, findObj,
} from './state.js';
import { Editor, bboxOf } from './editor.js';
import { ResultsView } from './results.js';
import { renderObjects, renderProps, renderSettings, openMaterialEditor } from './panels.js';

const $ = (id) => document.getElementById(id);

// ------------------------------------------------------------------ durum çubuğu
function setStatus(text, kind = '') {
  const el = $('statusText');
  el.textContent = text;
  el.className = kind;
}
function setProgress(f) {
  $('progressBar').style.width = `${Math.round(Math.max(0, Math.min(1, f)) * 100)}%`;
}
function setLog(lines) {
  const el = $('logPane');
  const atEnd = el.parentElement.scrollTop + el.parentElement.clientHeight >= el.parentElement.scrollHeight - 30;
  el.textContent = lines.join('\n');
  if (atEnd) el.parentElement.scrollTop = el.parentElement.scrollHeight;
}

// ------------------------------------------------------------------ editör + sonuçlar
let results = null;
const editor = new Editor($('view'), {
  drawResults: (ctx, ed) => results && results.draw(ctx, ed),
  drawOverlay: (ctx, ed) => results && results.drawOverlay(ctx, ed),
  readout: (x, y) => (results ? results.readout(x, y) : ''),
  onCut: async (cut) => {
    if (!results || !results.has) return;
    results.cut.id = cut.id;
    await results.computeCut().catch(err => setStatus(`Kesit hesaplanamadı: ${err.message}`, 'err'));
    showBtab('cut');
  },
});
results = new ResultsView(editor);

// ------------------------------------------------------------------ alt sekmeler
let activeBtab = 'summary';
function showBtab(name) {
  activeBtab = name;
  document.querySelectorAll('.btabs button').forEach(b => b.classList.toggle('active', b.dataset.btab === name));
  document.querySelectorAll('.bpane').forEach(p => p.classList.toggle('active', p.dataset.bpane === name));
  redrawActiveChart();
}
function redrawActiveChart() {
  if (!results) return;
  if (activeBtab === 'iv') results.renderIV();
  else if (activeBtab === 'cut') results.renderCutChart();
  else if (activeBtab === 'spectrum') results.renderSpectrum();
  else if (activeBtab === 'thermal') results.renderThermal();
}
document.querySelectorAll('.btabs button').forEach(b => { b.onclick = () => showBtab(b.dataset.btab); });
let _chartT = 0;
new ResizeObserver(() => { clearTimeout(_chartT); _chartT = setTimeout(redrawActiveChart, 80); }).observe($('bottom'));

// alt paneli yeniden boyutlandırma
(() => {
  const sp = $('splitter');
  const bottom = $('bottom');
  let drag = null;
  sp.addEventListener('mousedown', e => { drag = { y: e.clientY, h: bottom.getBoundingClientRect().height }; e.preventDefault(); });
  window.addEventListener('mousemove', e => {
    if (!drag) return;
    const hgt = Math.max(90, Math.min(window.innerHeight - 220, drag.h - (e.clientY - drag.y)));
    bottom.style.height = `${hgt}px`;
  });
  window.addEventListener('mouseup', () => {
    if (drag) { drag = null; try { localStorage.setItem('optofea.bottomH', bottom.style.height); } catch { /* yoksay */ } }
  });
  try { const hh = localStorage.getItem('optofea.bottomH'); if (hh) bottom.style.height = hh; } catch { /* yoksay */ }
})();

// ------------------------------------------------------------------ görünüm modları
function setMode(m) {
  state.mode = m;
  document.querySelectorAll('.viewtabs button[data-mode]').forEach(b => b.classList.toggle('active', b.dataset.mode === m));
  results.renderBar();
  if (m === 'mesh' && !state.mesh) buildMesh();
  if (m === 'results' && results.has && !results.raster) results.fetchField().catch(() => {});
  if (m === 'results' && !results.has) editor.showHint('Henüz sonuç yok — ▶ Simüle et');
  editor.redraw();
}
document.querySelectorAll('.viewtabs button[data-mode]').forEach(b => { b.onclick = () => setMode(b.dataset.mode); });

// ------------------------------------------------------------------ araçlar
document.querySelectorAll('#tools button[data-tool]').forEach(b => { b.onclick = () => editor.setTool(b.dataset.tool); });
on('tool', t => document.querySelectorAll('#tools button[data-tool]').forEach(b => b.classList.toggle('active', b.dataset.tool === t)));
$('btnSnap').onclick = () => { state.snap = !state.snap; emit('snap'); };
on('snap', () => { $('btnSnap').classList.toggle('on', state.snap); editor.showHint(state.snap ? 'Yakalama açık' : 'Yakalama kapalı'); });
$('btnFit').onclick = () => editor.fit();

// ------------------------------------------------------------------ ağ
let meshBusy = false;
let meshT = 0;
async function buildMesh() {
  if (meshBusy) return;
  if (!state.project.regions.length) {
    setStatus('Ağ için önce bir bölge çizin.', 'warn');
    return;
  }
  meshBusy = true;
  $('btnMesh').disabled = true;
  setStatus('Ağ oluşturuluyor…');
  const t0 = performance.now();
  try {
    const r = await api.post('/api/mesh', state.project);
    state.mesh = { edges: decodeF32(r.edges), nodes: r.nodes, triangles: r.triangles, minAngle: r.minAngle };
    $('statusRight').textContent = `${r.nodes.toLocaleString('tr-TR')} düğüm · ${r.triangles.toLocaleString('tr-TR')} üçgen · en küçük açı ${r.minAngle.toFixed(1)}°`;
    setStatus(`Ağ hazır (${((performance.now() - t0) / 1000).toFixed(1)} s)`, 'ok');
    if (r.log && r.log.length && !state.running) setLog(r.log);
  } catch (err) {
    state.mesh = null;
    setStatus(`Ağ oluşturulamadı: ${err.message}`, 'err');
  } finally {
    meshBusy = false;
    $('btnMesh').disabled = false;
    editor.redraw();
  }
}
$('btnMesh').onclick = async () => {
  state.mesh = null;
  if (state.mode !== 'mesh') setMode('mesh');
  else await buildMesh();
};

// ------------------------------------------------------------------ simülasyon
let pollT = 0;
async function runSim() {
  if (state.running) return;
  const P = state.project;
  if (!P.regions.length) { setStatus('Simülasyon için en az bir bölge çizin.', 'warn'); return; }
  const S = P.settings;
  if (!S.optics.enabled && !S.electrical.enabled && !S.thermal.enabled) {
    setStatus('Simülasyon ayarlarında en az bir analiz (optik / elektrik / ısıl) açık olmalı.', 'warn');
    return;
  }
  try {
    await api.post('/api/simulate', P);
    try { sessionStorage.setItem('optofea.lastRun', JSON.stringify(P)); } catch { /* yoksay */ }
  } catch (err) {
    setStatus(`Başlatılamadı: ${err.message}`, 'err');
    return;
  }
  state.running = true;
  $('btnRun').disabled = true;
  $('btnStop').disabled = false;
  setStatus('Simülasyon başlatıldı…');
  setProgress(0);
  clearTimeout(pollT);
  poll();
}
async function poll() {
  let st;
  try {
    st = await api.get('/api/status');
  } catch (err) {
    setStatus(`Sunucuya ulaşılamıyor: ${err.message}`, 'err');
    pollT = setTimeout(poll, 1500);
    return;
  }
  setProgress(st.progress || 0);
  if (st.log) setLog(st.log);
  const el = st.elapsed ? ` · ${st.elapsed.toFixed(0)} s` : '';
  if (st.state === 'running') {
    setStatus(`${st.stage || 'Çalışıyor'}${el}`);
    pollT = setTimeout(poll, 400);
    return;
  }
  state.running = false;
  $('btnRun').disabled = false;
  $('btnStop').disabled = true;
  if (st.state === 'done') {
    setStatus(`Simülasyon tamamlandı (${(st.elapsed || 0).toFixed(1)} s)`, 'ok');
    setProgress(1);
    try {
      await results.load();
      setMode('results');
      showBtab('summary');
    } catch (err) {
      setStatus(`Sonuçlar yüklenemedi: ${err.message}`, 'err');
    }
  } else if (st.state === 'error') {
    setStatus(st.error || 'Simülasyon başarısız', 'err');
    setProgress(0);
    showBtab('log');
  }
}
$('btnRun').onclick = runSim;
$('btnStop').onclick = async () => {
  try { await api.post('/api/cancel', {}); setStatus('Durduruluyor…', 'warn'); } catch (err) { setStatus(err.message, 'err'); }
};

// ------------------------------------------------------------------ proje dosyaları
function loadProject(p, { keepHistory = true } = {}) {
  state.project = normalizeProject(p);
  state.selection = null;
  state.mesh = null;
  results.clear();
  $('statusRight').textContent = '';
  if (keepHistory) commit('load'); else { resetHistory(); emit('change', 'load'); }
  editor.fit();
  setMode('geometry');
}
$('btnNew').onclick = () => {
  loadProject(defaultProject());
  setStatus('Yeni proje (geri almak için Ctrl+Z)');
};
$('btnOpen').onclick = () => $('fileInput').click();
$('fileInput').onchange = async (e) => {
  const f = e.target.files[0];
  e.target.value = '';
  if (!f) return;
  try {
    const p = JSON.parse(await f.text());
    if (!p || !Array.isArray(p.regions)) throw new Error('Geçerli bir OptoFEA proje dosyası değil');
    loadProject(p);
    setStatus(`Açıldı: ${f.name}`, 'ok');
  } catch (err) {
    setStatus(`Dosya açılamadı: ${err.message}`, 'err');
  }
};
$('btnSave').onclick = () => {
  const name = (state.project.name || 'proje').replace(/[\\/:*?"<>|]+/g, '_').trim() || 'proje';
  const blob = new Blob([JSON.stringify(state.project, null, 1)], { type: 'application/json' });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = `${name}.json`;
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 2000);
  setStatus(`Kaydedildi: ${name}.json`, 'ok');
};

let examples = [];
async function loadExampleList() {
  try {
    examples = await (await fetch('examples/index.json')).json();
    const sel = $('exampleSel');
    for (const it of examples) {
      const o = document.createElement('option');
      o.value = it.file; o.textContent = it.name;
      sel.append(o);
    }
  } catch { /* örnekler isteğe bağlı */ }
}
async function openExample(file) {
  const p = await (await fetch(`examples/${file}`)).json();
  loadProject(p);
  setStatus(`Örnek yüklendi: ${p.name} — ▶ Simüle et ile çalıştırın`, 'ok');
}
$('exampleSel').onchange = async (e) => {
  const f = e.target.value;
  e.target.value = '';
  e.target.blur();
  if (!f) return;
  try { await openExample(f); } catch (err) { setStatus(`Örnek açılamadı: ${err.message}`, 'err'); }
};

// ------------------------------------------------------------------ geri al / yinele
function afterHistory(ok, what) {
  if (!ok) { setStatus(`${what} için adım yok`); return; }
  if (state.selection && !findObj(state.selection)) state.selection = null;
  state.mesh = null;
  emit('change', 'history');
  setStatus(what === 'Geri al' ? 'Geri alındı' : 'Yinelendi');
}
$('btnUndo').onclick = () => afterHistory(undo(), 'Geri al');
$('btnRedo').onclick = () => afterHistory(redo(), 'Yinele');
window.addEventListener('keydown', e => {
  const tag = (e.target && e.target.tagName) || '';
  if (e.key === 'Escape' && !$('modal').hidden) { $('modal').hidden = true; renderProps(); return; }
  if (!(e.ctrlKey || e.metaKey)) return;
  const k = e.key.toLowerCase();
  // her yerde çalışan kısayollar (yazı alanında da)
  if (k === 's') { e.preventDefault(); $('btnSave').click(); return; }
  if (k === 'enter') {
    e.preventDefault();
    if (e.target && e.target.blur && (tag === 'INPUT' || tag === 'TEXTAREA')) e.target.blur(); // bekleyen değişikliği uygula
    runSim();
    return;
  }
  // yazı alanlarında tarayıcının kendi geri al/yinele davranışı kalsın
  if (tag === 'INPUT' || tag === 'SELECT' || tag === 'TEXTAREA') return;
  if (k === 'z' && !e.shiftKey) { e.preventDefault(); afterHistory(undo(), 'Geri al'); }
  else if (k === 'y' || (k === 'z' && e.shiftKey)) { e.preventDefault(); afterHistory(redo(), 'Yinele'); }
});

// ------------------------------------------------------------------ malzeme penceresi
$('btnMaterials').onclick = () => {
  const f = state.selection && findObj(state.selection);
  openMaterialEditor(f && f.kind === 'region' ? f.obj.material : state.lastMaterial);
};
$('modalClose').onclick = () => { $('modal').hidden = true; renderProps(); };
$('modal').addEventListener('mousedown', e => { if (e.target === $('modal')) { $('modal').hidden = true; renderProps(); } });

// ------------------------------------------------------------------ olaylar
const inside = (id) => $(id).contains(document.activeElement) && document.activeElement !== $(id);
on('change', (what) => {
  renderObjects();
  // kullanıcı o panelde yazarken odağı kaybetmesin
  const force = what === 'load' || what === 'history';
  if (force || !inside('propBody')) renderProps();
  if (force || !inside('setBody')) renderSettings();
  if (what !== 'settings' || state.mode === 'mesh') {
    state.mesh = null;
    if (state.mode === 'mesh') { clearTimeout(meshT); meshT = setTimeout(buildMesh, 700); }
  }
  editor.redraw();
});
on('select', () => { renderObjects(); renderProps(); editor.redraw(); });
on('geometry', () => { editor.redraw(); });
on('view', () => results && results.onView());
on('showCut', async (id) => {
  if (!results.has) { setStatus('Kesit grafiği için önce simülasyonu çalıştırın.', 'warn'); return; }
  results.cut.id = id;
  try { await results.computeCut(); } catch (err) { setStatus(err.message, 'err'); }
  showBtab('cut');
});
on('fitDomain', () => {
  const P = state.project;
  if (!P.regions.length) return;
  const all = P.regions.flatMap(r => r.points);
  const [x0, y0, x1, y1] = bboxOf(all);
  const m = 0.04 * Math.max(x1 - x0, y1 - y0);
  const r3 = v => Math.round(v * 1000) / 1000;
  // ışık üstten girdiği için üstte biraz hava bırak
  P.domain = { x0: r3(x0), y0: r3(y0 - m), x1: r3(x1), y1: r3(y1) };
  commit('geometry');
  renderSettings();
  editor.fit();
});

// ------------------------------------------------------------------ başlangıç
async function init() {
  setStatus('Malzeme veritabanı yükleniyor…');
  try {
    const r = await api.get('/api/materials');
    state.materials = r.materials;
    state.matByKey = Object.fromEntries(r.materials.map(m => [m.key, m]));
  } catch (err) {
    setStatus(`Sunucuya bağlanılamadı (python app.py çalışıyor mu?): ${err.message}`, 'err');
    return;
  }
  await loadExampleList();
  let restored = false;
  try {
    const s = localStorage.getItem('optofea.autosave');
    if (s) {
      const p = JSON.parse(s);
      if (p && Array.isArray(p.regions) && p.regions.length) {
        loadProject(p, { keepHistory: false });
        restored = true;
        setStatus('Son çalışma geri yüklendi', 'ok');
      }
    }
  } catch { /* bozuk kayıt: yoksay */ }
  if (!restored) {
    if (examples.length) {
      try { await openExample(examples[0].file); resetHistory(); } catch { loadProject(defaultProject(), { keepHistory: false }); }
    } else {
      loadProject(defaultProject(), { keepHistory: false });
      setStatus('Hazır — soldaki araçlarla bölge çizin');
    }
  }
  // çalışan bir simülasyon varsa (sayfa yenilendiyse) takip et; biten varsa sonucu yükle
  try {
    const st = await api.get('/api/status');
    if (st.state === 'running') {
      state.running = true;
      $('btnRun').disabled = true;
      $('btnStop').disabled = false;
      poll();
    } else {
      if (st.log) setLog(st.log);
      // sayfa yenilendiyse ve proje değişmediyse son sonucu yeniden göster
      let same = false;
      try { same = sessionStorage.getItem('optofea.lastRun') === JSON.stringify(state.project); } catch { /* yoksay */ }
      if (st.state === 'done' && same) {
        await results.load();
        setMode('results');
        setStatus('Son simülasyon sonucu yüklendi', 'ok');
      }
    }
  } catch { /* yoksay */ }
  editor.setTool('select');
}
init();
