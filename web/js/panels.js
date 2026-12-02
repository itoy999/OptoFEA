// Sağ panel: nesne listesi, özellikler, simülasyon ayarları, malzeme düzenleyici
import { state, emit, commit, findObj, matInfo, electrodeNames, fmtNum, parseNum } from './state.js';
import { bboxOf, dopingSummary } from './editor.js';
import { renderMicro, renderAnalysis } from './kspace.js';

const CAT_LABEL = { semiconductor: 'Yarıiletkenler', insulator: 'Yalıtkanlar', metal: 'Metaller (elektrot)', air: 'Diğer' };
const openAcc = new Set(['optics', 'electrical', 'physics']);

// ------------------------------------------------------------------ DOM yardımcıları
function h(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === 'class') e.className = v;
    else if (k.startsWith('on')) e[k] = v;
    else if (k === 'html') e.innerHTML = v;
    else if (v !== undefined && v !== null) e.setAttribute(k, v);
  }
  for (const k of kids.flat()) if (k !== null && k !== undefined && k !== false) e.append(k.nodeType ? k : document.createTextNode(k));
  return e;
}
function fmtIn(v) {
  if (!isFinite(v)) return '';
  const a = Math.abs(v);
  if (a !== 0 && (a >= 1e5 || a < 1e-3)) {
    const [m, e] = v.toExponential(6).split('e');
    return `${Number(m)}e${Number(e)}`;
  }
  return String(Number(v.toPrecision(9)));
}
function numIn(value, onset, { width, ph, fmt = true } = {}) {
  const i = h('input', { type: 'text', placeholder: ph || '' });
  i.value = value === null || value === undefined || value === '' ? '' : (fmt ? fmtIn(+value) : value);
  if (width) i.style.width = width;
  i.onchange = () => {
    const t = i.value.trim();
    onset(t === '' ? null : parseNum(t, NaN));
  };
  return i;
}
function txtIn(value, onset) {
  const i = h('input', { type: 'text' });
  i.value = value || '';
  i.onchange = () => onset(i.value);
  return i;
}
function sel(options, value, onset) {
  const s = h('select');
  for (const o of options) {
    if (o.group) {
      const g = h('optgroup', { label: o.group });
      for (const [v, t] of o.items) { const op = h('option', { value: v }, t); if (String(v) === String(value)) op.selected = true; g.append(op); }
      s.append(g);
    } else {
      const [v, t] = o;
      const op = h('option', { value: v }, t);
      if (String(v) === String(value)) op.selected = true;
      s.append(op);
    }
  }
  s.onchange = () => onset(s.value);
  return s;
}
function chk(value, onset, text = '') {
  const c = h('input', { type: 'checkbox' });
  c.checked = !!value;
  c.onchange = () => onset(c.checked);
  return text ? h('label', { style: 'display:flex;gap:6px;align-items:center' }, c, text) : c;
}
function row(label, ...inputs) {
  return [h('label', {}, label), inputs.length > 1 ? h('div', { class: 'row2' }, ...inputs) : inputs[0]];
}
function withUnit(input, unit) {
  return h('div', { style: 'display:flex;gap:4px;align-items:center' }, input, h('span', { class: 'unit' }, unit));
}
function frm(...rows) { return h('div', { class: 'frm' }, ...rows.flat()); }

function materialOptions() {
  const groups = {};
  for (const m of state.materials) (groups[m.category] = groups[m.category] || []).push([m.key, m.label]);
  return ['semiconductor', 'insulator', 'metal', 'air'].filter(c => groups[c]).map(c => ({ group: CAT_LABEL[c], items: groups[c] }));
}

// ------------------------------------------------------------------ nesne listesi
export function renderObjects() {
  const el = document.getElementById('objList');
  el.innerHTML = '';
  const p = state.project;
  document.getElementById('objCount').textContent = `${p.regions.length} bölge · ${p.bcs.length} sınır · ${p.cuts.length} kesit`;
  const mk = (o, kind, sw, meta, arr, idx) => {
    const r = h('div', { class: 'objrow' + (state.selection === o.id ? ' sel' : '') });
    r.onclick = () => { state.selection = o.id; emit('select', o.id); };
    const up = h('button', { class: 'ib', title: 'Üste taşı' }, '▲');
    up.onclick = (e) => { e.stopPropagation(); if (idx < arr.length - 1) { arr.splice(idx + 1, 0, arr.splice(idx, 1)[0]); commit('order'); } };
    const dn = h('button', { class: 'ib', title: 'Alta taşı' }, '▼');
    dn.onclick = (e) => { e.stopPropagation(); if (idx > 0) { arr.splice(idx - 1, 0, arr.splice(idx, 1)[0]); commit('order'); } };
    const del = h('button', { class: 'ib', title: 'Sil' }, '✕');
    del.onclick = (e) => { e.stopPropagation(); arr.splice(idx, 1); if (state.selection === o.id) state.selection = null; commit('delete'); emit('select', state.selection); };
    r.append(sw, h('span', { class: 'nm' }, o.name), h('span', { class: 'mt' }, meta));
    if (kind === 'region') r.append(up, dn);
    r.append(del);
    return r;
  };
  for (let i = p.regions.length - 1; i >= 0; i--) {
    const r = p.regions[i];
    const info = matInfo(r.material);
    const sw = h('span', { class: 'sw' });
    sw.style.background = info.color;
    let meta = r.material;
    if (info.category === 'semiconductor') meta += ' · ' + dopingSummary(r);
    if (info.category === 'metal' && r.electrode) meta += ` · ${fmtNum(+r.electrode.voltage || 0)} V`;
    el.append(mk(r, 'region', sw, meta, p.regions, i));
  }
  p.bcs.forEach((b, i) => {
    const sw = h('span', { class: 'sw' });
    sw.style.background = { temperature: '#ff8a3d', convection: '#3dd6ff', flux: '#ff5fd2' }[b.thermal && b.thermal.kind] || '#8592a8';
    el.append(mk(b, 'bc', sw, 'sınır koşulu', p.bcs, i));
  });
  p.cuts.forEach((c, i) => {
    const sw = h('span', { class: 'sw' });
    sw.style.background = '#7dff9a';
    el.append(mk(c, 'cut', sw, 'kesit', p.cuts, i));
  });
  if (!el.children.length) el.append(h('div', { class: 'note' }, 'Henüz nesne yok. Sol araç çubuğundan çizim aracı seçin veya Örnekler menüsünden bir proje açın.'));
}

// ------------------------------------------------------------------ özellikler
export function renderProps() {
  const body = document.getElementById('propBody');
  const head = document.getElementById('propHead');
  body.innerHTML = '';
  const f = state.selection && findObj(state.selection);
  if (!f) {
    head.textContent = 'Özellikler';
    body.append(h('div', { class: 'note', html:
      '<b>Başlarken:</b><br>1) Sol araçlarla bölge çizin (dikdörtgen, çokgen, elips veya serbest el).<br>' +
      '2) Bölgeyi seçip malzeme ve katkı profilini atayın; metal bölgeler elektrottur.<br>' +
      '3) Isıl sınırlar için <i>Sınır</i> aracını, 1B profiller için <i>Kesit</i> aracını kullanın.<br>' +
      '4) Aşağıdaki ayarlardan optik / elektrik / ısıl analizleri açıp ▶ Simüle et\'e basın.<br><br>' +
      'Kısayollar: V seç, R dikdörtgen, P çokgen, E elips, F serbest, B sınır, K kesit, G yakalama, 0 sığdır, Del sil, Ctrl+D çoğalt, Ctrl+Z/Y.' }));
    return;
  }
  const o = f.obj;
  const ch = (what = 'props') => commit(what);
  if (f.kind === 'region') {
    head.textContent = 'Bölge özellikleri';
    const info = matInfo(o.material);
    body.append(frm(
      row('Ad', txtIn(o.name, v => { o.name = v; ch(); })),
      row('Malzeme', sel(materialOptions(), o.material, v => {
        o.material = v; state.lastMaterial = v;
        const c = matInfo(v).category;
        if (c === 'metal' && !o.electrode) o.electrode = { name: o.name, voltage: 0, contact: 'ohmic' };
        ch(); renderProps();
      })),
    ));
    if (info.category === 'semiconductor') body.append(dopingEditor(o));
    if (info.category === 'metal') {
      const e = o.electrode = o.electrode || { name: o.name, voltage: 0, contact: 'ohmic' };
      body.append(h('div', { class: 'sect' }, 'Elektrot'));
      body.append(frm(
        row('Elektrot adı', txtIn(e.name, v => { e.name = v.trim(); ch(); })),
        row('Gerilim', withUnit(numIn(e.voltage, v => { e.voltage = isFinite(v) ? v : 0; ch(); }), 'V')),
        row('Kontak tipi', sel([['ohmic', 'Omik'], ['schottky', 'Schottky (Φm − χ)']], e.contact, v => { e.contact = v; ch(); })),
      ));
      body.append(h('div', { class: 'note' }, 'Yalnızca yalıtkana değen metal otomatik olarak kapı (gate) elektrodu olur. Aynı ada sahip metaller tek terminaldir.'));
    }
    body.append(h('div', { class: 'sect' }, 'Geometri'));
    const bb = bboxOf(o.points);
    const setBB = (nb) => {
      const sx = (bb.x1 - bb.x0) ? (nb.x1 - nb.x0) / (bb.x1 - bb.x0) : 1;
      const sy = (bb.y1 - bb.y0) ? (nb.y1 - nb.y0) / (bb.y1 - bb.y0) : 1;
      o.points = o.points.map(([x, y]) => [nb.x0 + (x - bb.x0) * sx, nb.y0 + (y - bb.y0) * sy].map(v => Math.round(v * 1e6) / 1e6));
      ch('geometry'); renderProps();
    };
    body.append(frm(
      row('Sol x / üst y', numIn(bb.x0, v => isFinite(v) && setBB({ ...bb, x0: v, x1: v + bb.x1 - bb.x0 })),
        numIn(bb.y0, v => isFinite(v) && setBB({ ...bb, y0: v, y1: v + bb.y1 - bb.y0 }))),
      row('Genişlik / yükseklik', numIn(bb.x1 - bb.x0, v => isFinite(v) && v > 0 && setBB({ ...bb, x1: bb.x0 + v })),
        numIn(bb.y1 - bb.y0, v => isFinite(v) && v > 0 && setBB({ ...bb, y1: bb.y0 + v }))),
      row('Yerel ağ boyutu', withUnit(numIn(o.meshSize, v => { o.meshSize = v && v > 0 ? v : null; ch(); }, { ph: 'genel' }), 'µm')),
      row('Isı kaynağı', withUnit(numIn(o.heat || 0, v => { o.heat = isFinite(v) ? v : 0; ch(); }), 'W/cm³')),
    ));
    body.append(pointsEditor(o, true));
  } else if (f.kind === 'bc') {
    head.textContent = 'Sınır koşulu çizgisi';
    const t = o.thermal = o.thermal || { kind: 'temperature', T: 300 };
    body.append(frm(row('Ad', txtIn(o.name, v => { o.name = v; ch(); }))));
    body.append(h('div', { class: 'sect' }, 'Isıl sınır koşulu'));
    body.append(thermalBCForm(t, () => { ch(); renderProps(); }));
    body.append(h('div', { class: 'note' }, 'Çizgi ağa kenar olarak eklenir. Sabit sıcaklık çizgi üzerindeki tüm düğümlere, konveksiyon/akı ise çizgiye denk gelen dış sınır kenarlarına uygulanır.'));
    body.append(pointsEditor(o, false));
  } else {
    head.textContent = 'Kesit çizgisi';
    const [a, b] = o.points;
    body.append(frm(
      row('Ad', txtIn(o.name, v => { o.name = v; ch(); })),
      row('A (x, y) µm', numIn(a[0], v => { if (isFinite(v)) { a[0] = v; ch('geometry'); } }), numIn(a[1], v => { if (isFinite(v)) { a[1] = v; ch('geometry'); } })),
      row('B (x, y) µm', numIn(b[0], v => { if (isFinite(v)) { b[0] = v; ch('geometry'); } }), numIn(b[1], v => { if (isFinite(v)) { b[1] = v; ch('geometry'); } })),
    ));
    const btn = h('button', {}, 'Kesit grafiğini göster');
    btn.onclick = () => emit('showCut', o.id);
    body.append(btn);
  }
}

function dopingEditor(o) {
  const wrap = h('div');
  wrap.append(h('div', { class: 'sect' }, 'Katkı profili', h('span', { class: 'unit' }, dopingSummary(o))));
  o.doping = o.doping || [];
  if (!o.doping.length) wrap.append(h('div', { class: 'note' }, 'Katkı yok (intrinsik). Aşağıdan verici veya alıcı ekleyin.'));
  o.doping.forEach((d, k) => {
    const c = h('div', { class: 'card' });
    const x = h('button', { class: 'x', title: 'Kaldır' }, '✕');
    x.onclick = () => { o.doping.splice(k, 1); commit(); renderProps(); };
    c.append(x);
    const prof = d.profile || 'uniform';
    const rows = [
      row('Tür', sel([['donor', 'Verici (n tipi)'], ['acceptor', 'Alıcı (p tipi)']], d.type, v => { d.type = v; commit(); renderProps(); })),
      row('Profil', sel([['uniform', 'Düzgün'], ['gaussian', 'Gauss (implant)'], ['erfc', 'erfc (difüzyon)'], ['linear', 'Doğrusal (kademeli)']], prof, v => {
        d.profile = v;
        if (v === 'gaussian') { d.depth = d.depth ?? 0; d.sigma = d.sigma ?? 0.1; d.side = d.side || 'top'; }
        if (v === 'erfc') { d.L = d.L ?? 0.1; d.side = d.side || 'top'; }
        if (v === 'linear') { d.N2 = d.N2 ?? d.N; d.side = d.side || 'top'; }
        commit(); renderProps();
      })),
      row(prof === 'uniform' ? 'N' : prof === 'linear' ? 'N (yüzeyde)' : 'N (tepe/yüzey)', withUnit(numIn(d.N, v => { d.N = isFinite(v) ? Math.abs(v) : 0; commit(); renderObjects(); }), 'cm⁻³')),
    ];
    if (prof !== 'uniform') rows.push(row('Referans yüzey', sel([['top', 'Üst'], ['bottom', 'Alt'], ['left', 'Sol'], ['right', 'Sağ']], d.side || 'top', v => { d.side = v; commit(); })));
    if (prof === 'gaussian') {
      rows.push(row('Merkez derinliği', withUnit(numIn(d.depth ?? 0, v => { d.depth = isFinite(v) ? v : 0; commit(); }), 'µm')));
      rows.push(row('Yayılım σ', withUnit(numIn(d.sigma ?? 0.1, v => { d.sigma = isFinite(v) && v > 0 ? v : 0.1; commit(); }), 'µm')));
    }
    if (prof === 'erfc') rows.push(row('Difüzyon boyu L', withUnit(numIn(d.L ?? 0.1, v => { d.L = isFinite(v) && v > 0 ? v : 0.1; commit(); }), 'µm')));
    if (prof === 'linear') rows.push(row('N (karşı yüz)', withUnit(numIn(d.N2 ?? d.N, v => { d.N2 = isFinite(v) ? Math.abs(v) : 0; commit(); }), 'cm⁻³')));
    c.append(frm(...rows));
    wrap.append(c);
  });
  const add = (type) => { o.doping.push({ type, profile: 'uniform', N: 1e16 }); commit(); renderProps(); };
  const b1 = h('button', {}, '+ Verici (n)');
  b1.onclick = () => add('donor');
  const b2 = h('button', {}, '+ Alıcı (p)');
  b2.onclick = () => add('acceptor');
  wrap.append(h('div', { style: 'display:flex;gap:6px;margin:4px 0 6px' }, b1, b2));
  return wrap;
}

function pointsEditor(o, closed) {
  const d = h('details', { class: 'acc' });
  d.append(h('summary', {}, 'Köşe koordinatları', h('span', { class: 'tag' }, `${o.points.length} nokta`)));
  const ta = h('textarea', { rows: Math.min(10, o.points.length + 1), style: 'width:100%;background:#10151d;color:inherit;border:1px solid #33405a;border-radius:4px;font:12px var(--mono)' });
  ta.value = o.points.map(p => `${p[0]}, ${p[1]}`).join('\n');
  ta.onchange = () => {
    const pts = ta.value.split('\n').map(l => l.split(/[,;\s]+/).filter(Boolean).map(Number)).filter(a => a.length >= 2 && isFinite(a[0]) && isFinite(a[1])).map(a => [a[0], a[1]]);
    if (pts.length >= (closed ? 3 : 2)) { o.points = pts; commit('geometry'); renderProps(); }
  };
  d.append(h('div', { class: 'accb' }, ta, h('div', { class: 'note' }, 'Her satıra "x, y" (µm). Değiştirip alanın dışına tıklayın.')));
  return d;
}

function thermalBCForm(t, onchange) {
  const kinds = [['adiabatic', 'Adyabatik (yalıtılmış)'], ['temperature', 'Sabit sıcaklık'], ['convection', 'Konveksiyon'], ['flux', 'Isı akısı']];
  const rows = [row('Koşul', sel(kinds, t.kind || 'adiabatic', v => { t.kind = v; t.T = t.T ?? 300; t.h = t.h ?? 10; t.Tinf = t.Tinf ?? 300; t.q = t.q ?? 0; onchange(); }))];
  if (t.kind === 'temperature') rows.push(row('Sıcaklık T', withUnit(numIn(t.T ?? 300, v => { t.T = isFinite(v) ? v : 300; commit(); }), 'K')));
  if (t.kind === 'convection') {
    rows.push(row('h', withUnit(numIn(t.h ?? 10, v => { t.h = isFinite(v) ? v : 10; commit(); }), 'W/m²K')));
    rows.push(row('T∞', withUnit(numIn(t.Tinf ?? 300, v => { t.Tinf = isFinite(v) ? v : 300; commit(); }), 'K')));
  }
  if (t.kind === 'flux') rows.push(row('q (içeri +)', withUnit(numIn(t.q ?? 0, v => { t.q = isFinite(v) ? v : 0; commit(); }), 'W/cm²')));
  return frm(...rows);
}

// ------------------------------------------------------------------ simülasyon ayarları
function acc(id, title, enabledFlag, build) {
  const d = h('details', { class: 'acc' });
  if (openAcc.has(id)) d.open = true;
  d.ontoggle = () => { if (d.open) openAcc.add(id); else openAcc.delete(id); };
  const tag = enabledFlag === undefined ? '' : h('span', { class: 'tag' + (enabledFlag ? ' on' : '') }, enabledFlag ? 'açık' : 'kapalı');
  d.append(h('summary', {}, title, tag));
  const b = h('div', { class: 'accb' });
  build(b);
  d.append(b);
  return d;
}

export function renderSettings() {
  const body = document.getElementById('setBody');
  const scroll = body.scrollTop;
  body.innerHTML = '';
  const S = state.project.settings;
  const D = state.project.domain;
  const ch = () => commit('settings');
  const rer = () => { commit('settings'); renderSettings(); };

  body.append(acc('general', 'Genel ve simülasyon alanı', undefined, b => {
    b.append(frm(
      row('Proje adı', txtIn(state.project.name, v => { state.project.name = v; ch(); })),
      row('Ortam sıcaklığı', withUnit(numIn(S.T, v => { S.T = isFinite(v) && v > 0 ? v : 300; ch(); }), 'K')),
      row('x aralığı (µm)', numIn(D.x0, v => { if (isFinite(v)) { D.x0 = v; commit('geometry'); } }), numIn(D.x1, v => { if (isFinite(v)) { D.x1 = v; commit('geometry'); } })),
      row('y aralığı (µm)', numIn(D.y0, v => { if (isFinite(v)) { D.y0 = v; commit('geometry'); } }), numIn(D.y1, v => { if (isFinite(v)) { D.y1 = v; commit('geometry'); } })),
    ));
    const fit = h('button', {}, 'Alanı geometriye sığdır');
    fit.onclick = () => emit('fitDomain');
    b.append(fit, h('div', { class: 'note' }, 'y ekseni aşağı doğru artar (derinlik). Işık üst kenardan (y0) girer. Boş (çizilmemiş) alan optikte havadır, elektrik/ısıl analizde dışarıda kalır.'));
  }));

  body.append(acc('mesh', 'Ağ (mesh)', undefined, b => {
    const m = S.mesh;
    b.append(frm(
      row('Maks. eleman boyutu', withUnit(numIn(m.maxSize, v => { m.maxSize = v > 0 ? v : 0.25; ch(); }), 'µm')),
      row('En küçük açı', withUnit(numIn(m.minAngle, v => { m.minAngle = Math.min(33, Math.max(15, v || 28)); ch(); }), '°')),
      row('Katkı tabanlı inceltme', chk(m.dopingRefine, v => { m.dopingRefine = v; ch(); })),
      row('İnceltme seviyesi', numIn(m.refineLevels, v => { m.refineLevels = Math.max(0, Math.min(8, Math.round(v || 0))); ch(); })),
      row('En küçük eleman', withUnit(numIn(m.minSize, v => { m.minSize = v > 0 ? v : 0.002; ch(); }), 'µm')),
      row('Maks. düğüm sayısı', numIn(m.maxNodes, v => { m.maxNodes = Math.max(1000, Math.round(v || 60000)); ch(); })),
    ));
    b.append(h('div', { class: 'note' }, 'Kısıtlı Delaunay üçgenleme (Triangle). Eklemler net katkı değişimine göre otomatik inceltilir.'));
  }));

  const o = S.optics;
  body.append(acc('optics', 'Optik (ışık)', o.enabled, b => {
    b.append(frm(
      row('Aydınlatma', chk(o.enabled, v => { o.enabled = v; rer(); }, 'etkin')),
      row('Model', sel([['beer', 'Beer-Lambert (ışın, hızlı)'], ['helmholtz', 'Helmholtz dalga denklemi (FEM)']], o.model, v => { o.model = v; rer(); })),
      row('Spektrum', sel([['mono', 'Monokromatik'], ['am15', 'Güneş AM1.5G']], o.spectrum, v => { o.spectrum = v; rer(); })),
    ));
    if (o.spectrum === 'am15') {
      b.append(frm(
        row('Güneş sayısı', withUnit(numIn(o.suns, v => { o.suns = v > 0 ? v : 1; ch(); }), '× 100 mW/cm²')),
        row('λ aralığı (nm)', numIn(o.lambdaMin, v => { o.lambdaMin = v || 300; ch(); }), numIn(o.lambdaMax, v => { o.lambdaMax = v || 1100; ch(); })),
        row('Dalga boyu sayısı', numIn(o.nLambda, v => { o.nLambda = Math.max(1, Math.min(60, Math.round(v || 12))); ch(); })),
        row('Gösterilecek λ', withUnit(numIn(o.wavelength, v => { o.wavelength = v || 600; ch(); }), 'nm')),
      ));
    } else {
      b.append(frm(
        row('Dalga boyu λ', withUnit(numIn(o.wavelength, v => { o.wavelength = v || 600; ch(); }), 'nm')),
        row('Şiddet', withUnit(numIn(o.intensity, v => { o.intensity = v >= 0 ? v : 0.1; ch(); }), 'W/cm²')),
      ));
    }
    b.append(frm(
      row('Geliş açısı', withUnit(numIn(o.angle, v => { o.angle = Math.max(-80, Math.min(80, v || 0)); ch(); }), '°')),
      row('Işın', sel([['plane', 'Düzlem dalga'], ['gaussian', 'Gauss ışını']], o.beam, v => { o.beam = v; rer(); })),
    ));
    if (o.beam === 'gaussian') {
      b.append(frm(
        row('Merkez x / genişlik w', numIn(o.beamCenter, v => { o.beamCenter = isFinite(v) ? v : 0; ch(); }), numIn(o.beamWidth, v => { o.beamWidth = v > 0 ? v : 1; ch(); })),
      ));
    }
    if (o.model === 'helmholtz') {
      b.append(frm(
        row('Dalga boyu başına nokta', numIn(o.ppw, v => { o.ppw = Math.max(4, Math.min(30, v || 10)); ch(); })),
        row('Yan sınırlar', sel([['symmetric', 'Simetri (Neumann)'], ['absorbing', 'Soğurucu (Robin)']], o.sides, v => { o.sides = v; ch(); })),
        row('Maks. optik düğüm', numIn(o.maxNodes, v => { o.maxNodes = Math.max(1e4, Math.round(v || 250000)); ch(); })),
      ));
      b.append(h('div', { class: 'note' }, 'TE (Ez) skaler dalga denklemi ∇²E + k₀²εE = 0; üstten gelen dalga Robin koşuluyla girer. Girişim, kırınım ve yansıma önleyici kaplamalar modellenir. Ağ dalga boyuna göre ayrıca üretilir; büyük alanlarda ağır olabilir.'));
    } else {
      b.append(h('div', { class: 'note' }, 'Düşey ışınlar boyunca e^(−αz) soğurma, arayüzlerde Fresnel kaybı. Girişim ve kırınım ihmal edilir.'));
    }
  }));

  const e = S.electrical;
  body.append(acc('electrical', 'Elektrik (sürüklenme-difüzyon)', e.enabled, b => {
    b.append(frm(
      row('Elektriksel çözüm', chk(e.enabled, v => { e.enabled = v; rer(); }, 'etkin')),
      row('SRH rekombinasyon', chk(e.models.srh, v => { e.models.srh = v; ch(); })),
      row('Işınımsal rek.', chk(e.models.rad, v => { e.models.rad = v; ch(); })),
      row('Auger rek.', chk(e.models.auger, v => { e.models.auger = v; ch(); })),
      row('Katkıya bağlı mobilite', chk(e.models.mobility, v => { e.models.mobility = v; ch(); })),
    ));
    const sw = e.sweep;
    const names = electrodeNames();
    if (!names.includes(sw.electrode)) sw.electrode = names[names.length - 1] || '';
    b.append(h('div', { class: 'sect' }, 'I-V taraması'));
    b.append(frm(
      row('Tarama', chk(sw.enabled, v => { sw.enabled = v; rer(); }, 'etkin')),
      row('Elektrot', sel(names.length ? names.map(n => [n, n]) : [['', '(elektrot yok)']], sw.electrode, v => { sw.electrode = v; ch(); })),
      row('Başlangıç / bitiş', numIn(sw.start, v => { sw.start = isFinite(v) ? v : 0; ch(); }), numIn(sw.stop, v => { sw.stop = isFinite(v) ? v : 1; ch(); })),
      row('Adım', withUnit(numIn(sw.step, v => { sw.step = Math.abs(v) > 1e-4 ? Math.abs(v) : 0.05; ch(); }), 'V')),
      row('Karanlık I-V', chk(e.darkIV, v => { e.darkIV = v; ch(); }, 'ışık açıkken de hesapla')),
    ));
    b.append(h('div', { class: 'note' }, 'Haritalar, elektrot özelliklerinde girilen gerilimlerdeki çalışma noktasını gösterir. Akımlar birim derinlik başınadır (A/cm).'));
  }));

  const t = S.thermal;
  body.append(acc('thermal', 'Isıl (ısı denklemi)', t.enabled, b => {
    b.append(frm(
      row('Isıl çözüm', chk(t.enabled, v => { t.enabled = v; rer(); }, 'etkin')),
      row('Çözüm türü', sel([['steady', 'Kararlı hal'], ['transient', 'Geçici (zamana bağlı)']], t.mode, v => { t.mode = v; rer(); })),
    ));
    if (t.mode === 'transient') {
      b.append(frm(
        row('Süre', withUnit(numIn(t.time, v => { t.time = v > 0 ? v : 1e-4; ch(); }), 's')),
        row('Zaman adımı sayısı', numIn(t.steps, v => { t.steps = Math.max(1, Math.min(2000, Math.round(v || 50))); ch(); })),
      ));
    }
    b.append(frm(
      row('Isı kaynakları', chk(t.includeElectrical, v => { t.includeElectrical = v; ch(); }, 'elektriksel'), chk(t.includeOptical, v => { t.includeOptical = v; ch(); }, 'optik')),
    ));
    for (const [k, lbl] of [['top', 'Üst yüzeyler'], ['bottom', 'Alt yüzeyler'], ['left', 'Sol yüzeyler'], ['right', 'Sağ yüzeyler']]) {
      const sd = t.sides[k] = t.sides[k] || { kind: 'adiabatic' };
      const c = h('div', { class: 'card' });
      c.append(h('div', { class: 'unit', style: 'margin-bottom:3px' }, lbl));
      c.append(thermalBCForm(sd, rer));
      b.append(c);
    }
    b.append(h('div', { class: 'note' }, 'Kenar koşulları dış normali o yöne bakan açık yüzeylere uygulanır. Kaynaklar: Joule ısısı (−J·∇φ), rekombinasyon/üretim enerjisi, Peltier/Thomson ısısı (alan teorisi açıkken), soğurulan optik güç ve bölgelerdeki hacimsel ısı kaynakları.'));
  }));

  const ph = S.physics = S.physics || { model: 'field', bgn: true, thermoelectric: true, opticalShift: true };
  const cp = S.coupling = S.coupling || { enabled: true, maxIter: 12, tol: 0.01, relax: 0.8, sweep: 'self', compareIso: false };
  body.append(acc('physics', 'Alan teorisi ve k↔r bağlaşımı', ph.model === 'field', b => {
    b.append(frm(
      row('Malzeme tepkisi', sel([['field', 'k-uzayı alan teorisi (SCBA + Kubo)'], ['db', 'Sabit veritabanı (basit)']], ph.model, v => { ph.model = v; rer(); })),
    ));
    if (ph.model === 'field') {
      b.append(frm(
        row('Bant aralığı daralması', chk(ph.bgn, v => { ph.bgn = v; ch(); }, 'COHSEX + plazmon kutbu')),
        row('Termoelektrik', chk(ph.thermoelectric, v => { ph.thermoelectric = v; ch(); }, 'Seebeck, Peltier/Thomson')),
        row('Soğurma kenarı', chk(ph.opticalShift, v => { ph.opticalShift = v; ch(); }, 'Eg(T) ile kayar (AHC)')),
      ));
    }
    b.append(h('div', { class: 'sect' }, 'Öz-uyumlu geri besleme (k ↔ r)'));
    b.append(frm(
      row('Döngü', chk(cp.enabled, v => { cp.enabled = v; rer(); }, 'etkin (kararlı ısıl çözümde)')),
      row('En çok iterasyon', numIn(cp.maxIter, v => { cp.maxIter = Math.max(1, Math.min(60, Math.round(v || 12))); ch(); })),
      row('Tolerans max|ΔT|', withUnit(numIn(cp.tol, v => { cp.tol = v > 0 ? v : 0.01; ch(); }), 'K')),
      row('Gevşetme ω', numIn(cp.relax, v => { cp.relax = Math.min(1, Math.max(0.05, v || 0.8)); ch(); })),
      row('I-V sıcaklığı', sel([['self', 'Her noktada öz-uyumlu'], ['frozen', 'Çalışma noktasının T haritası'], ['iso', 'İzotermal (ortam T)']], cp.sweep, v => { cp.sweep = v; ch(); })),
      row('Karşılaştırma', chk(cp.compareIso, v => { cp.compareIso = v; ch(); }, 'izotermal I-V de çiz')),
    ));
    if (!t.enabled || t.mode === 'transient') {
      b.append(h('div', { class: 'note' }, t.enabled ? 'Geçici ısıl çözümde κ(T,N) ve c_p(T) k-uzayından güncellenir; tam elektro-ısıl geri besleme yalnızca kararlı halde yapılır.'
        : 'Geri besleme için Isıl çözümü (kararlı hal) etkinleştirin.'));
    }
    b.append(h('div', { class: 'note', html:
      '<b>k-uzayı:</b> her malzeme için Green fonksiyonu G(k,ε) öz-uyumlu Born yaklaşımıyla (fonon, RPA-perdelenmiş safsızlık, alaşım) çözülür; ' +
      'Kubo–Greenwood iletkenliğinden μ(T,N), Seebeck ve Lorenz; fonon öz-enerjisinden κ_L(T,N); COHSEX\'ten BGN; AHC\'den Eg(T) elde edilir (tablolar bir kez hesaplanıp önbelleğe alınır).<br>' +
      '<b>r-uzayı:</b> sürüklenme-difüzyon ve ısı denklemi bu katsayıları yerel T(r), N(r) ile kullanır; ısıl çözümden gelen T(r) elektriğe ve optiğe geri beslenir, döngü max|ΔT| toleransın altına inene dek sürer.' }));
  }));
  body.scrollTop = scroll;
}

// ------------------------------------------------------------------ malzeme düzenleyici
export function openMaterialEditor(initial, tab) {
  const modal = document.getElementById('modal');
  const mb = document.getElementById('modalBody');
  document.getElementById('modalTitle').textContent = 'Malzeme parametreleri';
  modal.querySelector('.mbox').classList.add('wide');
  modal.hidden = false;
  let cur = initial || (state.selection && findObj(state.selection) && findObj(state.selection).obj.material) || 'Si';
  let curTab = tab || 'macro';
  const render = () => {
    mb.innerHTML = '';
    const m = state.matByKey[cur];
    const ov = state.project.materialOverrides[cur] = state.project.materialOverrides[cur] || {};
    const top = h('div', { style: 'display:flex;gap:10px;align-items:center;margin-bottom:6px' },
      'Malzeme:', sel(materialOptions(), cur, v => { cur = v; render(); }));
    const reset = h('button', {}, 'Varsayılana döndür');
    reset.onclick = () => { delete state.project.materialOverrides[cur]; commit('materials'); render(); };
    top.append(reset);
    mb.append(top);
    if (!m) return;
    const hasFt = !!(m.ft && m.ft.length);
    if (!hasFt && curTab !== 'macro') curTab = 'macro';
    const tabs = h('div', { class: 'btabs mtabs' });
    for (const [k, t] of [['macro', 'Makroskobik'], ['micro', 'Mikroskobik (alan teorisi)'], ['kspace', 'k-uzayı analizi']]) {
      const b = h('button', { class: curTab === k ? 'active' : '' }, t);
      if (k !== 'macro' && !hasFt) b.disabled = true;
      b.onclick = () => { curTab = k; render(); };
      tabs.append(b);
    }
    mb.append(tabs);
    const pane = h('div');
    mb.append(pane);
    if (curTab === 'micro') { renderMicro(pane, m, ov); return; }
    if (curTab === 'kspace') { renderAnalysis(pane, cur); return; }
    const tb = h('table', { class: 'kv' });
    tb.append(h('tr', {}, h('th', {}, 'Parametre'), h('th', {}, 'Varsayılan'), h('th', {}, 'Kullanılan'), h('th', {}, 'Birim')));
    for (const [k, p] of Object.entries(m.params)) {
      const inp = numIn(ov[k] ?? '', v => {
        if (v === null || !isFinite(v)) delete ov[k]; else ov[k] = v;
        commit('materials');
      }, { ph: fmtNum(p.value, 4), width: '110px' });
      tb.append(h('tr', {}, h('td', {}, p.label), h('td', { class: 'num' }, fmtNum(p.value, 4)), h('td', {}, inp), h('td', { class: 'unit' }, p.unit)));
    }
    pane.append(tb);
    if (m.ni) pane.append(h('div', { class: 'note' }, `İçsel taşıyıcı yoğunluğu (300 K, varsayılan): nᵢ ≈ ${fmtNum(m.ni, 3)} cm⁻³`));
    pane.append(h('div', { class: 'note' }, 'Boş bırakılan alanlarda varsayılan değer kullanılır. Değişiklikler projeyle birlikte kaydedilir. Optik sabitler (n, k) dahili tablolardan alınır.'));
    if (hasFt) {
      pane.append(h('div', { class: 'note', html: '<b>Alan teorisi modeli açıkken</b> (Simülasyon ayarları → Alan teorisi): μn, μp, k, Nc, Nv, Eg(T), c_p(T) ve B(T) ' +
        'k-uzayı hesabından gelir. Burada bir değer girerseniz o değer <b>300 K sabitlemesi</b> olur; sıcaklık ve katkı bağımlılığı yine alan teorisinden hesaplanır. ' +
        'Mikroskobik girdileri (etkin kütleler, deformasyon potansiyelleri, fonon verileri) <i>Mikroskobik</i> sekmesinden değiştirip sonuçları <i>k-uzayı analizi</i> sekmesinde görebilirsiniz.' }));
    } else {
      pane.append(h('div', { class: 'note' }, 'Mobilite elle girilirse katkıya bağlı model o taşıyıcı için kapanır.'));
    }
  };
  render();
}
