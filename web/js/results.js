// Sonuç görünümü: alan haritaları, renk çubuğu, vektörler, grafikler ve özet
import { api, decodeF32 } from './api.js';
import { lut, cssColor } from './colormaps.js';
import { state, emit, fmtNum } from './state.js';
import { drawChart, attachHover } from './charts.js';

const CUT_PRESETS = {
  band: { label: 'Bant diyagramı', keys: ['Ec', 'Ev', 'EFn', 'EFp'], yLabel: 'Enerji (eV)', log: false,
    names: { Ec: 'Ec', Ev: 'Ev', EFn: 'EFn', EFp: 'EFp' }, colors: { Ec: '#4aa3ff', Ev: '#ff5f6d', EFn: '#7dff9a', EFp: '#ffb547' }, dash: { EFn: [6, 3], EFp: [6, 3] } },
  carriers: { label: 'Taşıyıcılar ve katkı', keys: ['n', 'p', 'Nd', 'Na'], yLabel: 'Yoğunluk (cm⁻³)', log: true,
    dash: { Nd: [4, 3], Na: [4, 3] } },
  psi: { label: 'Potansiyel ψ', keys: ['psi'], yLabel: 'ψ (V)', log: false },
  gen: { label: 'Üretim / rekombinasyon', keys: ['G', 'R', 'Rrad'], yLabel: 'cm⁻³·s⁻¹', log: true },
  temp: { label: 'Sıcaklık', keys: ['T'], yLabel: 'T (K)', log: false },
  mob: { label: 'Mobilite μ(T,N) (k-uzayı)', keys: ['mun', 'mup'], yLabel: 'μ (cm²/V·s)', log: true },
  seeb: { label: 'Seebeck S (k-uzayı)', keys: ['Sn', 'Sp'], yLabel: 'S (mV/K)', log: false },
  egl: { label: 'Yerel Eg(T,N) ve BGN', keys: ['Eg_loc'], yLabel: 'Eg (eV)', log: false },
  optic: { label: 'Optik alan |E|²', keys: ['E2'], yLabel: '|E|²/|E₀|²', log: false },
  field: { label: 'Seçili harita alanı', keys: [], yLabel: '', log: false },
};

// log ölçekte otomatik aralığın en fazla kaç onluk göstereceği (gölge/boşluk bölgeleri ölçeği ezmesin)
const LOG_DECADES = { G: 8, Pabs: 8, Jmag: 10, Jnmag: 10, Jpmag: 10, Emag: 8, qmag: 8 };

export class ResultsView {
  constructor(editor) {
    this.ed = editor;
    this.summary = null;
    this.fields = {};
    this.fieldKey = null;
    this.raster = null;
    this.img = null;
    this.opts = { scale: 'auto', cmap: 'auto', vec: '', mesh: false, min: '', max: '', snap: null };
    this.vectors = null;
    this.meshEdges = null;
    this.cut = { id: null, preset: 'band', data: null };
    this.iv = { electrode: null, ymode: 'I' };
    this.thc = { mode: 'dT' };
    this._pxReq = 0;
    for (const id of ['ivChart', 'cutChart', 'specChart', 'thChart']) attachHover(document.getElementById(id));
  }

  get has() { return !!this.summary; }

  clear() {
    this.summary = null; this.raster = null; this.img = null; this.vectors = null; this.meshEdges = null;
    this.cut.data = null;
    this.renderBar(); this.renderSummary(); this.renderCharts();
  }

  async load() {
    this.summary = await api.get('/api/result/summary');
    this.fields = {};
    for (const f of this.summary.fields || []) this.fields[f.key] = f;
    if (!this.fields[this.fieldKey]) {
      const s = state.project.settings;
      const th = this.summary.thermal;
      const hot = th && isFinite(th.Tmax) && th.Tmax - s.T > 0.05;  // belirgin ısınma varsa önce sıcaklık
      const order = hot ? ['T', 'G', 'Jmag', 'psi', 'n', 'E2']
        : s.optics.enabled ? ['G', 'Jmag', 'psi', 'T'] : ['psi', 'n', 'Jmag', 'T'];
      this.fieldKey = order.find(k => this.fields[k]) || Object.keys(this.fields)[0] || null;
    }
    if (this.opts.vec && !(this.summary.vectors || []).some(v => v.key === this.opts.vec)) this.opts.vec = '';
    this.opts.snap = null;
    this.meshEdges = null;
    this.vectors = null;
    const iv = this.summary.iv;
    if (iv) this.iv.electrode = iv.electrode;
    this.renderBar();
    this.renderSummary();
    await this.fetchField();
    if (this.opts.vec) await this.fetchVectors();
    if (this.opts.mesh) await this.fetchMesh();
    if (!this.cut.id && state.project.cuts.length) this.cut.id = state.project.cuts[0].id;
    await this.computeCut();
    this.renderCharts();
  }

  // ------------------------------------------------------------ alan verisi
  pxWanted() {
    const d = state.project.domain;
    const span = Math.max(d.x1 - d.x0, d.y1 - d.y0) * this.ed.view.scale;
    return Math.max(200, Math.min(1400, Math.round(span / 100) * 100));
  }
  async fetchField() {
    if (!this.fieldKey) { this.raster = null; this.img = null; this.ed.redraw(); return; }
    const px = this.pxWanted();
    this._pxReq = px;
    const snap = this.fieldKey === 'T' && this.opts.snap !== null ? `&snap=${this.opts.snap}` : '';
    const r = await api.get(`/api/result/field?key=${encodeURIComponent(this.fieldKey)}&px=${px}${snap}`);
    r.values = decodeF32(r.data);
    delete r.data;
    this.raster = r;
    this.buildImage();
    this.ed.redraw();
  }
  onView() {
    if (!this.has || state.mode !== 'results') return;
    clearTimeout(this._vt);
    this._vt = setTimeout(() => {
      if (this.pxWanted() > this._pxReq * 1.4) this.fetchField().catch(() => {});
    }, 300);
  }
  async fetchVectors() {
    if (!this.opts.vec) { this.vectors = null; return; }
    this.vectors = await api.get(`/api/result/vectors?key=${this.opts.vec}&n=34`);
    this.ed.redraw();
  }
  async fetchMesh() {
    const r = await api.get('/api/result/mesh');
    this.meshEdges = decodeF32(r.edges);
    this.ed.redraw();
  }

  scaleMode() {
    const f = this.fields[this.fieldKey];
    if (this.opts.scale !== 'auto') return this.opts.scale;
    return f ? f.scale : 'lin';
  }
  cmapName() {
    if (this.opts.cmap !== 'auto') return this.opts.cmap;
    const m = this.scaleMode();
    if (m === 'symlog' || m === 'div') return 'coolwarm';
    if (this.fieldKey === 'T' || this.fieldKey === 'Q') return 'inferno';
    if (this.fieldKey === 'E2' || this.fieldKey === 'G' || this.fieldKey === 'Pabs') return 'turbo';
    return 'viridis';
  }
  // değer -> [0,1] dönüşümü
  makeTransform() {
    const r = this.raster;
    const v = r.values;
    const mode = this.scaleMode();
    let lo = Infinity, hi = -Infinity, amax = 0, pmin = Infinity;
    for (let i = 0; i < v.length; i++) {
      const a = v[i];
      if (!isFinite(a)) continue;
      if (a < lo) lo = a;
      if (a > hi) hi = a;
      const b = Math.abs(a);
      if (b > amax) amax = b;
      if (a > 0 && a < pmin) pmin = a;
    }
    if (!isFinite(lo)) { lo = 0; hi = 1; }
    const umin = this.opts.min !== '' ? parseFloat(this.opts.min) : NaN;
    const umax = this.opts.max !== '' ? parseFloat(this.opts.max) : NaN;
    let T, inv, a, b;
    if (mode === 'log') {
      hi = isFinite(umax) ? umax : hi;
      const lmax = Math.log10(Math.max(hi, 1e-300));
      let lmin = Math.log10(Math.max(isFinite(umin) ? umin : pmin, 1e-300));
      if (!isFinite(umin)) lmin = Math.max(lmin, lmax - (LOG_DECADES[this.fieldKey] || 30));
      if (lmax - lmin < 1e-9) lmin = lmax - 1;
      a = lmin; b = lmax;
      T = x => x > 0 ? (Math.log10(x) - a) / (b - a) : 0;
      inv = t => Math.pow(10, a + t * (b - a));
    } else if (mode === 'symlog') {
      const m = isFinite(umax) ? Math.abs(umax) : amax || 1;
      const c = Math.max(m * 1e-15, 1e-300);
      const g = x => Math.sign(x) * Math.log10(1 + Math.abs(x) / c);
      const G = g(m);
      T = x => 0.5 + 0.5 * g(x) / G;
      inv = t => { const y = (2 * t - 1) * G; return Math.sign(y) * c * (Math.pow(10, Math.abs(y)) - 1); };
      a = -m; b = m;
    } else if (mode === 'div') {
      const m = isFinite(umax) ? Math.abs(umax) : amax || 1;
      a = -m; b = m;
      T = x => (x - a) / (b - a);
      inv = t => a + t * (b - a);
    } else {
      a = isFinite(umin) ? umin : lo; b = isFinite(umax) ? umax : hi;
      // neredeyse sabit alanlarda (ör. ΔT≈1e-5 K) float32 nicemlemesi bant bant görünmesin
      const span = 1e-5 * Math.max(Math.abs(a), Math.abs(b));
      if (b - a < span || b - a < 1e-300) {
        const c = 0.5 * (a + b), hw = 0.5 * Math.max(span, 1e-300) || 0.5;
        a = c - hw; b = c + hw;
      }
      T = x => (x - a) / (b - a);
      inv = t => a + t * (b - a);
    }
    return { T, inv, mode, a, b };
  }
  buildImage() {
    const r = this.raster;
    if (!r) return;
    const { nx, ny, values } = r;
    const tr = this.makeTransform();
    this.tr = tr;
    const L = lut(this.cmapName());
    if (!this.img) this.img = document.createElement('canvas');
    this.img.width = nx; this.img.height = ny;
    const c = this.img.getContext('2d');
    const im = c.createImageData(nx, ny);
    const d = im.data;
    for (let i = 0; i < values.length; i++) {
      const v = values[i];
      if (!isFinite(v)) { d[4 * i + 3] = 0; continue; }
      let t = tr.T(v);
      t = t < 0 ? 0 : t > 1 ? 1 : t;
      const k = (t * 255) | 0;
      d[4 * i] = L[3 * k]; d[4 * i + 1] = L[3 * k + 1]; d[4 * i + 2] = L[3 * k + 2]; d[4 * i + 3] = 255;
    }
    c.putImageData(im, 0, 0);
  }
  valueAt(x, y) {
    const r = this.raster;
    if (!r) return null;
    const [x0, y0, x1, y1] = r.domain;
    const i = Math.floor((x - x0) / (x1 - x0) * r.nx);
    const j = Math.floor((y - y0) / (y1 - y0) * r.ny);
    if (i < 0 || j < 0 || i >= r.nx || j >= r.ny) return null;
    const v = r.values[j * r.nx + i];
    return isFinite(v) ? v : null;
  }
  readout(x, y) {
    if (state.mode !== 'results' || !this.raster) return '';
    const v = this.valueAt(x, y);
    const f = this.fields[this.fieldKey];
    if (v === null || !f) return '';
    return `${f.label} = ${fmtNum(v, 4)} ${f.unit}`;
  }

  // ------------------------------------------------------------ çizim
  draw(ctx, ed) {
    if (!this.img || !this.raster) return;
    const [x0, y0, x1, y1] = this.raster.domain;
    const [sx0, sy0] = ed.w2s(x0, y0);
    const [sx1, sy1] = ed.w2s(x1, y1);
    ctx.imageSmoothingEnabled = true;
    ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(this.img, sx0, sy0, sx1 - sx0, sy1 - sy0);
  }
  drawOverlay(ctx, ed) {
    if (this.opts.mesh && this.meshEdges) {
      const e = this.meshEdges;
      const { scale, ox, oy } = ed.view;
      ctx.strokeStyle = 'rgba(255,255,255,0.22)';
      ctx.lineWidth = 0.5;
      ctx.beginPath();
      for (let i = 0; i < e.length; i += 4) {
        ctx.moveTo(ox + e[i] * scale, oy + e[i + 1] * scale);
        ctx.lineTo(ox + e[i + 2] * scale, oy + e[i + 3] * scale);
      }
      ctx.stroke();
    }
    if (this.vectors && this.opts.vec) this.drawVectors(ctx, ed);
    if (this.raster) this.drawColorbar(ctx, ed);
  }
  drawVectors(ctx, ed) {
    const v = this.vectors;
    let m = 0;
    for (let i = 0; i < v.vx.length; i++) m = Math.max(m, Math.hypot(v.vx[i], v.vy[i]));
    if (!m) return;
    const Lmax = v.step * ed.view.scale * 0.85;
    ctx.strokeStyle = 'rgba(255,255,255,0.85)';
    ctx.fillStyle = 'rgba(255,255,255,0.85)';
    ctx.lineWidth = 1.1;
    for (let i = 0; i < v.x.length; i++) {
      const mag = Math.hypot(v.vx[i], v.vy[i]);
      if (mag < m * 1e-8) continue;
      const rel = Math.pow(mag / m, 0.3);
      const L = Math.max(4, Lmax * rel);
      const ux = v.vx[i] / mag, uy = v.vy[i] / mag;
      const [cx, cy] = ed.w2s(v.x[i], v.y[i]);
      const ax = cx - ux * L / 2, ay = cy - uy * L / 2, bx = cx + ux * L / 2, by = cy + uy * L / 2;
      ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke();
      const h = Math.min(6, L * 0.4);
      ctx.beginPath();
      ctx.moveTo(bx, by);
      ctx.lineTo(bx - h * (ux * 0.9 - uy * 0.5), by - h * (uy * 0.9 + ux * 0.5));
      ctx.lineTo(bx - h * (ux * 0.9 + uy * 0.5), by - h * (uy * 0.9 - ux * 0.5));
      ctx.closePath(); ctx.fill();
    }
  }
  drawColorbar(ctx, ed) {
    const f = this.fields[this.fieldKey];
    const tr = this.tr;
    if (!f || !tr) return;
    const H = Math.min(320, ed.H * 0.6);
    const x = ed.W - 92, y = (ed.H - H) / 2, w = 14;
    ctx.fillStyle = 'rgba(11,14,19,0.78)';
    ctx.fillRect(x - 8, y - 30, 98, H + 46);
    const cm = this.cmapName();
    for (let i = 0; i < H; i++) {
      ctx.fillStyle = cssColor(cm, 1 - i / H);
      ctx.fillRect(x, y + i, w, 1.5);
    }
    ctx.strokeStyle = '#5d6b85';
    ctx.strokeRect(x + .5, y + .5, w, H);
    ctx.fillStyle = '#d6dde9';
    ctx.font = '10.5px Segoe UI, sans-serif';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';
    const n = 6;
    // dar aralıklarda (ör. 300.001–300.004 K) etiketler ayırt edilebilsin diye basamak sayısını artır
    let dig = 3;
    if (tr.mode === 'lin' || tr.mode === 'div') {
      const rel = Math.max(Math.abs(tr.a), Math.abs(tr.b)) / Math.max(tr.b - tr.a, 1e-300);
      dig = Math.max(3, Math.min(8, Math.ceil(Math.log10(rel * n)) + 1));
    }
    for (let k = 0; k <= n; k++) {
      const t = k / n;
      const val = tr.inv(t);
      const yy = y + (1 - t) * H;
      ctx.fillText(fmtNum(val, dig), x + w + 5, yy);
      ctx.fillRect(x + w, yy, 3, 1);
    }
    ctx.textAlign = 'left';
    ctx.textBaseline = 'bottom';
    ctx.font = '10.5px Segoe UI, sans-serif';
    ctx.fillStyle = '#aab4c6';
    const unit = f.unit ? `[${f.unit}]` : '';
    ctx.fillText(unit, x - 4, y - 16);
    ctx.fillText(tr.mode === 'log' ? 'log ölçek' : tr.mode === 'symlog' ? 'simetrik log' : '', x - 4, y - 4);
  }

  // ------------------------------------------------------------ üst çubuk
  renderBar() {
    const bar = document.getElementById('resbar');
    bar.innerHTML = '';
    if (state.mode !== 'results') return;
    if (!this.has) {
      bar.innerHTML = '<span class="unit">Sonuç yok — ▶ Simüle et</span>';
      return;
    }
    const groups = {};
    for (const f of Object.values(this.fields)) (groups[f.group] = groups[f.group] || []).push(f);
    const sel = document.createElement('select');
    for (const [g, arr] of Object.entries(groups)) {
      const og = document.createElement('optgroup');
      og.label = g;
      for (const f of arr) {
        const o = document.createElement('option');
        o.value = f.key; o.textContent = f.label + (f.unit ? ` [${f.unit}]` : '');
        if (f.key === this.fieldKey) o.selected = true;
        og.appendChild(o);
      }
      sel.appendChild(og);
    }
    sel.onchange = () => { this.fieldKey = sel.value; this.opts.min = ''; this.opts.max = ''; this.renderBar(); this.fetchField(); this.renderCharts(); };
    bar.append(lab('Alan', sel));
    const sc = mkSelect([['auto', 'oto'], ['lin', 'doğrusal'], ['log', 'log'], ['symlog', 'sim. log'], ['div', 'ıraksak']], this.opts.scale, v => { this.opts.scale = v; this.buildImage(); this.ed.redraw(); });
    bar.append(lab('Ölçek', sc));
    const cm = mkSelect([['auto', 'oto'], ['viridis', 'viridis'], ['inferno', 'inferno'], ['turbo', 'turbo'], ['coolwarm', 'coolwarm'], ['termal', 'termal']], this.opts.cmap, v => { this.opts.cmap = v; this.buildImage(); this.ed.redraw(); });
    bar.append(lab('Renk', cm));
    const mn = mkInput(this.opts.min, 'min', v => { this.opts.min = v; this.buildImage(); this.ed.redraw(); });
    const mx = mkInput(this.opts.max, 'maks', v => { this.opts.max = v; this.buildImage(); this.ed.redraw(); });
    bar.append(lab('Aralık', mn, mx));
    const vecs = [['', '—'], ...(this.summary.vectors || []).map(v => [v.key, v.label])];
    const vs = mkSelect(vecs, this.opts.vec, v => { this.opts.vec = v; this.fetchVectors(); this.ed.redraw(); });
    bar.append(lab('Vektör', vs));
    const mc = document.createElement('input');
    mc.type = 'checkbox'; mc.checked = this.opts.mesh;
    mc.onchange = () => { this.opts.mesh = mc.checked; if (mc.checked && !this.meshEdges) this.fetchMesh(); this.ed.redraw(); };
    bar.append(lab('Ağ', mc));
    const th = this.summary.thermal;
    if (th && th.snapshots && th.snapshots.length && this.fieldKey === 'T') {
      const rng = document.createElement('input');
      rng.type = 'range'; rng.min = 0; rng.max = th.snapshots.length - 1;
      rng.value = this.opts.snap === null ? th.snapshots.length - 1 : this.opts.snap;
      const tl = document.createElement('span');
      tl.className = 'unit';
      const upd = () => { tl.textContent = `t = ${fmtNum(th.snapshots[+rng.value], 3)} s`; };
      upd();
      rng.oninput = () => { upd(); this.opts.snap = +rng.value; clearTimeout(this._st); this._st = setTimeout(() => this.fetchField(), 60); };
      bar.append(lab('Zaman', rng, tl));
    }
  }

  // ------------------------------------------------------------ özet
  renderSummary() {
    const el = document.getElementById('summaryPane');
    const s = this.summary;
    if (!s) { el.innerHTML = '<div class="empty">Simülasyon sonucu yok. Bir örnek açın veya geometri çizip ▶ Simüle et\'e basın.</div>'; return; }
    const cards = [];
    const m = s.mesh || {};
    cards.push(card('Ağ', kv([
      ['Düğüm / üçgen', `${m.nodes} / ${m.triangles}`],
      ['En küçük açı', `${fmtNum(m.minAngle, 3)}°`],
      ...(m.optic_nodes ? [['Optik ağ düğümü', m.optic_nodes]] : []),
    ])));
    const o = s.optics;
    if (o) {
      const rows = [['Model', o.model === 'helmholtz' ? 'Helmholtz (dalga optiği)' : 'Beer-Lambert (ışın)'],
        ['Üretim akımı üst sınırı Jph', `${fmtNum(o.Jph_total, 4)} mA/cm²`]];
      const sp = o.spectrum || [];
      if (sp.length === 1) {
        const r0 = sp[0];
        if (r0.R !== undefined) rows.push(['Yansıma R / Geçirgenlik T', `${fmtNum(r0.R, 3)} / ${fmtNum(r0.T, 3)}`]);
        for (const [k, a] of Object.entries(r0.A)) rows.push([`Soğurma — ${k}`, fmtNum(a, 3)]);
      } else if (sp.length > 1) {
        const tot = {};
        let pin = 0;
        for (const r of sp) { pin += r.Pin; for (const [k, a] of Object.entries(r.A)) tot[k] = (tot[k] || 0) + a * r.Pin; }
        for (const [k, a] of Object.entries(tot)) rows.push([`Toplam soğurma — ${k}`, `${fmtNum(100 * a / pin, 3)} %`]);
      }
      cards.push(card('Optik', kv(rows)));
    }
    if (s.contacts) {
      const w = (state.project.domain.x1 - state.project.domain.x0) * 1e-4;  // aygıt genişliği (elektriksel J için)
      let h = '<table class="kv"><tr><th>Elektrot</th><th>V</th><th>I (mA/cm)</th><th>I/W (mA/cm²)</th></tr>';
      for (const c of s.contacts) {
        h += `<tr><td>${esc(c.name)}${c.gate ? ' <span class="chip">kapı</span>' : c.type === 'schottky' ? ' <span class="chip">Schottky</span>' : ''}</td><td class="num">${fmtNum(c.V, 3)}</td><td class="num">${c.gate ? '—' : fmtNum(c.I * 1e3, 4)}</td><td class="num">${c.gate ? '—' : fmtNum(c.I * 1e3 / w, 4)}</td></tr>`;
      }
      h += '</table>';
      const e = s.electrical || {};
      const rows = [['Elektriksel güç ΣV·I', `${fmtNum(e.Pelec, 4)} W/cm`], ['Joule ısısı', `${fmtNum(e.Pjoule, 4)} W/cm`],
        ['Rekombinasyon/üretim ısısı', `${fmtNum(e.Prec, 4)} W/cm`]];
      if (e.thermo) rows.push(['Peltier/Thomson ısısı (net)', `${fmtNum(e.Ppel, 4)} W/cm`]);
      if (e.emission && e.emission.power !== undefined) {
        rows.push(['Işınımsal yayım gücü', `${fmtNum(e.emission.power, 4)} W/cm`]);
        rows.push(['İç kuantum verimi (IQE)', fmtNum(e.emission.IQE, 3)]);
        if (e.emission.Eph_mean !== undefined) rows.push(['Ortalama foton enerjisi (yerel Eg)', `${fmtNum(e.emission.Eph_mean, 4)} eV (λ ≈ ${fmtNum(1239.84 / e.emission.Eph_mean, 4)} nm)`]);
      }
      if (e.Tsemi && e.Tsemi[1] - e.Tsemi[0] > 1e-3) rows.push(['Yarıiletken sıcaklığı (elektrikte kullanılan)', `${fmtNum(e.Tsemi[0], 5)} – ${fmtNum(e.Tsemi[1], 5)} K`]);
      cards.push(card('Elektrik (çalışma noktası)', h + kv(rows)));
    }
    if (s.iv && s.iv.metrics && s.iv.metrics.kind === 'detector') {
      const mt = s.iv.metrics;
      const rows = [['Ölçüm gerilimi', `V(${s.iv.electrode}) = ${fmtNum(mt.Vbias, 3)} V`]];
      rows.push(['Fotoakım I_ph = |I_aydınlık − I_karanlık|', `${fmtNum(mt.Iph * 1e3, 4)} mA/cm`]);
      if (mt.Idark !== undefined) rows.push(['Karanlık akım', `${fmtNum(mt.Idark * 1e3, 4)} mA/cm`]);
      if (mt.R_AW !== undefined) rows.push(['Duyarlılık (responsivity)', `${fmtNum(mt.R_AW, 4)} A/W`]);
      if (mt.EQE !== undefined) rows.push(['Dış kuantum verimi (EQE)', `${fmtNum(100 * mt.EQE, 3)} %`]);
      if (mt.ratio !== undefined) rows.push(['Aydınlık / karanlık akım oranı', fmtNum(mt.ratio, 3)]);
      cards.push(card('Fotodedektör (aydınlık – karanlık I-V)', kv(rows)));
    } else if (s.iv && s.iv.metrics && Object.keys(s.iv.metrics).length) {
      const mt = s.iv.metrics;
      const rows = [];
      if (mt.Jsc_mAcm2 !== undefined) rows.push(['Jsc', `${fmtNum(mt.Jsc_mAcm2, 4)} mA/cm²`]);
      if (mt.Voc !== undefined) rows.push(['Voc', `${fmtNum(mt.Voc, 4)} V`]);
      if (mt.FF !== undefined) rows.push(['Dolum faktörü FF', fmtNum(mt.FF, 3)]);
      if (mt.eta !== undefined) rows.push(['Verim η', `${fmtNum(100 * mt.eta, 3)} %`]);
      if (mt.Pmax !== undefined) rows.push(['Pmax (Vmp)', `${fmtNum(mt.Pmax * 1e3, 4)} mW/cm (${fmtNum(mt.Vmp, 3)} V)`]);
      cards.push(card('Fotovoltaik (aydınlık I-V)', kv(rows)));
    }
    const th = s.thermal;
    if (th) {
      cards.push(card('Isıl', kv([
        ['En yüksek sıcaklık', `${fmtNum(th.Tmax, 5)} K`],
        ['Sıcaklık artışı ΔT', `${fmtNum(th.Tmax - state.project.settings.T, 4)} K`],
        ['Toplam ısı üretimi', `${fmtNum(th.P_total, 4)} W/cm`],
        ['Çözüm', th.mode === 'transient' ? 'geçici (transient)' : 'kararlı hal'],
        ...(th.kT ? [['Isıl iletkenlik', `κ(T,N) k-uzayından${th.mode !== 'transient' ? ` (Picard: ${th.picard} iterasyon)` : ''}`]] : []),
      ])));
    }
    const cp = s.coupling;
    if (cp && cp.enabled) {
      const hist = cp.history || [];
      const last = hist[hist.length - 1] || {};
      const first = hist[0] || {};
      const rows = [['Durum', cp.runaway ? '⚠ ısıl kaçak (döngü durduruldu)' : cp.converged ? '✓ yakınsadı' : '⚠ tam yakınsamadı'],
        ['İterasyon', `${cp.iterations} (ω = ${fmtNum(cp.relax, 2)}, tol = ${fmtNum(cp.tol, 2)} K)`],
        ['Son max|ΔT|', `${fmtNum(last.dTmax, 3)} K`],
        ['Öz-uyumlu Tmax', `${fmtNum(last.Tmax, 5)} K`]];
      if (first.I && last.I && s.contacts) {
        const nm = (s.contacts.find(c => !c.gate) || {}).name;
        if (nm && first.I[nm] !== undefined && Math.abs(first.I[nm]) > 0) {
          const ch = 100 * (last.I[nm] - first.I[nm]) / Math.abs(first.I[nm]);
          rows.push([`Akım değişimi (${nm}): izotermal → öz-uyumlu`, `${ch >= 0 ? '+' : ''}${fmtNum(ch, 3)} %`]);
        }
      }
      if (hist.some(r => r.optics)) rows.push(['Optik', 'soğurma kenarı T ile yeniden çözüldü']);
      cards.push(card('k↔r öz-uyumlu elektro-ısıl döngü', kv(rows)));
    }
    const phy = s.physics;
    if (phy) {
      let html = kv([['Malzeme tepkisi', phy.model === 'field' ? 'k-uzayı alan teorisi' : 'sabit veritabanı'],
        ...(phy.model === 'field' ? [['BGN / termoelektrik / optik kayma', [phy.bgn, phy.thermoelectric, phy.opticalShift].map(b => b ? 'açık' : 'kapalı').join(' / ')]] : [])]);
      const der = (s.derived || []).filter(d => d.category === 'semiconductor');
      if (der.length) {
        html += '<table class="kv"><tr><th>Malzeme</th><th>Eg (eV)</th><th>μn / μp</th><th>κ (W/cmK)</th><th>dEg/dT (meV/K)</th><th>BGN₁₉ (meV)</th></tr>';
        for (const d of der) {
          html += `<tr><td>${esc(d.key)}</td><td class="num">${fmtNum(d.Eg, 4)}</td><td class="num">${fmtNum(d.mun, 4)} / ${fmtNum(d.mup, 3)}</td><td class="num">${fmtNum(d.kth, 3)}</td><td class="num">${d.dEgdT !== undefined ? fmtNum(d.dEgdT * 1e3, 3) : '—'}</td><td class="num">${fmtNum(d.BGN_1e19, 3)}</td></tr>`;
        }
        html += '</table><div class="note">Ortam sıcaklığında, düşük katkıda türetilmiş değerler. Ayrıntılar: Malzemeler → k-uzayı analizi.</div>';
      }
      cards.push(card('Alan teorisi (k-uzayı)', html));
    }
    el.innerHTML = `<div class="sumgrid">${cards.join('')}</div>`;
  }

  // ------------------------------------------------------------ grafikler
  renderCharts() {
    this.renderIV();
    this.renderCutChart();
    this.renderSpectrum();
    this.renderThermal();
  }
  renderIV() {
    const ctl = document.getElementById('ivCtl');
    const cv = document.getElementById('ivChart');
    const iv = this.summary && this.summary.iv;
    ctl.innerHTML = '';
    if (!iv) { drawChart(cv, { series: [], empty: 'I-V taraması yok (Simülasyon ayarları → Elektrik → I-V taraması)' }); return; }
    const names = Object.keys(iv.curves[0].points[0].I);
    if (!names.includes(this.iv.electrode)) this.iv.electrode = iv.electrode;
    ctl.append(lab('Akım', mkSelect(names.map(n => [n, n]), this.iv.electrode, v => { this.iv.electrode = v; this.renderIV(); })));
    const hasT = iv.curves.some(c => c.points.some(p => p.Tmax !== undefined));
    const ymodes = [['I', 'I (mA/cm)'], ['J', 'J = I/W (mA/cm²)'], ['log', '|I| log']];
    if (hasT) ymodes.push(['T', 'Tmax (öz-ısınma)']);
    if (this.iv.ymode === 'T' && !hasT) this.iv.ymode = 'I';
    ctl.append(lab('Gösterim', mkSelect(ymodes, this.iv.ymode, v => { this.iv.ymode = v; this.renderIV(); })));
    const span = document.createElement('span');
    const MODE = { self: 'öz-uyumlu elektro-ısıl', frozen: 'çalışma noktası T haritası', iso: 'izotermal' };
    span.textContent = `Taranan elektrot: ${iv.electrode}` + (iv.mode ? ` · sıcaklık: ${MODE[iv.mode] || iv.mode}` : '');
    ctl.append(span);
    const w = (state.project.domain.x1 - state.project.domain.x0) * 1e-4;  // aygıt genişliği (elektriksel J için)
    const fac = this.iv.ymode === 'J' ? 1e3 / w : 1e3;
    const ymT = this.iv.ymode === 'T';
    const curves = ymT ? iv.curves.filter(c => c.points.some(p => p.Tmax !== undefined)) : iv.curves;
    const anyLight = iv.curves.some(c => c.label.startsWith('Aydınlık'));
    const series = curves.map(c => {
      const dark = anyLight && c.label.startsWith('Karanlık');
      const iso = c.mode === 'iso' && iv.mode !== 'iso';
      return {
        label: c.label, marker: !iso, color: dark ? '#8592a8' : iso && !anyLight ? '#4aa3ff' : '#ffb547',
        dash: iso ? [2, 3] : dark ? [5, 3] : [],
        x: c.points.map(p => p.V),
        y: c.points.map(p => {
          if (ymT) return p.Tmax ?? null;
          const v = p.I[this.iv.electrode] * fac; return this.iv.ymode === 'log' ? Math.abs(v) : v;
        }),
      };
    });
    const markers = [];
    const mt = iv.metrics || {};
    if (this.iv.ymode !== 'log' && !ymT && this.iv.electrode === iv.electrode) {
      if (mt.Voc !== undefined) markers.push({ x: mt.Voc, y: 0, label: `Voc=${fmtNum(mt.Voc, 3)} V`, color: '#7dff9a' });
      if (mt.Isc !== undefined) markers.push({ x: 0, y: mt.Isc * fac, label: `Isc`, color: '#7dff9a' });
    }
    drawChart(cv, {
      series, markers, logY: this.iv.ymode === 'log', xLabel: `V(${iv.electrode}) [V]`,
      yLabel: ymT ? 'Tmax [K]' : this.iv.ymode === 'J' ? 'J [mA/cm²]' : 'I [mA/cm]', legendLeft: true,
    });
  }
  async computeCut() {
    const cut = state.project.cuts.find(c => c.id === this.cut.id);
    if (!cut || !this.has) { this.cut.data = null; return; }
    const pr = CUT_PRESETS[this.cut.preset];
    const keys = this.cut.preset === 'field' ? [this.fieldKey] : pr.keys;
    this.cut.data = await api.post('/api/result/linecut', { p0: cut.points[0], p1: cut.points[1], keys, n: 500 });
    this.cut.keys = keys;
  }
  renderCutChart() {
    const ctl = document.getElementById('cutCtl');
    const cv = document.getElementById('cutChart');
    ctl.innerHTML = '';
    const cuts = state.project.cuts;
    if (!cuts.length) { drawChart(cv, { series: [], empty: 'Kesit çizgisi yok — sol araç çubuğundaki "Kesit" aracıyla A→B çizgisi çizin' }); return; }
    if (!cuts.some(c => c.id === this.cut.id)) this.cut.id = cuts[0].id;
    ctl.append(lab('Kesit', mkSelect(cuts.map(c => [c.id, c.name]), this.cut.id, async v => { this.cut.id = v; await this.computeCut(); this.renderCutChart(); })));
    ctl.append(lab('Gösterim', mkSelect(Object.entries(CUT_PRESETS).map(([k, p]) => [k, p.label]), this.cut.preset, async v => { this.cut.preset = v; await this.computeCut(); this.renderCutChart(); })));
    const d = this.cut.data;
    if (!this.has) { drawChart(cv, { series: [], empty: 'Önce simülasyonu çalıştırın' }); return; }
    if (!d) { drawChart(cv, { series: [], empty: 'Kesit hesaplanıyor…' }); return; }
    const pr = CUT_PRESETS[this.cut.preset];
    const series = [];
    let logY = pr.log;
    for (const k of this.cut.keys || []) {
      const ys = d.series[k];
      if (!ys) continue;
      const f = this.fields[k];
      series.push({ label: (pr.names && pr.names[k]) || (f ? f.label : k), x: d.s, y: ys,
        color: pr.colors && pr.colors[k], dash: pr.dash && pr.dash[k] });
      if (this.cut.preset === 'field' && f) logY = f.scale === 'log';
    }
    const f = this.fields[this.fieldKey];
    drawChart(cv, {
      series, logY, xLabel: 'A→B uzaklık [µm]',
      yLabel: this.cut.preset === 'field' && f ? `${f.label} [${f.unit}]` : pr.yLabel,
      empty: 'Bu kesitte veri yok',
    });
  }
  renderSpectrum() {
    const ctl = document.getElementById('specCtl');
    const cv = document.getElementById('specChart');
    ctl.innerHTML = '';
    const o = this.summary && this.summary.optics;
    if (!o) { drawChart(cv, { series: [], empty: 'Optik çözüm yok' }); return; }
    const sp = o.spectrum;
    const lam = sp.map(r => r.lambda);
    const series = [];
    for (const k of o.materials) series.push({ label: `A — ${k}`, x: lam, y: sp.map(r => r.A[k] || 0), marker: true });
    if (sp[0].R !== undefined) {
      series.push({ label: 'R (yansıma)', x: lam, y: sp.map(r => r.R), dash: [5, 3], marker: true, color: '#e6e6e6' });
      series.push({ label: 'T (geçirgenlik)', x: lam, y: sp.map(r => r.T), dash: [2, 3], marker: true, color: '#8592a8' });
    }
    const span = document.createElement('span');
    span.textContent = `Jph üst sınırı: ${fmtNum(o.Jph_total, 4)} mA/cm²` + (sp.length === 1 ? ` (tek dalga boyu ${sp[0].lambda} nm)` : '');
    ctl.append(span);
    drawChart(cv, { series, xLabel: 'Dalga boyu λ [nm]', yLabel: 'Oran', yRange: [0, 1.02] });
  }
  renderThermal() {
    const ctl = document.getElementById('thCtl');
    const cv = document.getElementById('thChart');
    ctl.innerHTML = '';
    const th = this.summary && this.summary.thermal;
    if (!th) { drawChart(cv, { series: [], empty: 'Isıl çözüm yok' }); return; }
    const cp = this.summary.coupling;
    if (th.mode !== 'transient' && cp && cp.enabled && cp.history && cp.history.length) {
      const hist = cp.history;
      const it = hist.map(r => r.it);
      ctl.append(lab('k↔r öz-uyum', mkSelect([['dT', 'max|ΔT| yakınsaması'], ['Tmax', 'Tmax'], ['P', 'Isı gücü (Joule, rek., Peltier)']], this.thc.mode, v => { this.thc.mode = v; this.renderThermal(); })));
      const sp = document.createElement('span');
      sp.textContent = cp.converged ? `${cp.iterations} iterasyonda yakınsadı` : cp.runaway ? 'ısıl kaçak' : 'tam yakınsamadı';
      ctl.append(sp);
      let spec;
      if (this.thc.mode === 'Tmax') {
        spec = { series: [{ label: 'Tmax', x: it, y: hist.map(r => r.Tmax), marker: true, color: '#ff8a3d' }], xLabel: 'İterasyon', yLabel: 'Tmax [K]', legendLeft: true };
      } else if (this.thc.mode === 'P') {
        spec = { series: [{ label: 'Toplam ısı', x: it, y: hist.map(r => r.P), marker: true, color: '#ff8a3d' },
          { label: 'Joule', x: it, y: hist.map(r => r.Pj ?? null), marker: true, color: '#4aa3ff' },
          { label: 'Rekombinasyon', x: it, y: hist.map(r => r.Pr ?? null), marker: true, color: '#7dff9a' },
          { label: 'Peltier/Thomson', x: it, y: hist.map(r => r.Ppel ?? null), marker: true, color: '#c38bff' }],
        xLabel: 'İterasyon', yLabel: 'Güç [W/cm]', legendLeft: true };
      } else {
        spec = { series: [{ label: 'max|ΔT|', x: it, y: hist.map(r => Math.max(r.dTmax, 1e-12)), marker: true, color: '#ffb547' },
          { label: 'tolerans', x: [it[0], it[it.length - 1]], y: [cp.tol, cp.tol], dash: [4, 3], color: '#8592a8' }],
        logY: true, xLabel: 'İterasyon', yLabel: 'max|ΔT| [K]' };
      }
      drawChart(cv, spec);
      return;
    }
    if (th.mode !== 'transient' || !th.series || th.series.length < 2) {
      drawChart(cv, { series: [], empty: `Kararlı hal çözümü: Tmax = ${fmtNum(th.Tmax, 5)} K (zaman serisi için Isıl → Geçici modunu seçin)` });
      return;
    }
    const t = th.series.map(r => r.t);
    drawChart(cv, {
      series: [{ label: 'Tmax', x: t, y: th.series.map(r => r.Tmax), color: '#ff8a3d' },
        { label: 'Tort (ağırlıklı)', x: t, y: th.series.map(r => r.Tavg), color: '#4aa3ff', dash: [5, 3] }],
      xLabel: 'Zaman t [s]', yLabel: 'Sıcaklık [K]', legendLeft: true,
    });
  }
}

// ------------------------------------------------------------ küçük DOM yardımcıları
function esc(s) { return String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c])); }
function kv(rows) { return `<table class="kv">${rows.map(([k, v]) => `<tr><th>${esc(k)}</th><td class="num">${esc(v)}</td></tr>`).join('')}</table>`; }
function card(title, body) { return `<div class="sumcard"><h4>${esc(title)}</h4>${body}</div>`; }
function lab(text, ...els) {
  const l = document.createElement('label');
  l.append(text + ' ', ...els);
  return l;
}
function mkSelect(opts, val, onch) {
  const s = document.createElement('select');
  for (const [v, t] of opts) {
    const o = document.createElement('option');
    o.value = v; o.textContent = t;
    if (String(v) === String(val)) o.selected = true;
    s.appendChild(o);
  }
  s.onchange = () => onch(s.value);
  return s;
}
function mkInput(val, ph, onch) {
  const i = document.createElement('input');
  i.type = 'text'; i.value = val; i.placeholder = ph; i.style.width = '64px';
  i.onchange = () => onch(i.value.trim());
  return i;
}
export { CUT_PRESETS };
