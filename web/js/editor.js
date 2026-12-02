// 2B çizim editörü: görünüm dönüşümü, çizim araçları, seçim/düzenleme, oluşturma (render)
import { state, emit, commit, uid, findObj, matInfo, fmtNum } from './state.js';

const BC_COLORS = { temperature: '#ff8a3d', convection: '#3dd6ff', flux: '#ff5fd2', adiabatic: '#8592a8' };
const TOOL_HINTS = {
  select: 'Seç: nesneye tıkla • sürükleyerek taşı • köşe tutamaçlarını sürükle • Del ile sil',
  pan: 'Kaydır: sürükle • fare tekerleği ile yakınlaştır',
  rect: 'Dikdörtgen: sürükleyerek çiz',
  ellipse: 'Elips: sürükleyerek çiz',
  poly: 'Çokgen: köşeler için tıkla • ilk noktaya tıkla, çift tıkla veya Enter ile kapat • Esc iptal',
  free: 'Serbest çizim: basılı tutup sürükle, bırakınca bölge oluşur',
  bc: 'Sınır çizgisi: noktalar için tıkla • çift tık/Enter ile bitir',
  cut: 'Kesit çizgisi: A noktasından B noktasına sürükle',
};

function pointInPoly(x, y, pts) {
  let ins = false;
  for (let i = 0, j = pts.length - 1; i < pts.length; j = i++) {
    const [xi, yi] = pts[i], [xj, yj] = pts[j];
    if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) ins = !ins;
  }
  return ins;
}
function distSeg(px, py, a, b) {
  const dx = b[0] - a[0], dy = b[1] - a[1];
  const L2 = dx * dx + dy * dy;
  let t = L2 ? ((px - a[0]) * dx + (py - a[1]) * dy) / L2 : 0;
  t = Math.max(0, Math.min(1, t));
  return Math.hypot(px - a[0] - t * dx, py - a[1] - t * dy);
}
function rdp(pts, eps) {
  if (pts.length < 3) return pts;
  let dmax = 0, idx = 0;
  const a = pts[0], b = pts[pts.length - 1];
  for (let i = 1; i < pts.length - 1; i++) {
    const d = distSeg(pts[i][0], pts[i][1], a, b);
    if (d > dmax) { dmax = d; idx = i; }
  }
  if (dmax > eps) {
    const l = rdp(pts.slice(0, idx + 1), eps);
    const r = rdp(pts.slice(idx), eps);
    return l.slice(0, -1).concat(r);
  }
  return [a, b];
}
function polyArea(pts) {
  let s = 0;
  for (let i = 0, j = pts.length - 1; i < pts.length; j = i++) s += pts[j][0] * pts[i][1] - pts[i][0] * pts[j][1];
  return s / 2;
}
export function bboxOf(pts) {
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
  for (const [x, y] of pts) { x0 = Math.min(x0, x); y0 = Math.min(y0, y); x1 = Math.max(x1, x); y1 = Math.max(y1, y); }
  return { x0, y0, x1, y1 };
}
const round = (v) => Math.round(v * 1e6) / 1e6;

export class Editor {
  constructor(canvas, hooks = {}) {
    this.cv = canvas;
    this.ctx = canvas.getContext('2d');
    this.hooks = hooks;
    this.view = { scale: 40, ox: 60, oy: 60 };
    this.draft = null;
    this.drag = null;
    this.mouse = { sx: 0, sy: 0, x: 0, y: 0, inside: false };
    this.space = false;
    this._raf = 0;
    this.hintEl = document.getElementById('hint');
    this.readoutEl = document.getElementById('readout');
    new ResizeObserver(() => this.resize()).observe(canvas.parentElement);
    this.bind();
    this.resize();
  }

  // ---------------------------------------------------------------- dönüşümler
  w2s(x, y) { return [this.view.ox + x * this.view.scale, this.view.oy + y * this.view.scale]; }
  s2w(sx, sy) { return [(sx - this.view.ox) / this.view.scale, (sy - this.view.oy) / this.view.scale]; }
  resize() {
    const r = this.cv.parentElement.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    this.W = Math.max(10, r.width); this.H = Math.max(10, r.height);
    this.cv.width = Math.round(this.W * dpr); this.cv.height = Math.round(this.H * dpr);
    this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    if (!this._fitted && this.W > 50) { this._fitted = true; this.fit(); }
    this.redraw();
  }
  fit() {
    const d = state.project.domain;
    const dw = Math.max(1e-6, d.x1 - d.x0), dh = Math.max(1e-6, d.y1 - d.y0);
    const s = Math.min((this.W - 90) / dw, (this.H - 60) / dh);
    this.view.scale = Math.max(1e-3, s);
    this.view.ox = (this.W - dw * s) / 2 - d.x0 * s + 14;
    this.view.oy = (this.H - dh * s) / 2 - d.y0 * s + 8;
    this.redraw();
    emit('view');
  }
  gridStep() {
    const target = 46 / this.view.scale;
    const p = Math.pow(10, Math.floor(Math.log10(target)));
    for (const m of [1, 2, 5, 10]) if (m * p >= target) return m * p;
    return 10 * p;
  }
  snapPoint(x, y, excludeId = null) {
    // önce mevcut köşelere (8 px)
    const tol = 8 / this.view.scale;
    let best = null, bd = tol;
    const p = state.project;
    const d = p.domain;
    const cand = [[d.x0, d.y0], [d.x1, d.y0], [d.x1, d.y1], [d.x0, d.y1]];
    for (const r of p.regions) if (r.id !== excludeId) cand.push(...r.points);
    for (const b of p.bcs) if (b.id !== excludeId) cand.push(...b.points);
    for (const c of cand) {
      const dd = Math.hypot(c[0] - x, c[1] - y);
      if (dd < bd) { bd = dd; best = c; }
    }
    if (best) return [best[0], best[1]];
    if (state.snap) {
      const s = this.gridStep() / 5;
      return [round(Math.round(x / s) * s), round(Math.round(y / s) * s)];
    }
    return [round(x), round(y)];
  }

  // ---------------------------------------------------------------- olaylar
  bind() {
    const cv = this.cv;
    cv.addEventListener('contextmenu', e => e.preventDefault());
    cv.addEventListener('mousedown', e => this.onDown(e));
    window.addEventListener('mousemove', e => this.onMove(e));
    window.addEventListener('mouseup', e => this.onUp(e));
    cv.addEventListener('dblclick', e => this.onDbl(e));
    cv.addEventListener('wheel', e => this.onWheel(e), { passive: false });
    cv.addEventListener('mouseleave', () => { this.mouse.inside = false; this.updateReadout(); });
    cv.addEventListener('mouseenter', () => { this.mouse.inside = true; });
    window.addEventListener('keydown', e => this.onKey(e));
    window.addEventListener('keyup', e => { if (e.code === 'Space') this.space = false; });
  }
  local(e) {
    const r = this.cv.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  }
  setTool(t) {
    this.finishDraft(false);
    state.tool = t;
    this.cv.style.cursor = t === 'pan' ? 'grab' : (t === 'select' ? 'default' : 'crosshair');
    this.showHint(TOOL_HINTS[t] || '');
    emit('tool', t);
    this.redraw();
  }
  showHint(txt) {
    if (!this.hintEl) return;
    this.hintEl.textContent = txt;
    this.hintEl.style.display = txt ? 'block' : 'none';
    clearTimeout(this._hintT);
    if (txt) this._hintT = setTimeout(() => { this.hintEl.style.display = 'none'; }, 4500);
  }

  onDown(e) {
    const [sx, sy] = this.local(e);
    const [x, y] = this.s2w(sx, sy);
    this.mouse.down = true;
    if (e.button === 1 || e.button === 2 || state.tool === 'pan' || this.space) {
      this.drag = { type: 'pan', sx, sy, ox: this.view.ox, oy: this.view.oy };
      this.cv.style.cursor = 'grabbing';
      e.preventDefault();
      return;
    }
    if (e.button !== 0) return;
    const tool = state.tool;
    if (tool === 'select') {
      const sel = state.selection && findObj(state.selection);
      if (sel) {
        const vi = this.pickVertex(sel.obj, sx, sy);
        if (vi >= 0) {
          this.drag = { type: 'vertex', id: sel.obj.id, vi, moved: false };
          return;
        }
      }
      const hit = this.pick(x, y);
      if (hit !== (state.selection || null)) {
        state.selection = hit;
        emit('select', hit);
      }
      if (hit) {
        const o = findObj(hit).obj;
        this.drag = { type: 'move', id: hit, x0: x, y0: y, orig: JSON.parse(JSON.stringify(o.points)), moved: false };
      }
      this.redraw();
      return;
    }
    const [px, py] = this.snapPoint(x, y);
    if (tool === 'rect' || tool === 'ellipse' || tool === 'cut') {
      this.draft = { tool, p0: [px, py], p1: [px, py] };
    } else if (tool === 'free') {
      this.draft = { tool, pts: [[x, y]] };
    } else if (tool === 'poly' || tool === 'bc') {
      if (!this.draft) this.draft = { tool, pts: [] };
      const pts = this.draft.pts;
      if (tool === 'poly' && pts.length >= 3) {
        const [fx, fy] = this.w2s(pts[0][0], pts[0][1]);
        if (Math.hypot(fx - sx, fy - sy) < 9) { this.finishDraft(true); return; }
      }
      const last = pts[pts.length - 1];
      if (!last || last[0] !== px || last[1] !== py) pts.push([px, py]);
    }
    this.redraw();
  }

  onMove(e) {
    const [sx, sy] = this.local(e);
    const [x, y] = this.s2w(sx, sy);
    Object.assign(this.mouse, { sx, sy, x, y });
    const d = this.drag;
    if (d) {
      if (d.type === 'pan') {
        this.view.ox = d.ox + (sx - d.sx);
        this.view.oy = d.oy + (sy - d.sy);
        emit('view');
      } else if (d.type === 'vertex') {
        const f = findObj(d.id);
        if (f) {
          const [px, py] = this.snapPoint(x, y, d.id);
          f.obj.points[d.vi] = [px, py];
          if (f.obj.shape === 'rect') f.obj.shape = 'polygon';
          d.moved = true;
          emit('geometry');
        }
      } else if (d.type === 'move') {
        const f = findObj(d.id);
        if (f) {
          let dx = x - d.x0, dy = y - d.y0;
          if (state.snap) {
            const s = this.gridStep() / 5;
            dx = Math.round(dx / s) * s; dy = Math.round(dy / s) * s;
          }
          if (dx || dy || d.moved) {
            f.obj.points = d.orig.map(([px, py]) => [round(px + dx), round(py + dy)]);
            d.moved = true;
            emit('geometry');
          }
        }
      }
      this.redraw();
    } else if (this.draft) {
      const t = this.draft.tool;
      if (t === 'free' && this.mouse.down) {
        const pts = this.draft.pts;
        const l = pts[pts.length - 1];
        const [lx, ly] = this.w2s(l[0], l[1]);
        if (Math.hypot(lx - sx, ly - sy) > 3) pts.push([x, y]);
      } else if (t === 'rect' || t === 'ellipse' || t === 'cut') {
        this.draft.p1 = this.snapPoint(x, y);
      } else {
        this.draft.hover = this.snapPoint(x, y);
      }
      this.redraw();
    } else if (e.target === this.cv) {
      this.schedule();
    }
    if (e.target === this.cv || d) this.updateReadout();
  }

  onUp(e) {
    this.mouse.down = false;
    const d = this.drag;
    if (d) {
      this.drag = null;
      if (d.type === 'pan') this.cv.style.cursor = state.tool === 'pan' ? 'grab' : (state.tool === 'select' ? 'default' : 'crosshair');
      if ((d.type === 'vertex' || d.type === 'move') && d.moved) commit('geometry');
      return;
    }
    if (this.draft && ['rect', 'ellipse', 'cut', 'free'].includes(this.draft.tool)) this.finishDraft(true);
  }
  onDbl() {
    if (this.draft && (this.draft.tool === 'poly' || this.draft.tool === 'bc')) {
      // çift tıklama ikinci kez aynı noktayı eklemiş olabilir
      const pts = this.draft.pts;
      if (pts.length > 1) {
        const a = pts[pts.length - 1], b = pts[pts.length - 2];
        if (a[0] === b[0] && a[1] === b[1]) pts.pop();
      }
      this.finishDraft(true);
    }
  }
  onWheel(e) {
    e.preventDefault();
    const [sx, sy] = this.local(e);
    const f = Math.exp(-e.deltaY * 0.0015);
    const [x, y] = this.s2w(sx, sy);
    this.view.scale = Math.max(1e-3, Math.min(1e7, this.view.scale * f));
    this.view.ox = sx - x * this.view.scale;
    this.view.oy = sy - y * this.view.scale;
    emit('view');
    this.redraw();
  }
  onKey(e) {
    const tag = (e.target && e.target.tagName) || '';
    if (tag === 'INPUT' || tag === 'SELECT' || tag === 'TEXTAREA') return;
    if (e.code === 'Space') { this.space = true; return; }
    if (e.key === 'Escape') {
      if (this.draft) this.finishDraft(false);
      else { state.selection = null; emit('select', null); }
      this.redraw();
      return;
    }
    if (e.key === 'Enter' && this.draft) { this.finishDraft(true); return; }
    if (e.key === 'Backspace' && this.draft && this.draft.pts) {
      this.draft.pts.pop(); this.redraw(); e.preventDefault(); return;
    }
    if ((e.key === 'Delete' || e.key === 'Backspace') && state.selection) {
      this.deleteSelected(); e.preventDefault(); return;
    }
    if (e.ctrlKey || e.metaKey) {
      if (e.key.toLowerCase() === 'd' && state.selection) { e.preventDefault(); this.duplicateSelected(); }
      return;
    }
    if (state.selection && e.key.startsWith('Arrow')) {
      const f = findObj(state.selection);
      if (!f) return;
      const s = (e.shiftKey ? 1 : 0.2) * this.gridStep();
      const dx = e.key === 'ArrowLeft' ? -s : e.key === 'ArrowRight' ? s : 0;
      const dy = e.key === 'ArrowUp' ? -s : e.key === 'ArrowDown' ? s : 0;
      f.obj.points = f.obj.points.map(([x, y]) => [round(x + dx), round(y + dy)]);
      commit('geometry');
      e.preventDefault();
      return;
    }
    const map = { v: 'select', h: 'pan', r: 'rect', p: 'poly', e: 'ellipse', f: 'free', b: 'bc', k: 'cut' };
    const k = e.key.toLowerCase();
    if (map[k]) this.setTool(map[k]);
    else if (k === 'g') { state.snap = !state.snap; emit('snap'); }
    else if (k === '0') this.fit();
  }

  // ---------------------------------------------------------------- oluşturma
  finishDraft(create) {
    const d = this.draft;
    this.draft = null;
    if (!d || !create) { this.redraw(); return; }
    const p = state.project;
    let obj = null;
    if (d.tool === 'rect' || d.tool === 'ellipse') {
      const [x0, y0] = d.p0, [x1, y1] = d.p1;
      if (Math.abs(x1 - x0) * this.view.scale < 3 || Math.abs(y1 - y0) * this.view.scale < 3) { this.redraw(); return; }
      let pts;
      if (d.tool === 'rect') {
        const a = Math.min(x0, x1), b = Math.min(y0, y1), c = Math.max(x0, x1), dd = Math.max(y0, y1);
        pts = [[a, b], [c, b], [c, dd], [a, dd]];
      } else {
        const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2, rx = Math.abs(x1 - x0) / 2, ry = Math.abs(y1 - y0) / 2;
        pts = [];
        for (let i = 0; i < 48; i++) {
          const t = 2 * Math.PI * i / 48;
          pts.push([round(cx + rx * Math.cos(t)), round(cy + ry * Math.sin(t))]);
        }
      }
      obj = this.newRegion(pts, d.tool === 'rect' ? 'rect' : 'ellipse');
    } else if (d.tool === 'poly') {
      if (d.pts.length < 3) { this.redraw(); return; }
      obj = this.newRegion(d.pts, 'polygon');
    } else if (d.tool === 'free') {
      let pts = rdp(d.pts, 2.0 / this.view.scale);
      if (pts.length > 2) {
        const a = pts[0], b = pts[pts.length - 1];
        if (Math.hypot(a[0] - b[0], a[1] - b[1]) < 1e-9) pts.pop();
      }
      pts = pts.map(([x, y]) => [round(x), round(y)]);
      if (pts.length < 3 || Math.abs(polyArea(pts)) * this.view.scale ** 2 < 20) { this.redraw(); return; }
      obj = this.newRegion(pts, 'free');
    } else if (d.tool === 'bc') {
      if (d.pts.length < 2) { this.redraw(); return; }
      obj = { id: uid('b'), name: `Sınır ${p.bcs.length + 1}`, points: d.pts,
        thermal: { kind: 'temperature', T: 300, h: 10, Tinf: 300, q: 0 } };
      p.bcs.push(obj);
    } else if (d.tool === 'cut') {
      const [x0, y0] = d.p0, [x1, y1] = d.p1;
      if (Math.hypot(x1 - x0, y1 - y0) * this.view.scale < 4) { this.redraw(); return; }
      obj = { id: uid('c'), name: `Kesit ${p.cuts.length + 1}`, points: [d.p0, d.p1] };
      p.cuts.push(obj);
    }
    if (obj) {
      state.selection = obj.id;
      commit('create');
      emit('select', obj.id);
      if (d.tool === 'cut' && this.hooks.onCut) this.hooks.onCut(obj);
      if (d.tool !== 'cut' || state.mode !== 'results') this.setTool('select');
    }
    this.redraw();
  }
  newRegion(points, shape) {
    const p = state.project;
    const mat = state.lastMaterial || 'Si';
    const info = matInfo(mat);
    const r = {
      id: uid('r'), name: `Bölge ${p.regions.length + 1}`, shape, points, material: mat,
      doping: [], meshSize: null, heat: 0,
    };
    if (info.category === 'metal') {
      r.name = `Kontak ${p.regions.filter(q => matInfo(q.material).category === 'metal').length + 1}`;
      r.electrode = { name: r.name, voltage: 0, contact: 'ohmic' };
    }
    p.regions.push(r);
    return r;
  }
  deleteSelected() {
    const f = findObj(state.selection);
    if (!f) return;
    f.arr.splice(f.index, 1);
    state.selection = null;
    commit('delete');
    emit('select', null);
    this.redraw();
  }
  duplicateSelected() {
    const f = findObj(state.selection);
    if (!f) return;
    const c = JSON.parse(JSON.stringify(f.obj));
    const s = this.gridStep();
    c.id = uid(f.kind[0]);
    c.name = f.obj.name + ' (kopya)';
    c.points = c.points.map(([x, y]) => [round(x + s), round(y + s)]);
    f.arr.push(c);
    state.selection = c.id;
    commit('create');
    emit('select', c.id);
    this.redraw();
  }

  // ---------------------------------------------------------------- seçme
  pickVertex(obj, sx, sy) {
    for (let i = 0; i < obj.points.length; i++) {
      const [px, py] = this.w2s(obj.points[i][0], obj.points[i][1]);
      if (Math.hypot(px - sx, py - sy) < 8) return i;
    }
    return -1;
  }
  pick(x, y) {
    const p = state.project;
    const tol = 6 / this.view.scale;
    for (const arr of [p.cuts, p.bcs]) {
      for (let k = arr.length - 1; k >= 0; k--) {
        const pts = arr[k].points;
        for (let i = 0; i < pts.length - 1; i++) if (distSeg(x, y, pts[i], pts[i + 1]) < tol) return arr[k].id;
      }
    }
    for (let k = p.regions.length - 1; k >= 0; k--) {
      if (pointInPoly(x, y, p.regions[k].points)) return p.regions[k].id;
    }
    return null;
  }
  regionAt(x, y) {
    const p = state.project;
    for (let k = p.regions.length - 1; k >= 0; k--) if (pointInPoly(x, y, p.regions[k].points)) return p.regions[k];
    return null;
  }

  // ---------------------------------------------------------------- çizim
  schedule() {
    if (this._raf) return;
    this._raf = requestAnimationFrame(() => { this._raf = 0; });
  }
  redraw() {
    if (this._pending) return;
    this._pending = true;
    requestAnimationFrame(() => { this._pending = false; this.draw(); });
  }
  updateReadout() {
    if (!this.readoutEl) return;
    const { x, y } = this.mouse;
    let s = `x = ${fmtNum(x, 4)} µm   y = ${fmtNum(y, 4)} µm`;
    const r = this.regionAt(x, y);
    if (r) s += `   •   ${r.name} (${matInfo(r.material).label || r.material})`;
    if (this.hooks.readout) {
      const extra = this.hooks.readout(x, y);
      if (extra) s += `   •   ${extra}`;
    }
    this.readoutEl.textContent = s;
  }

  draw() {
    const ctx = this.ctx;
    const { W, H } = this;
    ctx.save();
    ctx.fillStyle = '#0b0e13';
    ctx.fillRect(0, 0, W, H);
    const p = state.project;
    const d = p.domain;
    const [dx0, dy0] = this.w2s(d.x0, d.y0);
    const [dx1, dy1] = this.w2s(d.x1, d.y1);
    // alan arka planı
    ctx.fillStyle = '#10151e';
    ctx.fillRect(dx0, dy0, dx1 - dx0, dy1 - dy0);
    this.drawGrid();
    const mode = state.mode;
    if (mode === 'results' && this.hooks.drawResults) this.hooks.drawResults(ctx, this);
    // bölgeler
    for (const r of p.regions) this.drawRegion(r, mode);
    if (mode === 'mesh' && state.mesh) this.drawMesh();
    if (mode === 'results' && this.hooks.drawOverlay) this.hooks.drawOverlay(ctx, this);
    // alan sınırı
    ctx.setLineDash([6, 4]);
    ctx.strokeStyle = '#5d6b85';
    ctx.lineWidth = 1;
    ctx.strokeRect(dx0, dy0, dx1 - dx0, dy1 - dy0);
    ctx.setLineDash([]);
    if (mode === 'geometry') this.drawLight();
    for (const b of p.bcs) this.drawBC(b);
    for (const c of p.cuts) this.drawCut(c);
    const sel = state.selection && findObj(state.selection);
    if (sel) this.drawSelection(sel.obj);
    if (this.draft) this.drawDraft();
    this.drawRulers();
    ctx.restore();
  }
  drawGrid() {
    const ctx = this.ctx;
    const step = this.gridStep();
    const [x0, y0] = this.s2w(0, 0);
    const [x1, y1] = this.s2w(this.W, this.H);
    const minor = step / 5;
    if (minor * this.view.scale >= 7) {
      ctx.strokeStyle = 'rgba(120,140,170,0.06)';
      ctx.lineWidth = 1;
      ctx.beginPath();
      for (let x = Math.ceil(x0 / minor) * minor; x <= x1; x += minor) { const s = Math.round(this.w2s(x, 0)[0]) + .5; ctx.moveTo(s, 0); ctx.lineTo(s, this.H); }
      for (let y = Math.ceil(y0 / minor) * minor; y <= y1; y += minor) { const s = Math.round(this.w2s(0, y)[1]) + .5; ctx.moveTo(0, s); ctx.lineTo(this.W, s); }
      ctx.stroke();
    }
    ctx.strokeStyle = 'rgba(120,140,170,0.14)';
    ctx.beginPath();
    for (let x = Math.ceil(x0 / step) * step; x <= x1; x += step) { const s = Math.round(this.w2s(x, 0)[0]) + .5; ctx.moveTo(s, 0); ctx.lineTo(s, this.H); }
    for (let y = Math.ceil(y0 / step) * step; y <= y1; y += step) { const s = Math.round(this.w2s(0, y)[1]) + .5; ctx.moveTo(0, s); ctx.lineTo(this.W, s); }
    ctx.stroke();
  }
  drawRulers() {
    const ctx = this.ctx;
    const step = this.gridStep();
    const [x0, y0] = this.s2w(0, 0);
    const [x1, y1] = this.s2w(this.W, this.H);
    ctx.fillStyle = 'rgba(15,19,26,0.85)';
    ctx.fillRect(0, 0, this.W, 16);
    ctx.fillRect(0, 0, 34, this.H);
    ctx.fillStyle = '#8592a8';
    ctx.font = '10px Segoe UI, sans-serif';
    ctx.textBaseline = 'top';
    ctx.textAlign = 'center';
    const dec = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    for (let x = Math.ceil(x0 / step) * step; x <= x1; x += step) {
      const s = this.w2s(x, 0)[0];
      if (s < 40) continue;
      ctx.fillText((Math.abs(x) < step / 1e6 ? 0 : x).toFixed(dec), s, 3);
    }
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    for (let y = Math.ceil(y0 / step) * step; y <= y1; y += step) {
      const s = this.w2s(0, y)[1];
      if (s < 22) continue;
      ctx.fillText((Math.abs(y) < step / 1e6 ? 0 : y).toFixed(dec), 31, s);
    }
    ctx.textAlign = 'left';
    ctx.textBaseline = 'top';
    ctx.fillText('µm', 4, 3);
  }
  pathPoly(pts) {
    const ctx = this.ctx;
    ctx.beginPath();
    pts.forEach(([x, y], i) => { const [sx, sy] = this.w2s(x, y); if (i) ctx.lineTo(sx, sy); else ctx.moveTo(sx, sy); });
    ctx.closePath();
  }
  drawRegion(r, mode) {
    const ctx = this.ctx;
    const info = matInfo(r.material);
    this.pathPoly(r.points);
    if (mode !== 'results') {
      ctx.globalAlpha = mode === 'mesh' ? 0.35 : 0.78;
      ctx.fillStyle = info.color || '#888';
      ctx.fill();
      ctx.globalAlpha = 1;
      if (info.category === 'metal') {
        ctx.save();
        ctx.clip();
        ctx.strokeStyle = 'rgba(0,0,0,0.25)';
        ctx.lineWidth = 1;
        const bb = bboxOf(r.points);
        const [ax, ay] = this.w2s(bb.x0, bb.y0);
        const [bx, by] = this.w2s(bb.x1, bb.y1);
        ctx.beginPath();
        for (let s = ax - (by - ay); s < bx; s += 7) { ctx.moveTo(s, by); ctx.lineTo(s + (by - ay), ay); }
        ctx.stroke();
        ctx.restore();
      }
    }
    ctx.strokeStyle = mode === 'results' ? 'rgba(255,255,255,0.55)' : 'rgba(255,255,255,0.35)';
    ctx.lineWidth = 1;
    ctx.stroke();
    if (mode === 'results') return;
    // etiket
    const bb = bboxOf(r.points);
    const wpx = (bb.x1 - bb.x0) * this.view.scale, hpx = (bb.y1 - bb.y0) * this.view.scale;
    if (wpx < 50 || hpx < 13) return;
    const [cx, cy] = this.w2s((bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2);
    let label = r.name;
    if (info.category === 'metal' && r.electrode) label = `⚡ ${r.electrode.name || r.name}: ${fmtNum(+r.electrode.voltage || 0)} V`;
    else if (info.category === 'semiconductor') label += '  ' + dopingSummary(r);
    ctx.font = '11px Segoe UI, sans-serif';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    const tw = ctx.measureText(label).width;
    if (tw > wpx - 6) {
      label = r.name;
      if (ctx.measureText(label).width > wpx - 6) return;
    }
    ctx.fillStyle = 'rgba(10,12,16,0.75)';
    ctx.fillText(label, cx + 0.7, cy + 0.7);
    ctx.fillStyle = '#f2f5fa';
    ctx.fillText(label, cx, cy);
  }
  drawMesh() {
    const ctx = this.ctx;
    const e = state.mesh.edges;
    const { scale, ox, oy } = this.view;
    ctx.strokeStyle = 'rgba(200,220,255,0.55)';
    ctx.lineWidth = 0.6;
    ctx.beginPath();
    for (let i = 0; i < e.length; i += 4) {
      ctx.moveTo(ox + e[i] * scale, oy + e[i + 1] * scale);
      ctx.lineTo(ox + e[i + 2] * scale, oy + e[i + 3] * scale);
    }
    ctx.stroke();
  }
  drawLight() {
    const o = state.project.settings.optics;
    if (!o.enabled) return;
    const ctx = this.ctx;
    const d = state.project.domain;
    const ang = (o.angle || 0) * Math.PI / 180;
    const len = Math.min(60, Math.max(25, (d.y1 - d.y0) * this.view.scale * 0.12));
    let xs = [];
    if (o.beam === 'gaussian') {
      const w = +o.beamWidth || 1;
      for (let k = -2; k <= 2; k++) xs.push(+o.beamCenter + k * w * 0.4);
    } else {
      const n = 9;
      for (let k = 0; k < n; k++) xs.push(d.x0 + (k + 0.5) * (d.x1 - d.x0) / n);
    }
    ctx.strokeStyle = '#ffd54a';
    ctx.fillStyle = '#ffd54a';
    ctx.lineWidth = 1.6;
    for (const x of xs) {
      const [sx, sy] = this.w2s(x, d.y0);
      const tx = sx, ty = sy - 2;
      const fx = tx - Math.sin(ang) * len, fy = ty - Math.cos(ang) * len;
      ctx.beginPath(); ctx.moveTo(fx, fy); ctx.lineTo(tx, ty); ctx.stroke();
      const a = Math.atan2(ty - fy, tx - fx);
      ctx.beginPath();
      ctx.moveTo(tx, ty);
      ctx.lineTo(tx - 7 * Math.cos(a - 0.4), ty - 7 * Math.sin(a - 0.4));
      ctx.lineTo(tx - 7 * Math.cos(a + 0.4), ty - 7 * Math.sin(a + 0.4));
      ctx.closePath(); ctx.fill();
    }
    const [lx, ly] = this.w2s(d.x0, d.y0);
    ctx.font = '11px Segoe UI, sans-serif';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'bottom';
    const txt = o.spectrum === 'am15' ? `AM1.5G × ${o.suns}` : `λ = ${o.wavelength} nm, ${o.intensity} W/cm²`;
    ctx.fillText(`☀ ${txt} (${o.model === 'helmholtz' ? 'Helmholtz' : 'Beer-Lambert'})`, lx + 4, ly - len - 4);
  }
  drawBC(b) {
    const ctx = this.ctx;
    const kind = (b.thermal && b.thermal.kind) || 'adiabatic';
    ctx.strokeStyle = BC_COLORS[kind] || '#aaa';
    ctx.lineWidth = 3;
    ctx.beginPath();
    b.points.forEach(([x, y], i) => { const [sx, sy] = this.w2s(x, y); if (i) ctx.lineTo(sx, sy); else ctx.moveTo(sx, sy); });
    ctx.stroke();
    const [sx, sy] = this.w2s(b.points[0][0], b.points[0][1]);
    ctx.font = '11px Segoe UI, sans-serif';
    ctx.fillStyle = BC_COLORS[kind];
    ctx.textAlign = 'left';
    ctx.textBaseline = 'bottom';
    const t = b.thermal || {};
    const desc = kind === 'temperature' ? `T=${t.T} K` : kind === 'convection' ? `h=${t.h} W/m²K` : kind === 'flux' ? `q=${t.q} W/cm²` : 'adyabatik';
    ctx.fillText(`${b.name} (${desc})`, sx + 4, sy - 4);
  }
  drawCut(c) {
    const ctx = this.ctx;
    const [a, b] = c.points;
    const [ax, ay] = this.w2s(a[0], a[1]);
    const [bx, by] = this.w2s(b[0], b[1]);
    ctx.strokeStyle = '#7dff9a';
    ctx.lineWidth = 1.5;
    ctx.setLineDash([6, 4]);
    ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = '#7dff9a';
    ctx.font = 'bold 11px Segoe UI, sans-serif';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    for (const [x, y, l] of [[ax, ay, 'A'], [bx, by, 'B']]) {
      ctx.beginPath(); ctx.arc(x, y, 3, 0, 7); ctx.fill();
      ctx.fillText(l, x + 9, y - 9);
    }
    ctx.textAlign = 'left';
    ctx.font = '11px Segoe UI, sans-serif';
    ctx.fillText(c.name, (ax + bx) / 2 + 6, (ay + by) / 2);
  }
  drawSelection(o) {
    const ctx = this.ctx;
    ctx.strokeStyle = '#ffb547';
    ctx.lineWidth = 2;
    ctx.beginPath();
    o.points.forEach(([x, y], i) => { const [sx, sy] = this.w2s(x, y); if (i) ctx.lineTo(sx, sy); else ctx.moveTo(sx, sy); });
    if (o.points.length > 2 && !findObj(o.id).kind.match(/bc|cut/)) ctx.closePath();
    ctx.stroke();
    for (const [x, y] of o.points) {
      const [sx, sy] = this.w2s(x, y);
      ctx.fillStyle = '#0b0e13';
      ctx.fillRect(sx - 4, sy - 4, 8, 8);
      ctx.strokeStyle = '#ffb547';
      ctx.lineWidth = 1.5;
      ctx.strokeRect(sx - 4, sy - 4, 8, 8);
    }
  }
  drawDraft() {
    const ctx = this.ctx;
    const d = this.draft;
    ctx.strokeStyle = '#ffb547';
    ctx.fillStyle = 'rgba(255,181,71,0.15)';
    ctx.lineWidth = 1.5;
    ctx.setLineDash([5, 3]);
    if (d.tool === 'rect' || d.tool === 'ellipse') {
      const [ax, ay] = this.w2s(d.p0[0], d.p0[1]);
      const [bx, by] = this.w2s(d.p1[0], d.p1[1]);
      ctx.beginPath();
      if (d.tool === 'rect') ctx.rect(Math.min(ax, bx), Math.min(ay, by), Math.abs(bx - ax), Math.abs(by - ay));
      else ctx.ellipse((ax + bx) / 2, (ay + by) / 2, Math.abs(bx - ax) / 2, Math.abs(by - ay) / 2, 0, 0, 7);
      ctx.fill(); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = '#ffb547';
      ctx.font = '11px Segoe UI, sans-serif';
      ctx.textAlign = 'left';
      ctx.fillText(`${fmtNum(Math.abs(d.p1[0] - d.p0[0]), 4)} × ${fmtNum(Math.abs(d.p1[1] - d.p0[1]), 4)} µm`, Math.max(ax, bx) + 6, Math.max(ay, by) + 12);
    } else if (d.tool === 'cut') {
      const [ax, ay] = this.w2s(d.p0[0], d.p0[1]);
      const [bx, by] = this.w2s(d.p1[0], d.p1[1]);
      ctx.strokeStyle = '#7dff9a';
      ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke();
    } else {
      const pts = d.pts.slice();
      if (d.hover && (d.tool === 'poly' || d.tool === 'bc')) pts.push(d.hover);
      ctx.beginPath();
      pts.forEach(([x, y], i) => { const [sx, sy] = this.w2s(x, y); if (i) ctx.lineTo(sx, sy); else ctx.moveTo(sx, sy); });
      if (d.tool !== 'bc') { ctx.closePath(); ctx.fill(); }
      ctx.stroke();
      ctx.setLineDash([]);
      for (const [x, y] of d.pts) {
        const [sx, sy] = this.w2s(x, y);
        ctx.fillStyle = '#ffb547';
        ctx.fillRect(sx - 2.5, sy - 2.5, 5, 5);
      }
    }
    ctx.setLineDash([]);
  }
}

export function dopingSummary(r) {
  const ds = r.doping || [];
  if (!ds.length) return 'i';
  let nd = 0, na = 0;
  for (const d of ds) { const N = +d.N || 0; if (d.type === 'acceptor') na = Math.max(na, N); else nd = Math.max(nd, N); }
  const fmt = (v) => v ? v.toExponential(0).replace('e+', 'e') : '';
  if (nd && na) return nd > na ? `n ${fmt(nd)}` : `p ${fmt(na)}`;
  if (nd) return `n ${fmt(nd)}`;
  if (na) return `p ${fmt(na)}`;
  return 'i';
}
