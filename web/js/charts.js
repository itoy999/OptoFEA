// Hafif çizgi grafik çizici (eksenler, log ölçek, lejant, imleç okuma)
export const PALETTE = ['#4aa3ff', '#ffb547', '#7dff9a', '#ff5f6d', '#c38bff', '#3dd6ff', '#ff8a3d', '#e6e6e6', '#9ccc65', '#f06292'];

function niceStep(range, n) {
  const raw = range / Math.max(1, n);
  const p = Math.pow(10, Math.floor(Math.log10(raw)));
  for (const m of [1, 2, 2.5, 5, 10]) if (m * p >= raw) return m * p;
  return 10 * p;
}
export function fmtTick(v) {
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a >= 1e5 || a < 1e-3) return v.toExponential(1).replace('e+', 'e').replace('.0e', 'e');
  return Number(v.toPrecision(4)).toString();
}

export function drawChart(canvas, spec) {
  canvas._spec = spec;
  const dpr = window.devicePixelRatio || 1;
  const W = canvas.clientWidth, H = canvas.clientHeight;
  if (W < 10 || H < 10) return;
  canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.fillStyle = '#121721';
  ctx.fillRect(0, 0, W, H);
  ctx.font = '11px Segoe UI, sans-serif';
  if (!spec || !spec.series || !spec.series.length) {
    ctx.fillStyle = '#8592a8';
    ctx.textAlign = 'center';
    ctx.fillText(spec && spec.empty ? spec.empty : 'Veri yok', W / 2, H / 2);
    return;
  }
  const L = 70, R = 16, T = 16, B = 34;
  const logY = !!spec.logY, logX = !!spec.logX;
  const ty = v => logY ? Math.log10(v) : v;
  const tx = v => logX ? Math.log10(v) : v;
  let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
  for (const s of spec.series) {
    for (let i = 0; i < s.x.length; i++) {
      const x = s.x[i], y = s.y[i];
      if (x === null || y === null || !isFinite(x) || !isFinite(y)) continue;
      if ((logY && y <= 0) || (logX && x <= 0)) continue;
      xmin = Math.min(xmin, tx(x)); xmax = Math.max(xmax, tx(x));
      ymin = Math.min(ymin, ty(y)); ymax = Math.max(ymax, ty(y));
    }
  }
  if (!isFinite(xmin)) { ctx.fillStyle = '#8592a8'; ctx.textAlign = 'center'; ctx.fillText('Geçerli veri yok', W / 2, H / 2); return; }
  if (spec.xRange) { xmin = tx(spec.xRange[0]); xmax = tx(spec.xRange[1]); }
  if (spec.yRange) { ymin = ty(spec.yRange[0]); ymax = ty(spec.yRange[1]); }
  if (xmax - xmin < 1e-30) { xmin -= 0.5; xmax += 0.5; }
  if (ymax - ymin < 1e-30 * Math.max(1, Math.abs(ymax))) { const d = Math.abs(ymax) * 0.1 || 0.5; ymin -= d; ymax += d; }
  if (!spec.yRange) { const pad = (ymax - ymin) * 0.06; ymin -= pad; ymax += pad; }
  if (logY && ymax - ymin > 40) ymin = ymax - 40;
  const px = v => L + (tx(v) - xmin) / (xmax - xmin) * (W - L - R);
  const py = v => T + (1 - (ty(v) - ymin) / (ymax - ymin)) * (H - T - B);
  canvas._map = { L, R, T, B, W, H, xmin, xmax, logX, spec };
  // ızgara ve eksenler
  ctx.strokeStyle = '#232b3a';
  ctx.lineWidth = 1;
  ctx.fillStyle = '#8592a8';
  ctx.textAlign = 'right';
  ctx.textBaseline = 'middle';
  const yt = [];
  if (logY) {
    const st = Math.max(1, Math.ceil((ymax - ymin) / 7));
    for (let e = Math.ceil(ymin); e <= ymax; e += st) yt.push(e);
  } else {
    const st = niceStep(ymax - ymin, 6);
    for (let v = Math.ceil(ymin / st) * st; v <= ymax + 1e-12; v += st) yt.push(v);
  }
  for (const v of yt) {
    const y = T + (1 - (v - ymin) / (ymax - ymin)) * (H - T - B);
    ctx.beginPath(); ctx.moveTo(L, Math.round(y) + .5); ctx.lineTo(W - R, Math.round(y) + .5); ctx.stroke();
    ctx.fillText(logY ? `1e${v}` : fmtTick(Math.abs(v) < 1e-12 * (ymax - ymin) ? 0 : v), L - 6, y);
  }
  ctx.textAlign = 'center';
  ctx.textBaseline = 'top';
  const xt = [];
  if (logX) { for (let e = Math.ceil(xmin); e <= xmax; e++) xt.push(e); } else {
    const st = niceStep(xmax - xmin, Math.max(3, Math.floor((W - L - R) / 80)));
    for (let v = Math.ceil(xmin / st) * st; v <= xmax + 1e-12; v += st) xt.push(v);
  }
  for (const v of xt) {
    const x = L + (v - xmin) / (xmax - xmin) * (W - L - R);
    ctx.beginPath(); ctx.moveTo(Math.round(x) + .5, T); ctx.lineTo(Math.round(x) + .5, H - B); ctx.stroke();
    ctx.fillText(logX ? `1e${v}` : fmtTick(Math.abs(v) < 1e-12 * (xmax - xmin) ? 0 : v), x, H - B + 5);
  }
  // sıfır çizgisi
  if (!logY && ymin < 0 && ymax > 0) {
    ctx.strokeStyle = '#3d4a62';
    const y = py(0);
    ctx.beginPath(); ctx.moveTo(L, y); ctx.lineTo(W - R, y); ctx.stroke();
  }
  ctx.strokeStyle = '#3a465c';
  ctx.strokeRect(L + .5, T + .5, W - L - R, H - T - B);
  if (spec.xLabel) { ctx.fillStyle = '#aab4c6'; ctx.fillText(spec.xLabel, L + (W - L - R) / 2, H - 15); }
  if (spec.yLabel) {
    ctx.save(); ctx.translate(12, T + (H - T - B) / 2); ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = 'middle'; ctx.fillStyle = '#aab4c6'; ctx.fillText(spec.yLabel, 0, 0); ctx.restore();
  }
  // seriler
  ctx.save();
  ctx.beginPath(); ctx.rect(L, T, W - L - R, H - T - B); ctx.clip();
  spec.series.forEach((s, k) => {
    ctx.strokeStyle = s.color || PALETTE[k % PALETTE.length];
    ctx.lineWidth = s.width || 1.8;
    ctx.setLineDash(s.dash || []);
    ctx.beginPath();
    let pen = false;
    for (let i = 0; i < s.x.length; i++) {
      const x = s.x[i], y = s.y[i];
      if (x === null || y === null || !isFinite(x) || !isFinite(y) || (logY && y <= 0) || (logX && x <= 0)) { pen = false; continue; }
      const X = px(x), Y = py(y);
      if (pen) ctx.lineTo(X, Y); else { ctx.moveTo(X, Y); pen = true; }
    }
    ctx.stroke();
    if (s.marker) {
      ctx.fillStyle = ctx.strokeStyle;
      for (let i = 0; i < s.x.length; i++) {
        const x = s.x[i], y = s.y[i];
        if (x === null || y === null || !isFinite(y) || (logY && y <= 0)) continue;
        ctx.beginPath(); ctx.arc(px(x), py(y), 2.4, 0, 7); ctx.fill();
      }
    }
  });
  ctx.setLineDash([]);
  for (const m of spec.markers || []) {
    ctx.fillStyle = m.color || '#fff';
    ctx.beginPath(); ctx.arc(px(m.x), py(m.y), 4, 0, 7); ctx.fill();
    ctx.font = '11px Segoe UI'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
    ctx.fillText(m.label, px(m.x) + 6, py(m.y) - 4);
  }
  ctx.restore();
  // lejant
  const items = spec.series.filter(s => s.label);
  if (items.length) {
    ctx.font = '11px Segoe UI, sans-serif';
    const w = Math.max(...items.map(s => ctx.measureText(s.label).width)) + 34;
    const h = items.length * 15 + 8;
    const x0 = spec.legendLeft ? L + 8 : W - R - w - 8, y0 = T + 8;
    ctx.fillStyle = 'rgba(18,23,33,0.85)';
    ctx.fillRect(x0, y0, w, h);
    ctx.strokeStyle = '#2c374b';
    ctx.strokeRect(x0 + .5, y0 + .5, w, h);
    items.forEach((s, i) => {
      const k = spec.series.indexOf(s);
      ctx.strokeStyle = s.color || PALETTE[k % PALETTE.length];
      ctx.lineWidth = 2;
      ctx.setLineDash(s.dash || []);
      ctx.beginPath(); ctx.moveTo(x0 + 6, y0 + 11 + i * 15); ctx.lineTo(x0 + 24, y0 + 11 + i * 15); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = '#d6dde9'; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
      ctx.fillText(s.label, x0 + 29, y0 + 11 + i * 15);
    });
  }
  if (canvas._hoverX !== undefined && canvas._hoverX > L && canvas._hoverX < W - R) drawHover(canvas, ctx);
}

function drawHover(canvas, ctx) {
  const m = canvas._map;
  const sx = canvas._hoverX;
  const xv = m.xmin + (sx - m.L) / (m.W - m.L - m.R) * (m.xmax - m.xmin);
  const xval = m.logX ? Math.pow(10, xv) : xv;
  ctx.strokeStyle = 'rgba(255,255,255,0.35)';
  ctx.setLineDash([3, 3]);
  ctx.beginPath(); ctx.moveTo(sx, m.T); ctx.lineTo(sx, m.H - m.B); ctx.stroke();
  ctx.setLineDash([]);
  const lines = [`${m.spec.xLabel || 'x'} = ${fmtTick(xval)}`];
  m.spec.series.forEach(s => {
    let best = -1, bd = Infinity;
    for (let i = 0; i < s.x.length; i++) {
      if (s.x[i] === null) continue;
      const d = Math.abs(s.x[i] - xval);
      if (d < bd) { bd = d; best = i; }
    }
    if (best >= 0 && s.y[best] !== null && isFinite(s.y[best])) lines.push(`${s.label || 'y'}: ${fmtTick(s.y[best])}`);
  });
  ctx.font = '11px Segoe UI, sans-serif';
  const w = Math.max(...lines.map(l => ctx.measureText(l).width)) + 12;
  const h = lines.length * 14 + 6;
  let x0 = sx + 10;
  if (x0 + w > m.W - m.R) x0 = sx - w - 10;
  const y0 = m.H - m.B - h - 6;
  ctx.fillStyle = 'rgba(10,13,19,0.9)';
  ctx.fillRect(x0, y0, w, h);
  ctx.fillStyle = '#d6dde9';
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  lines.forEach((l, i) => ctx.fillText(l, x0 + 6, y0 + 4 + i * 14));
}

export function attachHover(canvas) {
  canvas.addEventListener('mousemove', e => {
    const r = canvas.getBoundingClientRect();
    canvas._hoverX = e.clientX - r.left;
    if (canvas._spec) drawChart(canvas, canvas._spec);
  });
  canvas.addEventListener('mouseleave', () => {
    canvas._hoverX = undefined;
    if (canvas._spec) drawChart(canvas, canvas._spec);
  });
}
