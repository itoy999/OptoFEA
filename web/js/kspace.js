// Malzeme düzenleyici: mikroskobik (alan teorisi) parametreleri ve k-uzayı analizi sekmeleri
import { api, decodeF32 } from './api.js';
import { lut } from './colormaps.js';
import { state, commit, fmtNum, parseNum } from './state.js';
import { drawChart, attachHover, fmtTick, PALETTE } from './charts.js';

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
function inp(value, ph, onset, width = '110px') {
  const i = h('input', { type: 'text', placeholder: ph });
  i.style.width = width;
  i.value = value === undefined || value === null ? '' : String(value);
  i.onchange = () => { const t = i.value.trim(); onset(t === '' ? null : parseNum(t, NaN)); };
  return i;
}

// ------------------------------------------------------------------ mikroskobik parametreler
export function renderMicro(el, m, ov) {
  el.innerHTML = '';
  if (!m.ft || !m.ft.length) {
    el.append(h('div', { class: 'note' }, 'Bu malzeme için mikroskobik (k-uzayı) veri tanımlı değil; makroskobik sabitler kullanılır.'));
    return;
  }
  const fov = ov.ft = ov.ft || {};
  el.append(h('div', { class: 'note', html:
    'Bu veriler k-uzayı alan teorisinin girdileridir: bant/vadi yapısı (Kane parabolik olmayan, çok vadili), ' +
    'elektron-fonon eşleşmeleri (deformasyon potansiyelleri, Fröhlich), örgü (Debye, Grüneisen, nokta kusurları) ve ' +
    'Allen–Heine–Cardona Eg(T). Değiştirilen her parametre o malzemenin tepki tablolarını yeniden hesaplatır ' +
    '(birkaç saniye; sonra önbellekte). Değişikliği görmek için <b>k-uzayı analizi</b> sekmesine geçin.' }));
  const groups = {};
  for (const p of m.ft) ((groups[p.group] = groups[p.group] || {})[p.sub] = (groups[p.group][p.sub] || [])).push(p);
  for (const [g, subs] of Object.entries(groups)) {
    const d = h('details', { class: 'acc' });
    d.open = true;
    const nchg = Object.values(subs).flat().filter(p => fov[p.path] !== undefined).length;
    d.append(h('summary', {}, g, h('span', { class: 'tag' + (nchg ? ' on' : '') }, nchg ? `${nchg} değişiklik` : '')));
    const tb = h('table', { class: 'kv' });
    tb.append(h('tr', {}, h('th', {}, 'Parametre'), h('th', {}, 'Varsayılan'), h('th', {}, 'Kullanılan'), h('th', {}, 'Birim')));
    for (const [sub, ps] of Object.entries(subs)) {
      if (sub) tb.append(h('tr', {}, h('td', { colspan: 4, class: 'subh' }, sub)));
      for (const p of ps) {
        const i = inp(fov[p.path] ?? '', fmtNum(p.value, 4), v => {
          if (v === null || !isFinite(v)) delete fov[p.path]; else fov[p.path] = v;
          if (!Object.keys(fov).length) delete ov.ft;
          commit('materials');
          renderMicro(el, m, ov);
        });
        tb.append(h('tr', {}, h('td', {}, p.label), h('td', { class: 'num' }, fmtNum(p.value, 4)), h('td', {}, i), h('td', { class: 'unit' }, p.unit)));
      }
    }
    d.append(h('div', { class: 'accb' }, tb));
    el.append(d);
  }
}

// ------------------------------------------------------------------ k-uzayı analizi
const anaState = { T: 300, N: 1e16, carrier: 'n' };

export function renderAnalysis(el, key) {
  el.innerHTML = '';
  const res = h('div');
  const status = h('span', { class: 'unit' });
  const run = async () => {
    status.textContent = 'k-uzayı hesaplanıyor (SCBA öz-enerjisi, Kubo iletkenliği, fonon öz-enerjisi)…';
    res.innerHTML = '';
    try {
      const out = await api.post('/api/kspace', { key, overrides: state.project.materialOverrides, T: anaState.T, N: anaState.N });
      status.textContent = out.none ? '' : `Tamamlandı (${fmtNum(out.elapsed, 2)} s · T = ${fmtNum(out.T, 4)} K, N = ${fmtNum(out.N, 3)} cm⁻³)`;
      showAnalysis(res, out);
    } catch (e) {
      status.textContent = 'Hata: ' + e.message;
    }
  };
  const btn = h('button', { class: 'primary' }, 'Hesapla');
  btn.onclick = run;
  const car = h('select');
  for (const [v, t] of [['n', 'Elektronlar'], ['p', 'Boşluklar']]) {
    const o = h('option', { value: v }, t);
    if (v === anaState.carrier) o.selected = true;
    car.append(o);
  }
  car.onchange = () => { anaState.carrier = car.value; if (res._out) showAnalysis(res, res._out); };
  el.append(h('div', { class: 'kctl' },
    h('label', {}, 'T ', inp(anaState.T, '300', v => { anaState.T = isFinite(v) && v > 0 ? v : 300; }, '64px'), ' K'),
    h('label', {}, 'N ', inp(anaState.N.toExponential(0).replace('+', ''), '1e16', v => { anaState.N = isFinite(v) && v > 0 ? v : 1e16; }, '74px'), ' cm⁻³'),
    h('label', {}, 'Taşıyıcı ', car), btn, status));
  el.append(res);
  run();
}

function chartBox(grid, title, spec, tall) {
  const cv = h('canvas', { class: 'kchart' + (tall ? ' tall' : '') });
  const box = h('div', { class: 'kbox' }, h('div', { class: 'ktitle' }, title), cv);
  grid.append(box);
  requestAnimationFrame(() => { drawChart(cv, spec); attachHover(cv); });
  return cv;
}

function showAnalysis(el, out) {
  el._out = out;
  el.innerHTML = '';
  if (out.none) { el.append(h('div', { class: 'note' }, 'Bu malzeme için k-uzayı verisi yok.')); return; }
  const d = out.derived || {};
  const semi = out.category === 'semiconductor';
  const T = out.Tgrid;
  // türetilmiş makroskobik değerler
  const db = d.db || {};
  const rowsDef = semi ? [
    ['Eg', 'Bant aralığı Eg(T)', 'eV', 4], ['chi', 'Elektron ilgisi χ(T)', 'eV', 4],
    ['Nc', 'Nc(T)', 'cm⁻³', 3], ['Nv', 'Nv(T)', 'cm⁻³', 3],
    ['mun', 'μn (düşük katkı)', 'cm²/Vs', 4], ['mup', 'μp (düşük katkı)', 'cm²/Vs', 4],
    ['kth', 'κ_L (örgü)', 'W/cm·K', 3], ['cp', 'c_p(T)', 'J/g·K', 3], ['Brad', 'B(T) ışınımsal', 'cm³/s', 3],
  ] : [['kth', 'κ(T)', 'W/cm·K', 3], ['cp', 'c_p(T)', 'J/g·K', 3]];
  const tb = h('table', { class: 'kv' });
  tb.append(h('tr', {}, h('th', {}, 'Büyüklük'), h('th', {}, `Alan teorisi (${fmtNum(d.T, 4)} K)`), h('th', {}, 'Veritabanı (300 K)'), h('th', {}, 'Birim')));
  for (const [k, lab, unit, dg] of rowsDef) {
    if (d[k] === undefined) continue;
    const pinned = (out.ov || []).includes(k) ? ' (300 K sabit)' : '';
    tb.append(h('tr', {}, h('td', {}, lab + pinned), h('td', { class: 'num' }, fmtNum(d[k], dg)), h('td', { class: 'num' }, fmtNum(db[k], dg)), h('td', { class: 'unit' }, unit)));
  }
  if (semi) {
    const extra = [['dEg/dT (AHC)', d.dEgdT !== undefined ? fmtNum(d.dEgdT * 1e3, 3) : '—', 'meV/K'],
      ['Seebeck Sn (n = 1e16)', fmtNum(d.Sn_1e16, 3), 'mV/K'], ['Seebeck Sp (p = 1e16)', fmtNum(d.Sp_1e16, 3), 'mV/K'],
      ['BGN (1e19 cm⁻³, COHSEX)', fmtNum(d.BGN_1e19, 3), 'meV']];
    for (const [a, b, c] of extra) tb.append(h('tr', {}, h('td', {}, a), h('td', { class: 'num' }, b), h('td', { class: 'num' }, '—'), h('td', { class: 'unit' }, c)));
  }
  el.append(h('div', { class: 'sect' }, 'Türetilmiş makroskobik değerler (r-uzayı çözücülerin kullandığı)'), tb);
  const grid = h('div', { class: 'kgrid' });
  if (!semi) {
    el.append(h('div', { class: 'sect' }, 'Sıcaklık bağımlılığı'), grid);
    if (out.kth_T) chartBox(grid, 'Isıl iletkenlik κ(T)', { series: [{ label: 'κ(T)', x: T, y: out.kth_T, marker: true }], xLabel: 'T [K]', yLabel: 'κ [W/cm·K]' });
    chartBox(grid, 'Isı kapasitesi c_p(T) (Debye)', { series: [{ label: 'c_p', x: T, y: out.cp_T, marker: true, color: '#ffb547' }], xLabel: 'T [K]', yLabel: 'c_p [J/g·K]' });
    el.append(h('div', { class: 'note' }, out.category === 'metal'
      ? 'Metal: Bloch–Grüneisen öz-direnç ρ(T) ve Wiedemann–Franz yasası (L₀T/ρ) + fonon payı.'
      : 'Yalıtkan: amorf ise Cahill–Pohl en küçük ısıl iletkenlik modeli, kristal ise Callaway/Klemens fonon öz-enerjisi.'));
    return;
  }
  const c = out[anaState.carrier];
  const cname = anaState.carrier === 'n' ? 'elektron' : 'boşluk';
  el.append(h('div', { class: 'sect' }, `k-uzayı: ${cname} sistemi`,
    h('span', { class: 'unit' }, `μ_F = ${fmtNum(c.mu_eV * 1e3, 4)} meV · μ = ${fmtNum(c.mob, 4)} cm²/Vs · S = ${fmtNum(c.S, 3)} mV/K · Σx = ${fmtNum(c.Sx, 3)} meV · Σ_CH = ${fmtNum(c.Sch, 3)} meV`)));
  el.append(grid);
  // bant yapısı
  chartBox(grid, 'Bant yapısı E(k) — Kane parabolik olmayan, çok vadili',
    { series: c.bands.map((b, i) => ({ label: `${b.name} (×${b.deg}, m_d=${fmtNum(b.md, 3)})`, x: b.k, y: b.E, color: PALETTE[i % PALETTE.length] })),
      xLabel: 'k [1/nm]', yLabel: 'E [eV]', legendLeft: anaState.carrier === 'p' });
  // durum yoğunluğu
  const occ = c.dosI.map((g, i) => g * c.f[i]);
  chartBox(grid, 'Durum yoğunluğu: serbest g₀(ε) ve etkileşimli g(ε) = −Im G/π',
    { series: [{ label: 'g₀ (serbest)', x: c.E, y: c.dos0, dash: [5, 3], color: '#8592a8' },
      { label: 'g (SCBA, Lorentz genişlemeli)', x: c.E, y: c.dosI, color: '#4aa3ff' },
      { label: 'g·f (dolu durumlar)', x: c.E, y: occ, color: '#7dff9a' }],
    xLabel: 'ε − E_kenar [eV]', yLabel: 'g [10²¹ /eV·cm³]' });
  // saçılma hızları
  const rs = Object.entries(c.rates).map(([k, r], i) => ({ label: r.label, x: c.E, y: c.rates_sel[k], color: PALETTE[(i + 1) % PALETTE.length] }));
  rs.push({ label: 'Toplam (taşınım)', x: c.E, y: c.rate_tot, color: '#e6e6e6', width: 2.4 });
  chartBox(grid, 'Saçılma hızları 1/τ(ε) = 2 Im Σ/ħ (mekanizma başına)', { series: rs, logY: true, xLabel: 'ε − E_kenar [eV]', yLabel: '1/τ [1/s]' });
  // spektral fonksiyon
  const sbox = h('div', { class: 'kbox' }, h('div', { class: 'ktitle' }, 'Spektral fonksiyon A(k, ε) — log₁₀, en alt vadi'));
  const scv = h('canvas', { class: 'kchart' });
  sbox.append(scv);
  grid.append(sbox);
  requestAnimationFrame(() => drawHeat(scv, c.spec));
  // mobilite
  chartBox(grid, `Mobilite μ(T): N = ${fmtNum(out.N, 2)} ve düşük katkı`,
    { series: [{ label: `N = ${fmtNum(out.N, 2)}`, x: T, y: c.mob_T, marker: true, color: '#4aa3ff' },
      { label: 'N = 1e13', x: T, y: c.mob_T0, marker: true, dash: [5, 3], color: '#8592a8' }],
    logY: true, logX: true, xLabel: 'T [K]', yLabel: 'μ [cm²/Vs]' });
  const ct = out['ct_' + anaState.carrier];
  chartBox(grid, `Mobilite μ(N) @ ${fmtNum(out.T, 4)} K: Kubo–Greenwood vs Caughey–Thomas`,
    { series: [{ label: 'Alan teorisi (SCBA + RPA + T-matris)', x: out.Ngrid, y: c.mob_N, marker: true, color: '#4aa3ff' },
      ...(ct ? [{ label: 'Caughey–Thomas (veritabanı)', x: out.Ngrid, y: ct, dash: [5, 3], color: '#ffb547' }] : [])],
    logY: true, logX: true, xLabel: 'N [cm⁻³]', yLabel: 'μ [cm²/Vs]' });
  chartBox(grid, 'Seebeck katsayısı S(T) (Onsager L₁/L₀)', { series: [{ label: `S, N = ${fmtNum(out.N, 2)}`, x: T, y: c.S_T, marker: true, color: '#c38bff' }], xLabel: 'T [K]', yLabel: 'S [mV/K]' });
  chartBox(grid, 'Örgü ısıl iletkenliği κ_L(T) — fonon öz-enerjisi',
    { series: [{ label: `N = ${fmtNum(out.N, 2)} (e-ph + nokta kusuru)`, x: T, y: c.kL_T, marker: true, color: '#ff8a3d' },
      { label: 'N = 1e13', x: T, y: c.kL_T0, dash: [5, 3], color: '#8592a8' }],
    logY: true, logX: true, xLabel: 'T [K]', yLabel: 'κ_L [W/cm·K]' });
  chartBox(grid, 'Bant aralığı Eg(T) — Allen–Heine–Cardona (Bose–Einstein)', { series: [{ label: 'Eg(T)', x: T, y: out.Eg_T, marker: true, color: '#7dff9a' }], xLabel: 'T [K]', yLabel: 'Eg [eV]' });
  chartBox(grid, `Bant aralığı daralması BGN(N) @ ${fmtNum(out.T, 4)} K — COHSEX + plazmon kutbu`,
    { series: [{ label: 'ΔEg = |Σx| + 2|Σ_CH|', x: out.Ngrid, y: c.bgn_N, marker: true, color: '#ff5f6d' }], logX: true, xLabel: 'N [cm⁻³]', yLabel: 'ΔEg [meV]' });
  chartBox(grid, 'Etkin durum yoğunluğu Nc,v(T) (parabolik olmama dahil)',
    { series: [{ label: anaState.carrier === 'n' ? 'Nc(T)' : 'Nv(T)', x: T, y: c.Nc_T, marker: true, color: '#3dd6ff' }], logY: true, logX: true, xLabel: 'T [K]', yLabel: '[cm⁻³]' });
  chartBox(grid, 'Isı kapasitesi c_p(T) — Debye',
    { series: [{ label: 'c_p [J/g·K]', x: T, y: out.cp_T, marker: true, color: '#ffb547' }], xLabel: 'T [K]', yLabel: 'c_p [J/g·K]' });
  if (out.B_T && out.B_T.some(v => v > 0)) {
    chartBox(grid, 'Işınımsal rekombinasyon B(T) — van Roosbroeck–Shockley (α(E) ve Eg(T)\'den)',
      { series: [{ label: 'B(T)', x: T, y: out.B_T, marker: true, color: '#f06292' }], logY: true, logX: true, xLabel: 'T [K]', yLabel: 'B [cm³/s]' });
  }
  if (out.phonon) {
    const ph = out.phonon;
    chartBox(grid, 'Fonon dağılımı ħω(q) — Born–von Kármán (LA, TA)',
      { series: [{ label: 'LA', x: ph.q, y: ph.w, color: '#4aa3ff' }, { label: 'TA', x: ph.q, y: ph.wT, color: '#ffb547' }], xLabel: 'q / q_D', yLabel: 'ħω [meV]', legendLeft: true });
    const pr = Object.entries(ph.rates).map(([k, y], i) => ({ label: { U: 'Umklapp', I: 'İzotop/katkı kusuru', B: 'Sınır', eph: 'Elektron-fonon (Lindhard)', N: 'Normal' }[k] || k, x: ph.q, y, color: PALETTE[i % PALETTE.length] }));
    chartBox(grid, `Fonon saçılma hızları 1/τ(q) @ ${fmtNum(out.T, 4)} K (LA)`, { series: pr, logY: true, xLabel: 'q / q_D', yLabel: '1/τ [1/s]' });
  }
  el.append(h('div', { class: 'note', html:
    'Yöntem: tek-parçacık Green fonksiyonu G(k,ε) = [ε − ξ_k − Σ(ε)]⁻¹, öz-enerji öz-uyumlu Born yaklaşımında (SCBA) ' +
    'fonon (akustik DP, optik/vadiler-arası DP — Fermi–Bose faktörleriyle, Fröhlich), RPA (sonlu-T Lindhard) ile perdelenmiş ' +
    'iyonize safsızlık, alaşım ve düzensizlik diyagramlarından. Safsızlık saçılması Born ötesidir: perdelenmiş Coulomb ' +
    'potansiyelinin tam T-matrisi (kısmi dalga faz kaymaları δ_l, değişken faz yöntemi) Born hızını σ_tr/σ_tr^Born(k a*, q_s a*) ' +
    'oranıyla düzeltir — yüksek katkıda bağlı durum eşiği yakınındaki rezonans saçılmasını ve klasik (Conwell–Weisskopf) ' +
    'limitini içerir. Taşınım: Kubo–Greenwood bağıntısı, merdiven tepe düzeltmesi ' +
    'Λ = Γ_qp/Γ_tr; Onsager katsayıları L₀, L₁, L₂ → μ, S, Lorenz. Fonon öz-enerjisi: Umklapp + nokta kusuru + sınır + ' +
    'elektron-fonon Lindhard kabarcığı → κ_L(T,N). BGN: statik perdelenmiş değiş-tokuş + plazmon-kutuplu Coulomb deliği. ' +
    'Veritabanı mobiliteleri/κ 300 K\'de kalibrasyon hedefidir; sıcaklık ve katkı bağımlılığı tamamen alan teorisinden gelir.' }));
}

// spektral fonksiyon ısı haritası (eksenli)
function drawHeat(canvas, sp) {
  const dpr = window.devicePixelRatio || 1;
  const W = canvas.clientWidth, H = canvas.clientHeight;
  if (W < 10) return;
  canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.fillStyle = '#121721'; ctx.fillRect(0, 0, W, H);
  const L = 56, R = 46, T = 10, B = 34;
  const A = decodeF32(sp.A);
  const nE = sp.nE, nk = sp.nk;
  let amin = Infinity, amax = -Infinity;
  for (const v of A) { if (v < amin) amin = v; if (v > amax) amax = v; }
  amin = Math.max(amin, amax - 4);
  const img = new ImageData(nk, nE);
  const L3 = lut('inferno');
  const E = sp.E;
  const up = E[E.length - 1] > E[0];
  for (let i = 0; i < nE; i++) {
    const row = up ? nE - 1 - i : i;  // görüntü satırı (üst = yüksek enerji)
    for (let j = 0; j < nk; j++) {
      const t = Math.max(0, Math.min(1, (A[i * nk + j] - amin) / (amax - amin)));
      const c = (t * 255) | 0;
      const o = 4 * (row * nk + j);
      img.data[o] = L3[3 * c]; img.data[o + 1] = L3[3 * c + 1]; img.data[o + 2] = L3[3 * c + 2]; img.data[o + 3] = 255;
    }
  }
  const off = document.createElement('canvas');
  off.width = nk; off.height = nE;
  off.getContext('2d').putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = true;
  ctx.drawImage(off, L, T, W - L - R, H - T - B);
  ctx.strokeStyle = '#3a465c';
  ctx.strokeRect(L + .5, T + .5, W - L - R, H - T - B);
  // eksenler
  const k0 = sp.k[0], k1 = sp.k[sp.k.length - 1];
  const e0 = Math.min(E[0], E[E.length - 1]), e1 = Math.max(E[0], E[E.length - 1]);
  ctx.fillStyle = '#8592a8'; ctx.font = '11px Segoe UI, sans-serif';
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (let q = 0; q <= 4; q++) {
    const x = L + q / 4 * (W - L - R);
    ctx.fillText(fmtTick(k0 + q / 4 * (k1 - k0)), x, H - B + 5);
  }
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (let q = 0; q <= 4; q++) {
    const y = T + (1 - q / 4) * (H - T - B);
    ctx.fillText(fmtTick(e0 + q / 4 * (e1 - e0)), L - 5, y);
  }
  ctx.fillStyle = '#aab4c6'; ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
  ctx.fillText('k [1/nm]', L + (W - L - R) / 2, H - 4);
  ctx.save(); ctx.translate(12, T + (H - T - B) / 2); ctx.rotate(-Math.PI / 2); ctx.fillText('ε [eV]', 0, 0); ctx.restore();
  // renk çubuğu
  const bx = W - R + 12, bw = 10, bh = H - T - B;
  for (let y = 0; y < bh; y++) {
    const c = ((1 - y / bh) * 255) | 0;
    ctx.fillStyle = `rgb(${L3[3 * c]},${L3[3 * c + 1]},${L3[3 * c + 2]})`;
    ctx.fillRect(bx, T + y, bw, 1);
  }
  ctx.fillStyle = '#8592a8'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.font = '10px Segoe UI, sans-serif';
  ctx.fillText(fmtTick(amax), bx - 2, T - 10 < 0 ? 0 : T - 10);
  ctx.textBaseline = 'bottom';
  ctx.fillText(fmtTick(amin), bx - 2, H - B + 12);
}
