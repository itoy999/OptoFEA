"""k-uzayı yoğun madde alan teorisi motoru (Altland–Simons tarzı Green fonksiyonu yaklaşımı).

Mikroskobik malzeme verisinden (vadi yapısı, etkin kütleler, parabolik olmama, deformasyon
potansiyelleri, fonon enerjileri, dielektrik sabitleri, örgü verisi) makroskobik tepki
katsayılarını hesaplar. r-uzayı çözücüleri bu katsayıları (T, N) tablolarından okur.

Elektronlar / boşluklar (her taşıyıcı türü ayrı):
  G^R(k,ε) = [ε − ε_k − Σ^R(ε)]⁻¹,  ε_k: Kane (parabolik olmayan) dispersiyon
      ε(1+αε) = ħ²k²/2m_d,  çok vadili (Herring–Vogt), m_d = (m_l m_t²)^(1/3), m_c = 3/(1/m_l + 2/m_t)
  Γ(ε) = −2 Im Σ^R(ε): öz-tutarlı Born yaklaşımı (SCBA), son durumlar etkileşimli DOS ile
      · akustik deformasyon potansiyeli (eşbölüşüm)
      · optik / vadiler-arası DP:  (n_q + f(ε+ħω)) soğurma, (n_q + 1 − f(ε−ħω)) yayım
      · Fröhlich polar optik fonon (açısal çekirdek A ve taşınım çekirdeği A_tr)
      · iyonize safsızlık: RPA perdeleme (sonlu-T statik Lindhard, Maldague) + tam T-matris
        (kısmi dalga faz kaymaları, değişken faz yöntemi; tmatrix.py): Γ = Γ_Born · σ_tr/σ_tr^Born
      · alaşım ve kısa erimli düzensizlik
  Spektral fonksiyon A(k,ε) = −Im G/π;  etkileşimli DOS ρ(ε) = ∫ρ₀(ξ) A(ξ,ε) dξ
      (parçalı doğrusal ρ₀ için Lorentz çekirdeğinin kesin integrali)
  Kubo–Greenwood:  σ(ε) = (e²ħ/π) Λ Σ_v ∫ ρ₀ v_x² [Im G]² dξ,   Λ = Γ_qp/Γ_tr (merdiven tepe düzeltmesi)
  Onsager katsayıları L₀, L₁, L₂ → μ(T,N), Seebeck S(T,N), Lorenz sayısı
  Statik COHSEX: perdelenmiş değiş-tokuş Σ_x + Coulomb deliği Σ_CH → bant aralığı daralması
  Allen–Heine–Cardona e-fonon öz-enerjisi (Bose–Einstein biçimi) → Eg(T)
Fononlar:
  Born–von Kármán dispersiyonu (LA + 2 TA), fonon öz-enerjisi (sönüm) katkıları:
  Umklapp, izotop/nokta kusur (katkı atomları dahil), sınır, elektron–fonon Lindhard kabarcığı
  Im χ₀(q,ω) (sonlu T) → κ_L(T,N) (Boltzmann–Peierls);  Debye ısı sığası
  Amorf: Cahill–Pohl alt sınırı;  metaller: Bloch–Grüneisen + Wiedemann–Franz
"""
import hashlib
import json
import math
import os
import threading
import time

import numpy as np

from . import tmatrix

_trapz = getattr(np, "trapezoid", None) or np.trapz

HBAR = 1.054571817e-34
HBAR_EV = 6.582119569e-16
M0 = 9.1093837015e-31
QE = 1.602176634e-19
KB = 1.380649e-23
KB_EV = 8.617333262e-5
EPS0 = 8.8541878128e-12
AMU = 1.66053906660e-27
HPL = 6.62607015e-34
CLIGHT = 2.99792458e8
LORENZ0 = 2.443e-8  # W·Ω/K²
HC_EVNM = 1239.841984

VERSION = 4
T_GRID = np.array([200.0, 250.0, 300.0, 350.0, 400.0, 450.0, 500.0, 600.0, 700.0, 800.0])
LOGN_GRID = np.arange(13.0, 21.01, 1.0)
N_GRID = 10.0 ** LOGN_GRID  # cm^-3
T_REF = 300.0
SCBA_ITERS = 4

_CACHE_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".cache")
_MEM = {}
_LOCKS = {}
_GLOBAL_LOCK = threading.Lock()


def _egrid(n_neg=16, n_pos=170, emax=1.2):
    neg = np.linspace(-0.08, 0.0, n_neg + 1)[:-1]
    pos = emax * np.linspace(0.0, 1.0, n_pos) ** 1.8
    return np.concatenate([neg, pos])


EG = _egrid()  # toplam enerji ızgarası (eV, en alt bant kenarına göre)
_R_IMP = np.logspace(-7, 0, 56)  # iyonize safsızlık: q/2k oranı
_S_IMP = np.log(_R_IMP)
_QG = np.logspace(4.5, 10.6, 80)  # Lindhard q ızgarası (1/m)


def fermi(x):
    return 0.5 * (1.0 - np.tanh(0.5 * np.asarray(x, float)))


def bose(x):
    return 1.0 / np.expm1(np.maximum(np.asarray(x, float), 1e-12))


# ====================================================================== Lorentz çekirdekleri
def _segments(x, y):
    nz = (y[:-1] != 0) | (y[1:] != 0)
    x0, x1 = x[:-1][nz], x[1:][nz]
    y0, y1 = y[:-1][nz], y[1:][nz]
    c1 = (y1 - y0) / (x1 - x0)
    c0 = y0 - c1 * x0
    return x0, x1, c0, c1


def lorentz_conv(x, y, E, a):
    """∫ y(ξ) (1/π) a/((E−ξ)² + a²) dξ;  y parçalı doğrusal (x ızgarası), a = a(E)."""
    x0, x1, c0, c1 = _segments(x, y)
    if len(x0) == 0:
        return np.zeros_like(E)
    Ec = E[:, None]
    ac = a[:, None]
    u0 = x0[None, :] - Ec
    u1 = x1[None, :] - Ec
    A = c0[None, :] + c1[None, :] * Ec
    r = A * (np.arctan(u1 / ac) - np.arctan(u0 / ac)) \
        + c1[None, :] * 0.5 * ac * np.log((u1 * u1 + ac * ac) / (u0 * u0 + ac * ac))
    return r.sum(axis=1) / np.pi


def lorentz2_int(x, y, E, a):
    """∫ y(ξ) a²/((ξ−E)² + a²)² dξ  ([Im G]² ağırlığı, Kubo–Greenwood)."""
    x0, x1, c0, c1 = _segments(x, y)
    if len(x0) == 0:
        return np.zeros_like(E)
    Ec = E[:, None]
    ac = a[:, None]
    u0 = x0[None, :] - Ec
    u1 = x1[None, :] - Ec
    A = c0[None, :] + c1[None, :] * Ec

    def F0(u):
        return u / (2.0 * (u * u + ac * ac)) + np.arctan(u / ac) / (2.0 * ac)

    def F1(u):
        return -ac * ac / (2.0 * (u * u + ac * ac))

    r = A * (F0(u1) - F0(u0)) + c1[None, :] * (F1(u1) - F1(u0))
    return r.sum(axis=1)


# ====================================================================== bant yapısı
class Band:
    """Kane dispersiyonlu (parabolik olmayan), anizotrop kütleli vadi / bant."""

    def __init__(self, d):
        self.name = str(d.get("name", ""))
        self.dE = float(d.get("dE", 0.0))
        self.deg = float(d.get("deg", 1.0))
        m = d.get("m")
        self.ml = float(d.get("ml", m if m is not None else 0.3))
        self.mt = float(d.get("mt", m if m is not None else self.ml))
        self.alpha = max(float(d.get("alpha", 0.0)), 0.0)
        self.md = (self.ml * self.mt * self.mt) ** (1.0 / 3.0) * M0
        self.mc = 3.0 / (1.0 / self.ml + 2.0 / self.mt) * M0

    def _xg(self, E):
        xi = np.maximum(np.asarray(E, float) - self.dE, 0.0)
        return xi, xi * (1.0 + self.alpha * xi)

    def rho1(self, E):
        """Spin ve vadi başına serbest DOS, 1/(eV·m³)."""
        xi, g = self._xg(E)
        return (2.0 * self.md) ** 1.5 * np.sqrt(g * QE) * (1.0 + 2.0 * self.alpha * xi) \
            / (4.0 * math.pi ** 2 * HBAR ** 3) * QE

    def v2x(self, E):
        """Bir eksen boyunca hız karesi ⟨v_x²⟩ (m²/s²), iletkenlik kütlesiyle."""
        xi, g = self._xg(E)
        return 2.0 * g * QE / (3.0 * self.mc * (1.0 + 2.0 * self.alpha * xi) ** 2)

    def k(self, E, floor=1e-5):
        xi = np.maximum(np.asarray(E, float) - self.dE, floor)
        g = xi * (1.0 + self.alpha * xi)
        return np.sqrt(2.0 * self.md * g * QE) / HBAR

    def E_of_k(self, k):
        g = (HBAR * np.asarray(k, float)) ** 2 / (2.0 * self.md) / QE
        if self.alpha > 0:
            xi = (np.sqrt(1.0 + 4.0 * self.alpha * g) - 1.0) / (2.0 * self.alpha)
        else:
            xi = g
        return self.dE + xi


def _getp(d, path, default=None):
    cur = d
    for p in path.split("."):
        if isinstance(cur, list):
            try:
                cur = cur[int(p)]
            except (ValueError, IndexError):
                return default
        elif isinstance(cur, dict):
            if p not in cur:
                return default
            cur = cur[p]
        else:
            return default
    return cur


# ====================================================================== taşıyıcı sistemi
class CarrierSystem:
    """Bir taşıyıcı türü (n veya p) için k-uzayı modeli ve SCBA çözücüsü."""

    MECH_LABELS = {"ac": "Akustik DP", "op": "Optik / vadiler-arası DP", "pop": "Polar optik (Fröhlich)",
                   "imp": "İyonize safsızlık (T-matris + RPA)", "alloy": "Alaşım", "dis": "Düzensizlik"}

    def __init__(self, m, kind):
        ft = m["ft"]
        c = ft[kind]
        self.kind = kind
        self.bands = [Band(b) for b in c["bands"]]
        self.nb = len(self.bands)
        self.S = np.array([2.0 * b.deg for b in self.bands])
        self.Xi = float(c.get("Xi", 0.0))
        self.modes = list(c.get("modes", []))
        self.interband = bool(c.get("interband", False))
        self.Wd = float(c.get("Wd", 0.0)) * 1e-6  # eV²·cm³ -> eV²·m³
        self.tmat = bool(ft.get("tmatrix", True))  # safsızlık saçılmasında Born ötesi T-matris
        lat = ft.get("lat", {})
        self.rho_m = float(m.get("rho", 2.33)) * 1e3
        self.vl = float(lat.get("vl", 5e5)) * 1e-2
        d = ft.get("diel", {})
        self.eps_s = float(m.get("eps", 10.0))
        self.eps_inf = float(d.get("eps_inf", self.eps_s))
        self.hwLO = float(d.get("hwLO", 0.0))
        self.pop = bool(c.get("pop", True)) and self.hwLO > 0 and self.eps_inf < self.eps_s
        # esnek olmayan POP için merdiven (Rode) tepe düzeltmesi: Γ_tr,pop / popv
        self.popv = max(float(c.get("popv", 1.0)), 1e-3)
        gb = c.get("gb") or {}
        self.gbL = float(gb.get("L", 0.0)) * 1e-4  # µm -> cm
        self.gbPhi = float(gb.get("phiB", 0.0))
        al = ft.get("alloy", {})
        x, U, a = float(al.get("x", 0.0)), float(al.get("U", 0.0)), float(al.get("a", 5.65))
        omega = (a * 1e-10) ** 3 / 4.0
        self.alloy = 2.0 * math.pi * x * (1.0 - x) * omega * U * U if x > 0 and U > 0 else 0.0
        E = EG
        self.rho0 = np.array([b.rho1(E) for b in self.bands])
        self.g0 = np.array([b.rho1(E) * b.v2x(E) for b in self.bands])
        self.kE = np.array([b.k(E) for b in self.bands])

    # ------------------------------------------------------------ kimyasal potansiyel
    def _mu(self, rho, N, kT, mu0=None):
        E = EG
        rt = (self.S[:, None] * rho).sum(axis=0)
        if mu0 is None:
            Nc = _trapz(rt * np.exp(-np.clip(E / kT, -50, 700)), E)
            mu0 = kT * math.log(max(N, 1.0) / max(Nc, 1e-300))
        mu = float(min(max(mu0, -2.0), 1.5))
        lnN = math.log(N)
        for _ in range(60):
            f = fermi((E - mu) / kT)
            n = _trapz(rt * f, E)
            dn = _trapz(rt * f * (1.0 - f), E) / kT
            if n <= 0 or dn <= 0:
                mu += 0.05
                continue
            step = -(math.log(n) - lnN) * n / dn
            step = max(-0.1, min(0.1, step))
            mu += step
            if abs(step) < 1e-10:
                break
        return mu

    # ------------------------------------------------------------ Lindhard (Maldague)
    def _lindhard_shape(self, mu, kT):
        """Sonlu-T statik Lindhard polarizasyonu Π(q) (1/(J·m³)), Maldague integrali ile."""
        Pi = np.zeros(len(_QG))
        for v, b in enumerate(self.bands):
            xp = EG[EG > 0.0]
            kF = np.sqrt(2.0 * b.md * xp * QE) / HBAR
            rhoF = b.md * kF / (2.0 * math.pi ** 2 * HBAR ** 2)  # 1/(J m^3), spin başına
            x = _QG[:, None] / (2.0 * kF[None, :])
            with np.errstate(divide="ignore", invalid="ignore"):
                L = 0.5 + (1.0 - x * x) / (4.0 * x) * np.log(np.abs((1.0 + x) / (1.0 - x)))
            L = np.where(x < 1e-4, 1.0 - x * x / 3.0, L)
            L = np.where(np.abs(1.0 - x) < 1e-9, 0.5, L)
            L = np.nan_to_num(L, nan=0.5)
            y = np.abs((mu - b.dE - xp) / kT)
            w = np.exp(-y) / (1.0 + np.exp(-y)) ** 2 / kT  # 1/(4kT cosh²) (1/eV)
            Pi += self.S[v] * _trapz(rhoF[None, :] * L * w[None, :], xp, axis=1)
        return Pi

    # ------------------------------------------------------------ öz-enerji
    def _gamma(self, rho, f, mu, T, kT, N, a_prev, want=False):
        E = EG
        nE = len(E)
        nb = self.nb
        Gq = np.zeros((nb, nE))
        Gt = np.zeros((nb, nE))
        parts = {k: np.zeros((nb, nE)) for k in self.MECH_LABELS} if want else None
        deg = np.array([b.deg for b in self.bands])
        rho_all = (deg[:, None] * rho).sum(axis=0)

        def add(key, v, gq, gt=None):
            gt = gq if gt is None else gt
            Gq[v] += gq
            Gt[v] += gt
            if want:
                parts[key][v] += gt

        def rho_at(w, Eq):
            if w == -1:
                return np.interp(Eq, E, rho_all, left=0.0, right=rho_all[-1])
            return np.interp(Eq, E, rho[w], left=0.0, right=rho[w][-1])

        # perdeleme
        mf = f * (1.0 - f) / kT
        chi = float(np.sum([self.S[v] * _trapz(rho[v] * mf, E) for v in range(nb)]))  # 1/(eV m^3)
        chi_si = chi / QE
        Pi = None
        if N > 0:
            Pi = self._lindhard_shape(mu, kT)
            if Pi[0] > 0:
                Pi *= chi_si / Pi[0]
            else:
                Pi = np.full(len(_QG), chi_si)
        pref_q = QE * QE / (EPS0 * self.eps_s)
        for v, b in enumerate(self.bands):
            rfin = rho_all if self.interband else rho[v]
            # akustik DP (eşbölüşüm)
            if self.Xi > 0:
                add("ac", v, 2.0 * math.pi * self.Xi ** 2 * KB * T * rfin / (self.rho_m * self.vl ** 2))
            # optik / vadiler-arası DP
            for md in self.modes:
                fr = int(md.get("from", 0))
                if fr != -1 and fr != v:
                    continue
                to = md.get("to")
                to = v if to is None else int(to)
                if self.interband and md.get("to") is None:
                    to = -1
                Eph = float(md["E"])
                D = float(md["D"]) * QE * 100.0
                Z = float(md.get("Z", 1.0))
                omega = Eph * QE / HBAR
                pref = math.pi * HBAR * D * D * Z / (self.rho_m * omega) / QE ** 2
                nq = float(bose(Eph / kT))
                ra = rho_at(to, E + Eph)
                re = rho_at(to, E - Eph)
                fa = fermi((E + Eph - mu) / kT)
                fe = fermi((E - Eph - mu) / kT)
                add("op", v, pref * ((nq + fa) * ra + (nq + 1.0 - fe) * re))
            # kendi-tutarlı genişlemeyle etkin momentum: |k| = k(sqrt(ξ² + (Γ/2)²))
            # (kabuk dışı durumlarda Born ıraksamasını ve kuyrukta pozitif geri beslemeyi giderir)
            av = a_prev[v]

            def keff(Eq):
                xi = Eq - b.dE
                return b.k(b.dE + np.sqrt(xi * xi + av * av))

            k = keff(E)
            # Fröhlich polar optik
            if self.pop:
                hw = self.hwLO
                CF = QE * QE * (hw * QE) * (1.0 / self.eps_inf - 1.0 / self.eps_s) / (2.0 * EPS0)
                nq = float(bose(hw / kT))
                gq = np.zeros(nE)
                gt = np.zeros(nE)
                for sgn in (1.0, -1.0):
                    Ep = E + sgn * hw
                    kp = keff(Ep)
                    occ = nq + fermi((Ep - mu) / kT) if sgn > 0 else nq + 1.0 - fermi((Ep - mu) / kT)
                    a2 = k * k + kp * kp
                    dk = np.maximum(np.abs(k - kp), 1e-3 * (k + kp))
                    A = np.log((k + kp) / dk) / (2.0 * k * kp)
                    Atr = np.maximum(A - (a2 * A - 1.0) / (2.0 * k * k), 0.0)
                    rp = rho_at(v, Ep)
                    c = 2.0 * math.pi * CF * occ * rp / QE ** 2
                    gq += c * A
                    gt += c * Atr
                add("pop", v, gq, gt / self.popv)
            # iyonize safsızlık (RPA–Lindhard perdelemeli Born × kısmi dalga T-matris oranı)
            if N > 0 and Pi is not None:
                q = 2.0 * k[:, None] * _R_IMP[None, :]
                qs2 = pref_q * np.exp(np.interp(np.log(q), np.log(_QG), np.log(np.maximum(Pi, 1e-300))))
                W = pref_q / (q * q + qs2)
                # yarı-klasik ayrım: dalga boyundan uzun erimli (q ≪ k) dalgalanmalar ömür
                # genişlemesi değil adyabatik enerji kayması üretir -> Γ_qp'den çıkarılır
                x4 = (q / k[:, None]) ** 4
                Iq = _trapz(W * W * q * q * x4 / (1.0 + x4), _S_IMP, axis=1)
                It = _trapz(W * W * q ** 4, _S_IMP, axis=1) / (2.0 * k * k)
                c = 2.0 * math.pi * N * rho[v] / QE ** 2 / (2.0 * k * k)
                # Born ötesi: perdelenmiş Coulomb için tam faz kaymaları (çoğunluk taşıyıcısı → çekici
                # merkez). κ = k a*, β = q_s a*, a* = 4πε ħ²/(m(ε) e²), m(ε) = m_d(1 + 2αξ)
                if self.tmat:
                    xe = np.sqrt((E - b.dE) ** 2 + av * av)
                    a_s = 4.0 * math.pi * EPS0 * self.eps_s * HBAR ** 2                         / (b.md * (1.0 + 2.0 * b.alpha * xe) * QE * QE)
                    c = c * tmatrix.ratio(k * a_s, math.sqrt(pref_q * chi_si) * a_s, attractive=True)
                add("imp", v, c * Iq, c * It)
            if self.alloy > 0:
                add("alloy", v, self.alloy * rfin)
            if self.Wd > 0:
                add("dis", v, 2.0 * math.pi * self.Wd * rfin)
        Gq = np.clip(Gq, 2e-5, 1.0)
        Gt = np.clip(Gt, 2e-5, 1.0)
        return Gq, Gt, parts, chi

    def mu_gb(self, T):
        """Seto tane-sınırı modeli: μ_gb = qL/√(2π m* kT) · exp(−Φ_B/kT)  (cm²/Vs)."""
        if self.gbL <= 0:
            return np.inf
        md = self.bands[0].md
        kT = KB * T
        return QE * self.gbL * 1e-2 / math.sqrt(2 * math.pi * md * kT) * math.exp(-self.gbPhi / (KB_EV * T)) * 1e4

    # ------------------------------------------------------------ SCBA + Kubo
    def solve(self, T, N_cm3, want=False, warm=None):
        E = EG
        kT = KB_EV * T
        N = float(N_cm3) * 1e6
        rho = self.rho0.copy() if warm is None else warm["rho"].copy()
        mu = None if warm is None else warm["mu"]
        Gq_old = np.full((self.nb, len(E)), 0.2 * kT) if warm is None else warm["Gq_mix"]
        parts = None
        for it in range(SCBA_ITERS):
            mu = self._mu(rho, N, kT, mu)
            f = fermi((E - mu) / kT)
            last = it == SCBA_ITERS - 1
            Gq, Gt, parts, chi = self._gamma(rho, f, mu, T, kT, N, 0.5 * Gq_old, want=want and last)
            # sönümlü (geometrik) karıştırma: SCBA salınımlarını bastırır
            Gmix = np.sqrt(Gq * Gq_old) if it < SCBA_ITERS - 1 else Gq
            Gq_old = Gmix
            rho = np.array([lorentz_conv(E, self.rho0[v], E, 0.5 * Gmix[v]) for v in range(self.nb)])
        mu = self._mu(rho, N, kT, mu)
        f = fermi((E - mu) / kT)
        mf = f * (1.0 - f) / kT
        sig_b = np.array([QE * HBAR_EV * self.S[v] * (Gq[v] / Gt[v])
                          * lorentz2_int(E, self.g0[v], E, 0.5 * Gq[v]) / math.pi for v in range(self.nb)])
        sig = sig_b.sum(axis=0)
        L0 = _trapz(sig * mf, E)
        L1 = _trapz(sig * mf * (E - mu), E)
        L2 = _trapz(sig * mf * (E - mu) ** 2, E)
        mob = L0 / (QE * N) * 1e4
        mob_band = mob
        if self.gbL > 0 and mob > 0:
            mob = 1.0 / (1.0 / mob + 1.0 / self.mu_gb(T))
        r1 = L1 / L0 if L0 > 0 else 2.0 * kT
        etr = (r1 + mu) / kT
        lor = (L2 / L0 - r1 * r1) / (T * T) if L0 > 0 else 2.0 * KB_EV ** 2
        chi = float(np.sum([self.S[v] * _trapz(rho[v] * mf, E) for v in range(self.nb)]))
        Nc = float(np.sum([self.S[v] * _trapz(rho[v] * np.exp(-np.clip(E / kT, -50, 700)), E)
                           for v in range(self.nb)])) * 1e-6
        # statik COHSEX (en alt bant): perdelenmiş değiş-tokuş + Coulomb deliği
        kap2 = QE * QE / (EPS0 * self.eps_s) * chi / QE
        b0 = self.bands[0]
        sel = E >= b0.dE
        kk = self.kE[0][sel]
        Sx = -QE / (2.0 * math.pi ** 2 * EPS0 * self.eps_s) * _trapz(kk * kk * f[sel] / (kk * kk + kap2), kk)
        # Coulomb deliği: tek plazmon kutbu yaklaşımı (Haug–Koch, dinamik perdeleme)
        #   Σ_CH = −(e²/4π²ε) ∫ dq ω_pl² / [ω_q (ω_q + ε_q)],  ω_q² = ω_pl²(1 + q²/κ²) + ε_q²
        #   (ε_q → 0 limitinde statik COHSEX: −e²κ/8πε)
        wpl2 = (HBAR ** 2) * N * QE * QE / (EPS0 * self.eps_s * b0.mc)  # (ħω_pl)² J²
        kap = math.sqrt(max(kap2, 0.0))
        if kap > 0 and wpl2 > 0:
            qg = kap * np.logspace(-4, 2.5, 160)
            eq = (HBAR * qg) ** 2 / (2.0 * b0.md)
            wq = np.sqrt(wpl2 * (1.0 + (qg / kap) ** 2) + eq * eq)
            Sch = -QE / (4.0 * math.pi ** 2 * EPS0 * self.eps_s) * _trapz(wpl2 / (wq * (wq + eq)), qg)
            Sch_static = -QE * kap / (8.0 * math.pi * EPS0 * self.eps_s)
            Sch = max(Sch, Sch_static)
        else:
            Sch = 0.0
        out = {"mu": mu, "eta": mu / kT, "mob": mob, "mob_band": mob_band, "etr": etr, "lor": lor, "chi": chi * 1e-6,
               "Nc": Nc, "Sx": Sx, "Sch": Sch, "rho": rho, "Gq_mix": Gq_old}
        if want:
            out.update({"Gq": Gq, "Gt": Gt, "parts": parts, "sigma": sig, "sig_b": sig_b, "f": f})
        return out


# ====================================================================== fononlar
class Lattice:
    NQ = 120

    def __init__(self, m):
        ft = m.get("ft", {})
        lat = ft.get("lat", {})
        self.ok = bool(lat)
        if not self.ok:
            return
        self.nat = float(lat.get("nat", 5e22)) * 1e6
        self.M = float(lat.get("M", 28.0)) * AMU
        self.thD = float(lat.get("thetaD", 400.0))
        self.vL = float(lat.get("vl", 5e5)) * 1e-2
        self.vT = float(lat.get("vt", 3e5)) * 1e-2
        self.gamma = float(lat.get("gamma", 1.0))
        self.Gm = float(lat.get("Gm", 1e-4))
        self.Gdop = float(lat.get("Gdop", 0.2))
        self.Lb = float(lat.get("L", 0.1)) * 1e-2
        self.amorph = bool(lat.get("amorph", False))
        self.rho_m = float(m.get("rho", 2.33)) * 1e3
        self.qD = (6.0 * math.pi ** 2 * self.nat) ** (1.0 / 3.0)
        self.q = self.qD * (np.arange(self.NQ) + 0.5) / self.NQ
        self.dq = self.qD / self.NQ
        self.br = []
        for v, mult, la in ((self.vL, 1.0, True), (self.vT, 2.0, False)):
            w = 2.0 * v * self.qD / math.pi * np.sin(math.pi * self.q / (2.0 * self.qD))
            vg = v * np.cos(math.pi * self.q / (2.0 * self.qD))
            self.br.append((v, mult, la, w, vg))

    def rates(self, T, N_cm3=0.0, sys=None, mu=None, Xi=None):
        """Dal başına fonon sönüm hızları (1/s): {ad: [dal dizileri]}."""
        out = []
        for v, mult, la, w, vg in self.br:
            BU = HBAR * self.gamma ** 2 / (self.M * v * v * self.thD)
            r = {"U": BU * w * w * T * math.exp(-self.thD / (3.0 * T)),
                 "I": (self.Gm + self.Gdop * max(N_cm3, 0.0) * 1e6 / self.nat) * w ** 4
                 / (4.0 * math.pi * self.nat * v ** 3),
                 "B": vg / self.Lb + 1e-30}
            if la and sys is not None and mu is not None and N_cm3 > 0:
                r["eph"] = self._eph(w, T, sys, mu, Xi if Xi is not None else sys.Xi)
            out.append(r)
        return out

    def _eph(self, w, T, sys, mu, Xi):
        """Elektron–fonon: 1/τ = (2/ħ)|M_q|² Im χ₀(q,ω),  |M_q|² = Ξ²ħq²/(2ρω)."""
        q = self.q
        kT = KB * T
        im = np.zeros_like(q)
        for v, b in enumerate(sys.bands):
            eq = (HBAR * q) ** 2 / (2.0 * b.md)
            hw = HBAR * w
            Em = (hw - eq) ** 2 / (4.0 * eq)
            Ep = (hw + eq) ** 2 / (4.0 * eq)
            muv = (mu - b.dE) * QE
            lg = np.logaddexp(0.0, (muv - Em) / kT) - np.logaddexp(0.0, (muv - Ep) / kT)
            im += sys.S[v] * b.md ** 2 * kT / (4.0 * math.pi * HBAR ** 4 * q) * lg
        Xj = Xi * QE
        return Xj * Xj * q * q * im / (self.rho_m * w)

    def kappa(self, T, N_cm3=0.0, sys=None, mu=None):
        """Örgü ısıl iletkenliği (W/cm·K)."""
        k = 0.0
        for (v, mult, la, w, vg), r in zip(self.br, self.rates(T, N_cm3, sys, mu)):
            inv = sum(r.values())
            x = HBAR * w / (KB * T)
            ex = np.exp(-x)
            C = KB * x * x * ex / (1.0 - ex) ** 2
            k += mult * np.sum(self.q ** 2 * C * vg ** 2 / inv) * self.dq / (6.0 * math.pi ** 2)
        return k / 100.0

    def cahill(self, T):
        tot = 0.0
        for v, mult in ((self.vL, 1.0), (self.vT, 2.0)):
            Th = v * HBAR / KB * (6.0 * math.pi ** 2 * self.nat) ** (1.0 / 3.0)
            x = np.linspace(1e-6, Th / T, 300)
            ex = np.exp(-x)
            tot += mult * v * (T / Th) ** 2 * _trapz(x ** 3 * ex / (1.0 - ex) ** 2, x)
        return (math.pi / 6.0) ** (1.0 / 3.0) * KB * self.nat ** (2.0 / 3.0) * tot / 100.0


def debye_c(T, thD):
    """Debye ısı sığası, 3Nk_B'ye göre normalize."""
    x = np.linspace(1e-6, thD / T, 400)
    ex = np.exp(-x)
    return 3.0 * (T / thD) ** 3 * _trapz(x ** 4 * ex / (1.0 - ex) ** 2, x)


def bloch_gruneisen(T, th):
    x = np.linspace(1e-6, th / T, 400)
    return (T / th) ** 5 * _trapz(x ** 5 / (np.expm1(x) * (-np.expm1(-x))), x)


def ahc_shift(m, T):
    """Allen–Heine–Cardona e-fonon öz-enerjisinden ΔEg(T) = Eg(T) − Eg(300 K) (eV)."""
    a = (m.get("ft") or {}).get("ahc") or {}
    aB = float(a.get("aB", 0.0))
    th = float(a.get("thB", 300.0))
    T = np.asarray(T, float)
    return -2.0 * aB * (bose(th / np.maximum(T, 1.0)) - float(bose(th / T_REF)))


# ====================================================================== tablolar ve önbellek
def _hash(m):
    keys = ["ft", "eps", "rho", "Eg", "nk", "n_r", "alpha0", "Eg_opt", "category"]
    d = {k: m.get(k) for k in keys}
    d["_v"] = VERSION
    s = json.dumps(d, sort_keys=True, default=float)
    return hashlib.sha1(s.encode()).hexdigest()[:16]


def _lock_for(h):
    with _GLOBAL_LOCK:
        return _LOCKS.setdefault(h, threading.Lock())


def tables(m, log=None):
    """Malzemenin (T, N) tepki tabloları (önbellekli)."""
    if "ft" not in m:
        return None
    h = _hash(m)
    if h in _MEM:
        return _MEM[h]
    with _lock_for(h):
        if h in _MEM:
            return _MEM[h]
        path = os.path.join(_CACHE_DIR, f"ft_{m.get('key', 'x')}_{h}.npz")
        tab = None
        if os.path.exists(path):
            try:
                with np.load(path, allow_pickle=False) as z:
                    tab = {k: z[k] for k in z.files}
            except Exception:  # noqa: BLE001
                tab = None
        if tab is None:
            t0 = time.time()
            tab = _build(m)
            if log:
                log(f"k-uzayı tabloları hesaplandı: {m.get('key')} ({time.time() - t0:.1f} s)")
            try:
                os.makedirs(_CACHE_DIR, exist_ok=True)
                tmp = path + ".tmp.npz"
                np.savez(tmp, **tab)
                os.replace(tmp, path)
            except OSError:
                pass
        _MEM[h] = tab
        return tab


def _build(m):
    cat = m.get("category")
    nT = len(T_GRID)
    tab = {"T": T_GRID.copy(), "lN": LOGN_GRID.copy()}
    lat = Lattice(m)
    th = float(((m.get("ft") or {}).get("lat") or {}).get("thetaD", 400.0))
    cD = np.array([debye_c(T, th) for T in T_GRID])
    tab["cpr"] = cD / debye_c(T_REF, th)  # c_p(T)/c_p(300 K)
    if cat == "semiconductor":
        nN = len(N_GRID)
        for kind in ("n", "p"):
            sys = CarrierSystem(m, kind)
            arrs = {k: np.zeros((nT, nN)) for k in ("mob", "etr", "eta", "lor", "chi", "Sx", "Sch", "kL")}
            Nc = np.zeros(nT)
            for iT, T in enumerate(T_GRID):
                warm = None
                for iN, N in enumerate(N_GRID):
                    r = sys.solve(T, N, warm=warm)
                    kT = KB_EV * T
                    if warm is not None and (not np.isfinite(r["mob"]) or r["mu"] > EG[-1] - 10 * kT):
                        r = dict(warm)  # Fermi seviyesi ızgara dışında: son geçerli değer
                    warm = r
                    for k in ("mob", "etr", "eta", "lor", "chi", "Sx", "Sch"):
                        arrs[k][iT, iN] = r[k]
                    if iN == 0:
                        Nc[iT] = r["Nc"]
                    if lat.ok and not lat.amorph:
                        arrs["kL"][iT, iN] = lat.kappa(T, N, sys, r["mu"])
            for k, v in arrs.items():
                tab[f"{k}_{kind}"] = v
            tab[f"Nc_{kind}"] = Nc
        if lat.ok and lat.amorph:
            tab["kr"] = np.array([lat.cahill(T) for T in T_GRID]) / lat.cahill(T_REF)
        tab["Bratio"] = _brad_ratio(m)
    else:
        tab["kr"] = _kappa_other(m, lat)
    return tab


def _kappa_other(m, lat):
    """κ(T)/κ(300 K) oranı (yalıtkan / metal)."""
    k300 = 1.0
    ft = m.get("ft") or {}
    if m.get("category") == "metal":
        mt = ft.get("metal", {})
        th = float(mt.get("thetaD", 300.0))
        rr = float(mt.get("rr", 0.02))
        fph = float(mt.get("fph", 0.02))
        ke = (1.0 - fph) * k300 * 1e2  # ölçekten bağımsız (oran)
        rho300 = LORENZ0 * T_REF / ke
        rho0 = rr * rho300
        A = (rho300 - rho0) / bloch_gruneisen(T_REF, th)
        out = []
        for T in T_GRID:
            rho = rho0 + A * bloch_gruneisen(T, th)
            out.append(LORENZ0 * T / rho + fph * k300 * 1e2 * T_REF / T)
        out = np.array(out)
        return out / np.interp(T_REF, T_GRID, out)
    if lat.ok and lat.amorph:
        return np.array([lat.cahill(T) for T in T_GRID]) / lat.cahill(T_REF) * k300
    if lat.ok:
        return np.array([lat.kappa(T) for T in T_GRID]) / lat.kappa(T_REF) * k300
    return np.full(len(T_GRID), k300)


def _brad_ratio(m):
    """van Roosbroeck–Shockley: B(T)/B(300) soğurma spektrumundan (kenar AHC ile kaydırılır)."""
    from . import materials as matdb

    def vrs(T):
        kT = KB_EV * T
        dEg = float(ahc_shift(m, T))
        Eg = float(m.get("Eg", 1.0)) + dEg
        Egopt = float(m.get("Eg_opt", m.get("Eg", 1.0))) + dEg
        E0 = min(Eg, Egopt)
        E = np.linspace(max(E0 - 6 * kT, 0.05), max(Eg, Egopt) + 0.8, 600)
        lam = HC_EVNM / np.maximum(E - dEg, 1e-3)
        nc = matdb.refractive_index(m, lam)
        nr = np.real(nc)
        alpha = 4 * math.pi * np.imag(nc) / (lam * 1e-9)  # 1/m
        # tablo dışı (kırpılmış) alt-aralık kuyruğu yerine Urbach kesmesi (E_u = 12 meV)
        alpha = alpha * np.exp(np.minimum(E - E0, 0.0) / 0.012)
        EJ = E * QE
        R0 = _trapz(8 * math.pi * nr ** 2 * EJ ** 2 * alpha / (HPL ** 3 * CLIGHT ** 2)
                    * np.exp(-(E - Eg) / kT), EJ)
        ni2 = float(m["Nc"]) * float(m["Nv"]) * 1e12 * (T / T_REF) ** 3
        return R0 / ni2 * 1e6  # cm^3/s
    try:
        b = np.array([vrs(T) for T in T_GRID])
        b300 = vrs(T_REF)
        ok = np.all(np.isfinite(b)) and b300 > 0 and np.all(b > 0)
        if ok:
            return b / b300
    except Exception:  # noqa: BLE001
        pass
    return (T_REF / T_GRID) ** 1.5


# ====================================================================== tablo okuma
def _fidx(grid, x):
    x = np.clip(np.asarray(x, float), grid[0], grid[-1])
    fi = np.interp(x, grid, np.arange(len(grid), dtype=float))
    i0 = np.clip(np.floor(fi).astype(int), 0, len(grid) - 2)
    return i0, fi - i0


def interp_T(arr, T, log=False):
    i0, w = _fidx(T_GRID, T)
    a = np.log(arr) if log else arr
    v = a[i0] * (1 - w) + a[i0 + 1] * w
    return np.exp(v) if log else v


def interp_TN(tab, T, N, log=False):
    T = np.asarray(T, float)
    N = np.broadcast_to(np.asarray(N, float), T.shape) if np.ndim(T) else np.asarray(N, float)
    iT, wT = _fidx(T_GRID, T)
    iN, wN = _fidx(LOGN_GRID, np.log10(np.maximum(N, 1.0)))
    a = np.log(np.maximum(tab, 1e-300)) if log else tab
    v = (a[iT, iN] * (1 - wT) * (1 - wN) + a[iT + 1, iN] * wT * (1 - wN)
         + a[iT, iN + 1] * (1 - wT) * wN + a[iT + 1, iN + 1] * wT * wN)
    return np.exp(v) if log else v


# ====================================================================== analiz (arayüz)
def analysis(m, T=300.0, N=1e16, ref=None):
    """Malzeme düzenleyicideki 'k-uzayı analizi' sekmesi için veri."""
    T = float(min(max(T, T_GRID[0]), T_GRID[-1]))
    N = float(min(max(N, N_GRID[0]), N_GRID[-1]))
    out = {"key": m.get("key"), "label": m.get("label"), "T": T, "N": N, "category": m.get("category")}
    tab = tables(m)
    Tl = T_GRID.tolist()
    out["Tgrid"] = Tl
    out["cp_T"] = (float(m.get("cp", 0.5)) * tab["cpr"]).tolist()
    if m.get("category") != "semiconductor":
        out["kth_T"] = (float(m.get("kth", 0.01)) * tab["kr"]).tolist()
        return out
    out["Ngrid"] = N_GRID.tolist()
    lat = Lattice(m)
    car = {}
    for kind in ("n", "p"):
        sys = CarrierSystem(m, kind)
        r = sys.solve(T, N, want=True)
        E = EG
        sgn = 1.0 if kind == "n" else -1.0
        bands = []
        for b in sys.bands:
            kmax = float(b.k(b.dE + 0.6, floor=0.0))
            kk = np.linspace(0.0, kmax, 60)
            bands.append({"name": b.name, "deg": b.deg, "k": (kk * 1e-9).tolist(),
                          "E": (sgn * b.E_of_k(kk)).tolist(), "md": b.md / M0, "mc": b.mc / M0})
        dos0 = (sys.S[:, None] * sys.rho0).sum(axis=0) * 1e-6 * 1e-21  # 1/(eV·cm³) / 1e21
        dosI = (sys.S[:, None] * r["rho"]).sum(axis=0) * 1e-6 * 1e-21
        rates = {}
        for key, lab in CarrierSystem.MECH_LABELS.items():
            g = r["parts"][key][0]
            if np.any(g > 0):
                rates[key] = {"label": lab, "y": (g / HBAR_EV).tolist()}
        tot = r["Gt"][0] / HBAR_EV
        # spektral fonksiyon A(k, ε), en alt bant
        b0 = sys.bands[0]
        Ew = np.linspace(-0.06, 0.35, 120) + b0.dE
        kmax = float(b0.k(b0.dE + 0.3, floor=0.0))
        kk = np.linspace(0.0, kmax, 90)
        xi = b0.E_of_k(kk)
        a = 0.5 * np.interp(Ew, E, r["Gq"][0])
        A = (a[:, None] / math.pi) / ((Ew[:, None] - xi[None, :]) ** 2 + a[:, None] ** 2)
        sel = (E > -0.03) & (E < 0.8)
        car[kind] = {
            "bands": bands, "E": E[sel].tolist(), "dos0": dos0[sel].tolist(), "dosI": dosI[sel].tolist(),
            "rates": rates, "rate_tot": tot[sel].tolist(),
            "rates_sel": {k: (np.asarray(v["y"])[sel]).tolist() for k, v in rates.items()},
            "mu_eV": r["mu"], "mob": r["mob"], "S": -sgn * KB_EV * (r["etr"] - r["eta"]) * 1e3,
            "Sx": r["Sx"] * 1e3, "Sch": r["Sch"] * 1e3, "f": r["f"][sel].tolist(),
            "spec": {"k": (kk * 1e-9).tolist(), "E": (sgn * Ew).tolist(),
                     "A": np.log10(np.maximum(A, 1e-6)).astype(np.float32)},
        }
        mobT = interp_TN(tab[f"mob_{kind}"], T_GRID, np.full(len(T_GRID), N), log=True)
        mobT0 = tab[f"mob_{kind}"][:, 0]
        car[kind]["mob_T"] = mobT.tolist()
        car[kind]["mob_T0"] = mobT0.tolist()
        iT = np.full(len(N_GRID), T)
        car[kind]["mob_N"] = interp_TN(tab[f"mob_{kind}"], iT, N_GRID, log=True).tolist()
        etrT = interp_TN(tab[f"etr_{kind}"], T_GRID, np.full(len(T_GRID), N))
        etaT = interp_TN(tab[f"eta_{kind}"], T_GRID, np.full(len(T_GRID), N))
        car[kind]["S_T"] = (-sgn * KB_EV * (etrT - etaT) * 1e3).tolist()  # mV/K
        car[kind]["Nc_T"] = tab[f"Nc_{kind}"].tolist()
        if "kr" in tab:  # amorf örgü: Cahill–Pohl oranı × κ(300)
            car[kind]["kL_T"] = car[kind]["kL_T0"] = (float(m.get("kth", 0.01)) * tab["kr"]).tolist()
        else:
            car[kind]["kL_T"] = interp_TN(tab[f"kL_{kind}"], T_GRID, np.full(len(T_GRID), N)).tolist()
            car[kind]["kL_T0"] = tab[f"kL_{kind}"][:, 0].tolist()
        Sch = interp_TN(tab[f"Sch_{kind}"], iT, N_GRID)
        Sx = interp_TN(tab[f"Sx_{kind}"], iT, N_GRID)
        car[kind]["bgn_N"] = (-(2 * Sch + Sx) * 1e3).tolist()  # meV
    out["n"], out["p"] = car["n"], car["p"]
    dEg = ahc_shift(m, T_GRID)
    out["Eg_T"] = (float(m["Eg"]) + dEg).tolist()
    out["B_T"] = (float(m.get("Brad", 0.0)) * tab["Bratio"]).tolist()
    if lat.ok and not lat.amorph:
        rr = lat.rates(T)
        out["phonon"] = {"q": (lat.q / lat.qD).tolist(),
                         "w": (HBAR_EV * np.asarray(lat.br[0][3]) * 1e3).tolist(),
                         "wT": (HBAR_EV * np.asarray(lat.br[1][3]) * 1e3).tolist(),
                         "rates": {k: v.tolist() for k, v in rr[0].items()}}
    if ref is not None:
        mob = ref.get("mob") or {}

        def ct(c):
            p = mob.get(c)
            base = float(ref["mun" if c == "n" else "mup"])
            if not p:
                return [base] * len(N_GRID)
            mn, mx, nr, al = p
            return (mn + (mx - mn) / (1 + (N_GRID / nr) ** al)).tolist()
        out["ct_n"], out["ct_p"] = ct("n"), ct("p")
    return out
