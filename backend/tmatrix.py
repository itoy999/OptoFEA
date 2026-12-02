"""İyonize safsızlık saçılması için kısmi dalga (faz kayması, tam T-matris) düzeltmesi.

Born yaklaşımı, perdelenmiş Coulomb (Yukawa) potansiyelinde Sommerfeld parametresi
η = 1/(k a*) küçük olmadıkça geçersizdir; yüksek katkıda (k_F a* ~ 1) çoğunluk taşıyıcılarının
çekici safsızlıklardan saçılmasını olduğundan az tahmin eder. Burada tam faz kaymaları
değişken faz (Calogero) denklemiyle hesaplanır:

    dδ_l/dz = ± 2η e^{−γz}/z · [ĵ_l(z) cos δ_l − ŷ_l(z) sin δ_l]²,    z = k r,
    η = 1/(k a*),  γ = q_s/k,  a* = 4πε ħ²/(m* e²),   (+ çekici, − itici)

ve taşınım (momentum gevşemesi) kesit alanı

    σ_tr = (4π/k²) Σ_l (l+1) sin²(δ_l − δ_{l+1})

Born fazları analitiktir: δ_l^B = ± η Q_l(1 + γ²/2) (Q_l: ikinci tür Legendre fonksiyonu) ve
Born kesiti Brooks–Herring biçimindedir: σ_tr^B = (2π/k⁴a*²)[ln(1+b) − b/(1+b)], b = 4/γ².
Yüksek l kuyruğu (fazlar küçük, Born geçerli) analitik Born toplamından alınır.

Sonuç boyutsuz oran R(κ, β) = σ_tr / σ_tr^B, κ = k a*, β = q_s a*; malzemeden bağımsızdır ve
bir kez hesaplanıp backend/tmatrix_R.npz dosyasına yazılır (python -m backend.tmatrix).
Alan teorisi motoru Γ_imp(ε)'yi (Born + RPA–Lindhard) bu oranla çarpar.
"""
import math
import os
import threading

import numpy as np
from scipy import special as sp

PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tmatrix_R.npz")
LOGK = np.linspace(-1.5, 1.5, 31)   # log10 κ
LOGB = np.linspace(-2.5, 1.5, 49)   # log10 β (Yukawa bağlı durum eşikleri β≈1.19, 0.22 … çevresinde sık)
LMAX = 48
R_MIN, R_MAX = 0.02, 50.0
_lock = threading.Lock()
_tab = None


def _zgrid(zmax, eta_max, c=0.15, hmax=0.05):
    """z ızgarası: güçlü çekimde faz hızı ~2η/z olduğundan h ≤ c·z/η (geometrik), sonra h = hmax."""
    r = c / max(eta_max, 1.0)
    zs = max(hmax / r, 1.0)
    n = int(math.ceil(math.log(zs / 1e-5) / math.log1p(r)))
    zg = np.geomspace(1e-5, zs, n + 1)
    zl = np.arange(zs + hmax, zmax + 1e-9, hmax)
    return np.concatenate([zg, zl])


def legendre_q(L, z, nt=6000):
    """Q_l(z), l = 0..L, z > 1: Q_l(z) = ∫₀^∞ (z + √(z²−1) cosh t)^−(l+1) dt.
    (Yukarı yönlü özyineleme Q_l minimal çözüm olduğundan kararsızdır; integral kararlıdır.)"""
    s = math.sqrt(max(z * z - 1.0, 1e-300))
    tmax = math.log(2.0 * (z + 1.0) / s) + 42.0
    t = np.linspace(0.0, tmax, nt)
    lnb = np.log(z + s * np.cosh(t))
    l1 = np.arange(1, L + 2)[:, None]
    f = np.exp(-l1 * lnb[None, :])
    return np.trapezoid(f, t, axis=1) if hasattr(np, "trapezoid") else np.trapz(f, t, axis=1)


def compute(logk=LOGK, logb=LOGB, L=LMAX, verbose=True, c=0.15):
    """R tablosunu hesaplar: dönüş (R_att, R_rep), biçim (len(logk), len(logb))."""
    kap = 10.0 ** np.asarray(logk, float)
    bet = 10.0 ** np.asarray(logb, float)
    K, B = np.meshgrid(kap, bet, indexing="ij")
    eta = (1.0 / K).ravel()
    gam = (B / K).ravel()
    P = eta.size
    ls = np.arange(L + 2)
    zmax = 4.0 * (L + 20) + 60.0
    z = _zgrid(zmax, float(eta.max()), c)
    zm = 0.5 * (z[1:] + z[:-1])
    nst = len(z) - 1

    def bes(zz):
        J = sp.spherical_jn(ls[:, None], zz[None, :]) * zz[None, :]
        with np.errstate(over="ignore", invalid="ignore"):
            Y = sp.spherical_yn(ls[:, None], zz[None, :]) * zz[None, :]
        # merkezcil engelin derininde katkı ihmal edilebilir (ve ŷ_l taşar): maske
        act = zz[None, :] >= 0.2 * np.maximum(ls[:, None] - 2, 0)
        J = np.where(act, J, 0.0)
        Y = np.where(act & np.isfinite(Y), Y, 0.0)
        return J, Y

    Jz, Yz = bes(z)
    Jm, Ym = bes(zm)
    z0 = 1.0 + 0.5 * gam * gam
    QB = np.array([legendre_q(L + 1, float(x)) for x in z0])  # (P, L+2) analitik Born: δ_l = ±η Q_l(z0)
    res = []
    for sgn in (1.0, -1.0):
        pref_e = (sgn * 2.0 * eta)[:, None]
        d = np.zeros((P, L + 2))     # tam faz
        db = np.zeros((P, L + 2))    # kısmi Born integrali (aynı ızgarada)
        n_avg = int(round(math.pi / 0.05))
        acc = np.zeros((P, L + 2))
        nacc = 0

        def rhs(dd, zz, J, Y):
            w = np.exp(-gam * zz) / zz
            s = J[None, :] * np.cos(dd) - Y[None, :] * np.sin(dd)
            return pref_e * w[:, None] * s * s, pref_e * w[:, None] * (J * J)[None, :]

        for i in range(nst):
            h = z[i + 1] - z[i]
            k1, b1 = rhs(d, z[i], Jz[:, i], Yz[:, i])
            k2, b2 = rhs(d + 0.5 * h * k1, zm[i], Jm[:, i], Ym[:, i])
            k3, _ = rhs(d + 0.5 * h * k2, zm[i], Jm[:, i], Ym[:, i])
            k4, b4 = rhs(d + h * k3, z[i + 1], Jz[:, i + 1], Yz[:, i + 1])
            d = d + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
            db = db + h / 6.0 * (b1 + 4 * b2 + b4)
            if i >= nst - n_avg:
                acc += d - db
                nacc += 1
            if verbose and i % 2000 == 0:
                print(f"  {'çekici' if sgn > 0 else 'itici'}: z = {z[i]:.1f} / {zmax:.0f}", flush=True)
        D = acc / max(nacc, 1)  # salınımlı kuyruğu son periyot üzerinden ortala
        # analitik Born fazları ve kesiti
        dB = sgn * eta[:, None] * QB
        dfull = dB + D
        l1 = ls[:-1] + 1.0
        s_ex = np.sum(l1[None, :] * np.sin(dfull[:, :-1] - dfull[:, 1:]) ** 2, axis=1)
        s_b = np.sum(l1[None, :] * (dB[:, :-1] - dB[:, 1:]) ** 2, axis=1)
        b = 4.0 / (gam * gam)
        with np.errstate(over="ignore"):
            sig_b_tot = 0.5 * (np.log1p(b) - b / (1.0 + b))  # Σ(l+1)(ΔQ)² η² karşılığı / η²
        sig_b_tot = sig_b_tot * eta * eta
        tail = np.maximum(sig_b_tot - s_b, 0.0)
        R = (s_ex + tail) / np.maximum(sig_b_tot, 1e-300)
        res.append(np.clip(R, R_MIN, R_MAX).reshape(K.shape))
    return res[0], res[1]


def table():
    global _tab
    if _tab is not None:
        return _tab
    with _lock:
        if _tab is None:
            if os.path.isfile(PATH):
                z = np.load(PATH)
                _tab = {"logk": z["logk"], "logb": z["logb"], "att": z["att"], "rep": z["rep"]}
            else:
                att, rep = compute(verbose=False)
                np.savez_compressed(PATH, logk=LOGK, logb=LOGB, att=att, rep=rep)
                _tab = {"logk": LOGK, "logb": LOGB, "att": att, "rep": rep}
    return _tab


def ratio(kappa, beta, attractive=True):
    """R(κ, β) = σ_tr(kısmi dalga) / σ_tr(Born); (log κ, log β) üzerinde çift doğrusal, sınırda sabit."""
    t = table()
    A = t["att"] if attractive else t["rep"]
    lk, lb = t["logk"], t["logb"]
    x = np.clip(np.log10(np.maximum(kappa, 1e-30)), lk[0], lk[-1])
    y = np.clip(np.log10(np.maximum(beta, 1e-30)), lb[0], lb[-1])
    x, y = np.broadcast_arrays(x, y)
    fi = (x - lk[0]) / (lk[1] - lk[0])
    fj = (y - lb[0]) / (lb[1] - lb[0])
    i = np.clip(np.floor(fi).astype(int), 0, len(lk) - 2)
    j = np.clip(np.floor(fj).astype(int), 0, len(lb) - 2)
    u, v = fi - i, fj - j
    lA = np.log(A)
    r = ((1 - u) * (1 - v) * lA[i, j] + u * (1 - v) * lA[i + 1, j]
         + (1 - u) * v * lA[i, j + 1] + u * v * lA[i + 1, j + 1])
    return np.exp(r)


if __name__ == "__main__":
    import time
    t0 = time.time()
    att, rep = compute()
    np.savez_compressed(PATH, logk=LOGK, logb=LOGB, att=att, rep=rep)
    print(f"yazıldı: {PATH} ({time.time() - t0:.0f} s)")
