"""Katkı (doping) profilleri.

Her bölge bir katkı listesi taşır. Her öğe:
  {"type": "donor"|"acceptor", "profile": "uniform"|"gaussian"|"erfc"|"linear",
   "N": tepe/yüzey yoğunluğu (cm^-3), "side": "top"|"bottom"|"left"|"right",
   "depth": gauss merkez derinliği (µm), "sigma": gauss genişliği (µm),
   "L": erfc karakteristik uzunluğu (µm), "N2": doğrusal profil karşı yüz değeri}
Derinlik, bölgenin sınırlayıcı kutusunun seçilen yüzünden ölçülür (y aşağı doğru artar).
"""
import numpy as np
from scipy.special import erfc


def _depth(x, y, bb, side):
    x0, y0, x1, y1 = bb
    if side == "bottom":
        return y1 - y, y1 - y0
    if side == "left":
        return x - x0, x1 - x0
    if side == "right":
        return x1 - x, x1 - x0
    return y - y0, y1 - y0


def evaluate(doping_list, x, y, bb):
    """(Nd, Na) dizileri, cm^-3."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    Nd = np.zeros_like(x)
    Na = np.zeros_like(x)
    for d in doping_list or []:
        try:
            N = abs(float(d.get("N", 0.0)))
        except (TypeError, ValueError):
            continue
        if N <= 0 and d.get("profile") != "linear":
            continue
        prof = d.get("profile", "uniform")
        dep, ext = _depth(x, y, bb, d.get("side", "top"))
        if prof == "gaussian":
            d0 = float(d.get("depth", 0.0))
            sg = max(float(d.get("sigma", 0.1)), 1e-6)
            val = N * np.exp(-0.5 * ((dep - d0) / sg) ** 2)
        elif prof == "erfc":
            L = max(float(d.get("L", 0.1)), 1e-6)
            val = N * erfc(np.maximum(dep, 0.0) / L)
        elif prof == "linear":
            N2 = abs(float(d.get("N2", N)))
            f = np.clip(dep / max(ext, 1e-12), 0.0, 1.0)
            val = N + (N2 - N) * f
        else:
            val = np.full_like(x, N)
        if d.get("type", "donor") == "acceptor":
            Na += val
        else:
            Nd += val
    return Nd, Na
