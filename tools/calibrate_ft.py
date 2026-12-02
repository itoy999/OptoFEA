"""Alan teorisi parametrelerinin 300 K kalibrasyonu.

Her yarıiletken için (düşük katkı, N = 1e13 cm⁻³, T = 300 K):
  · elektron/boşluk mobilitesi veritabanı değerine (mun/mup): akustik Ξ ve tüm optik/vadiler-arası
    D değerleri ortak bir s çarpanıyla ölçeklenir (Fröhlich, alaşım vb. sabit kalır);
    yalnız düzensizlikle sınırlı malzemelerde (MAPbI3) W_d ayarlanır;
  · örgü ısıl iletkenliği (kth): etkin Grüneisen parametresi γ ayarlanır.
Kristal yalıtkanlar (Al2O3) için yalnızca γ. Sonuç backend/ft_calibration.json'a yazılır;
materials.py bunu içe aktarımda uygular.

Kullanım:  python tools/calibrate_ft.py
"""
import copy
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from backend import fieldtheory as ft  # noqa: E402
from backend import materials as matdb  # noqa: E402

OUT = os.path.join(ROOT, "backend", "ft_calibration.json")
T0, N0 = 300.0, 1e13


def mob(m, kind):
    return ft.CarrierSystem(m, kind).solve(T0, N0)["mob"]


def scaled(m, kind, s):
    m2 = copy.deepcopy(m)
    c = m2["ft"][kind]
    c["Xi"] = c.get("Xi", 0.0) * s
    for md in c.get("modes", []):
        md["D"] *= s
    return m2


def with_wd(m, kind, wd):
    m2 = copy.deepcopy(m)
    m2["ft"][kind]["Wd"] = wd
    return m2


def solve_log(fun, target, lo, hi, decreasing=True, it=40):
    """fun(x) monoton; log x üzerinde ikiye bölme."""
    flo, fhi = fun(lo), fun(hi)
    if decreasing and not (flo >= target >= fhi):
        return None, flo, fhi
    if not decreasing and not (flo <= target <= fhi):
        return None, flo, fhi
    a, b = math.log(lo), math.log(hi)
    for _ in range(it):
        c = 0.5 * (a + b)
        v = fun(math.exp(c))
        if (v > target) == decreasing:
            a = c
        else:
            b = c
        if b - a < 1e-4:
            break
    return math.exp(0.5 * (a + b)), flo, fhi


def main():
    cal = {}
    for key, m0 in matdb.MATERIALS.items():
        if "ft" not in m0 or key not in matdb.FT_RAW:
            continue
        # önceki kalibrasyonun üstüne değil, ham veriden başla (popv/Φ_B/s tekrar uygulanmasın)
        m = dict(m0)
        m["ft"] = copy.deepcopy(matdb.FT_RAW[key])
        c = {}
        if m["category"] == matdb.SEMI:
            for kind in ("n", "p"):
                target = float(m["mun" if kind == "n" else "mup"])
                base = m["ft"][kind]
                if base.get("gb"):
                    # polikristal: Seto tane-sınırı engeli Φ_B
                    def f_phi(ph):
                        m2 = copy.deepcopy(m)
                        m2["ft"][kind]["gb"]["phiB"] = ph
                        return mob(m2, kind)
                    x, flo, fhi = solve_log(f_phi, target, 1e-4, 1.0)
                    if x is not None:
                        c[f"phiB_{kind}"] = float(f"{x:.4g}")
                        print(f"{key} {kind}: μ hedef {target:g} -> Φ_B = {x:.4g} eV (Seto)")
                    else:
                        print(f"{key} {kind}: hedef {target:g} erişilemedi ({flo:.3g}..{fhi:.3g})")
                    continue
                x, flo, fhi = solve_log(lambda s_: mob(scaled(m, kind, s_), kind), target, 0.3, 5.0)
                if x is not None:
                    c[f"s_{kind}"] = float(f"{x:.4g}")
                    print(f"{key} {kind}: μ hedef {target:g} -> s = {c[f's_{kind}']:.4g}")
                    continue
                if flo < target and base.get("pop", True) and m["ft"].get("diel", {}).get("hwLO", 0) > 0:
                    # fonon DP'leri fiziksel aralıkta; Fröhlich sınırlı -> esnek olmayan tepe düzeltmesi
                    m1 = m

                    def f_v(vv):
                        m2 = copy.deepcopy(m1)
                        m2["ft"][kind]["popv"] = vv
                        return mob(m2, kind)
                    xv, vlo, vhi = solve_log(f_v, target, 1.0, 4.0, decreasing=False)
                    c[f"s_{kind}"] = 1.0
                    c[f"popv_{kind}"] = float(f"{(xv if xv is not None else (1.0 if vlo > target else 4.0)):.4g}")
                    print(f"{key} {kind}: μ hedef {target:g} -> s = 1, POP tepe çarpanı = {c[f'popv_{kind}']}"
                          + ("" if xv is not None else f"  (erişilemedi: {vlo:.0f}..{vhi:.0f})"))
                    continue
                print(f"{key} {kind}: hedef {target:g} erişilemedi (s: {flo:.0f}..{fhi:.0f})")
        lat = ft.Lattice(m)
        if lat.ok and not lat.amorph and m["category"] != matdb.MET:
            target = float(m["kth"])

            def kap(g):
                m2 = copy.deepcopy(m)
                m2["ft"]["lat"]["gamma"] = g
                return ft.Lattice(m2).kappa(T0)
            x, flo, fhi = solve_log(kap, target, 0.05, 20.0)
            if x is not None:
                c["gamma"] = float(f"{x:.4g}")
                print(f"{key}: κ hedef {target:g} W/cmK -> γ = {x:.4g}")
            else:
                print(f"{key}: κ hedef {target:g} erişilemedi ({flo:.3g}..{fhi:.3g})")
        if c:
            cal[key] = c
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(cal, f, indent=1, ensure_ascii=False)
    print("yazıldı:", OUT)


if __name__ == "__main__":
    main()
