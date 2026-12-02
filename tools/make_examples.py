"""Örnek projeleri (web/examples/*.json) üretir:  python tools/make_examples.py"""
import json, os, copy

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "web", "examples")
os.makedirs(OUT, exist_ok=True)


def rect(x0, y0, x1, y1):
    return [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]


_id = [0]


def nid(p):
    _id[0] += 1
    return f"{p}{_id[0]}"


def R(name, pts, mat, doping=None, heat=0, mesh=None):
    return {"id": nid("r"), "name": name, "shape": "rect", "points": pts, "material": mat,
            "doping": doping or [], "meshSize": mesh, "heat": heat}


def E(name, pts, mat, ename, V, contact="ohmic"):
    r = R(name, pts, mat)
    r["electrode"] = {"name": ename, "voltage": V, "contact": contact}
    return r


def U(t, N):
    return {"type": t, "profile": "uniform", "N": N}


def CUT(name, a, b):
    return {"id": nid("c"), "name": name, "points": [a, b]}


def settings():
    return {
        "T": 300,
        "mesh": {"maxSize": 0.25, "minAngle": 28, "dopingRefine": True, "refineLevels": 4,
                 "minSize": 0.002, "maxNodes": 60000},
        "optics": {"enabled": False, "model": "beer", "spectrum": "mono", "wavelength": 600,
                   "intensity": 0.1, "suns": 1, "lambdaMin": 300, "lambdaMax": 1100, "nLambda": 12,
                   "angle": 0, "beam": "plane", "beamCenter": 5, "beamWidth": 2, "ppw": 10,
                   "sides": "symmetric", "maxNodes": 250000},
        "electrical": {"enabled": True, "models": {"srh": True, "rad": True, "auger": True, "mobility": True},
                       "sweep": {"enabled": False, "electrode": "", "start": 0, "stop": 1, "step": 0.05},
                       "darkIV": True},
        "thermal": {"enabled": False, "mode": "steady", "time": 1e-4, "steps": 50,
                    "includeElectrical": True, "includeOptical": True,
                    "sides": {"top": {"kind": "convection", "h": 10, "Tinf": 300, "T": 300, "q": 0},
                              "bottom": {"kind": "temperature", "T": 300, "h": 10, "Tinf": 300, "q": 0},
                              "left": {"kind": "adiabatic", "T": 300, "h": 10, "Tinf": 300, "q": 0},
                              "right": {"kind": "adiabatic", "T": 300, "h": 10, "Tinf": 300, "q": 0}}},
        "physics": {"model": "field", "bgn": True, "thermoelectric": True, "opticalShift": True},
        "coupling": {"enabled": True, "maxIter": 12, "tol": 0.01, "relax": 0.8, "sweep": "self",
                     "compareIso": False},
    }


def project(name, domain, regions, cuts=None, bcs=None, **over):
    s = settings()
    for k, v in over.items():
        s[k].update(v) if isinstance(v, dict) else s.__setitem__(k, v)
    return {"version": 1, "name": name, "domain": dict(zip(["x0", "y0", "x1", "y1"], domain)),
            "regions": regions, "bcs": bcs or [], "cuts": cuts or [], "settings": s,
            "materialOverrides": {}}


ex = []

# 1) Si güneş hücresi
p = project("Si p-n güneş hücresi (AM1.5, Beer-Lambert)", [0, -0.6, 10, 20.4], [
    R("p-tipi taban", rect(0, 0, 10, 20), "Si", [U("acceptor", 1e16)]),
    R("n+ emitör", rect(0, 0, 10, 0.6), "Si",
      [{"type": "donor", "profile": "gaussian", "N": 1e19, "depth": 0, "sigma": 0.12, "side": "top"},
       U("acceptor", 1e16)]),
    R("p+ arka yüzey alanı", rect(0, 19.5, 10, 20), "Si",
      [{"type": "acceptor", "profile": "erfc", "N": 5e18, "L": 0.15, "side": "bottom"}, U("acceptor", 1e16)]),
    R("SiN yansıma önleyici", rect(1, -0.075, 10, 0), "Si3N4"),
    E("Ön parmak kontak", rect(0, -0.4, 1, 0), "Al", "katot", 0),
    E("Arka kontak", rect(0, 20, 10, 20.3), "Al", "anot", 0),
], cuts=[CUT("Düşey kesit", [5, -0.6], [5, 20.3])],
    mesh={"maxSize": 0.8, "refineLevels": 3, "minSize": 0.02},
    optics={"enabled": True, "model": "beer", "spectrum": "am15", "nLambda": 16, "wavelength": 600},
    electrical={"sweep": {"enabled": True, "electrode": "anot", "start": 0, "stop": 0.66, "step": 0.03}},
    thermal={"enabled": True})
ex.append(("si_gunes_hucresi.json", p))

# 2) GaAs p-i-n fotodiyot, Helmholtz
p = project("GaAs p-i-n fotodiyot (Helmholtz, 650 nm)", [0, -0.5, 2, 2.0], [
    R("Si3N4 kaplama", rect(0, 0, 2, 0.08), "Si3N4"),
    R("p+ GaAs", rect(0, 0.08, 2, 0.28), "GaAs", [U("acceptor", 2e18)]),
    R("i-GaAs (soğurucu)", rect(0, 0.28, 2, 1.08), "GaAs", [U("donor", 1e15)]),
    R("n+ GaAs", rect(0, 1.08, 2, 1.9), "GaAs", [U("donor", 2e18)]),
    E("Anot (üst)", rect(0, -0.1, 0.3, 0.08), "Au", "anot", -1.0),
    E("Katot (alt)", rect(0, 1.9, 2, 2.0), "Au", "katot", 0),
], cuts=[CUT("Düşey kesit", [1.2, -0.5], [1.2, 2.0])],
    mesh={"maxSize": 0.08, "refineLevels": 3},
    optics={"enabled": True, "model": "helmholtz", "spectrum": "mono", "wavelength": 650, "intensity": 0.1},
    electrical={"sweep": {"enabled": True, "electrode": "anot", "start": -2, "stop": 1.0, "step": 0.1}})
ex.append(("gaas_pin_fotodiyot.json", p))

# 3) AlGaAs/GaAs çift heteroyapı LED
p = project("AlGaAs/GaAs çift heteroyapı LED", [0, -0.2, 4, 3.2], [
    R("p-AlGaAs kuşatma", rect(0, 0, 4, 1.0), "AlGaAs", [U("acceptor", 1e18)]),
    R("GaAs aktif katman", rect(0, 1.0, 4, 1.3), "GaAs", [U("acceptor", 1e16)]),
    R("n-AlGaAs kuşatma", rect(0, 1.3, 4, 2.8), "AlGaAs", [U("donor", 1e18)]),
    R("n+ GaAs alt tabaka", rect(0, 2.8, 4, 3.1), "GaAs", [U("donor", 2e18)]),
    E("Anot", rect(1.5, -0.1, 2.5, 0), "Au", "anot", 1.5),
    E("Katot", rect(0, 3.1, 4, 3.2), "Au", "katot", 0),
], cuts=[CUT("Düşey kesit", [2, -0.2], [2, 3.2])],
    mesh={"maxSize": 0.15, "refineLevels": 3},
    electrical={"sweep": {"enabled": True, "electrode": "anot", "start": 0, "stop": 1.6, "step": 0.05}},
    thermal={"enabled": True, "sides": {
        "top": {"kind": "convection", "h": 1000, "Tinf": 300, "T": 300, "q": 0},
        "bottom": {"kind": "temperature", "T": 300, "h": 10, "Tinf": 300, "q": 0},
        "left": {"kind": "adiabatic", "T": 300, "h": 10, "Tinf": 300, "q": 0},
        "right": {"kind": "adiabatic", "T": 300, "h": 10, "Tinf": 300, "q": 0}}})
ex.append(("algaas_led.json", p))

# 4) Si MSM fotodedektör, Gauss ışını, Schottky kontaklar
p = project("Si MSM fotodedektör (Schottky, Gauss ışını)", [0, -0.5, 12, 6], [
    R("n-Si", rect(0, 0, 12, 6), "Si", [U("donor", 1e15)]),
    R("SiO2 pasivasyon", rect(4, -0.1, 8, 0), "SiO2"),
    E("Sol elektrot", rect(1.5, -0.15, 4, 0), "Au", "sol", 0, "schottky"),
    E("Sağ elektrot", rect(8, -0.15, 10.5, 0), "Au", "sağ", 3.0, "schottky"),
], cuts=[CUT("Yatay kesit", [0, 0.3], [12, 0.3])],
    mesh={"maxSize": 0.3, "refineLevels": 3},
    optics={"enabled": True, "model": "beer", "spectrum": "mono", "wavelength": 600, "intensity": 1.0,
            "beam": "gaussian", "beamCenter": 6, "beamWidth": 2},
    electrical={"sweep": {"enabled": True, "electrode": "sağ", "start": 0, "stop": 5, "step": 0.25}})
# Au/n-Si için ölçülen bariyer ~0.8 eV (Fermi sabitlenmesi): etkin iş fonksiyonu 4.85 eV.
# İdeal Schottky-Mott değeri (5.1 eV) kontakları boşluklar için omik yapar ve yapı p-n-p fototransistör gibi davranır.
p["materialOverrides"] = {"Au": {"wf": 4.85}}
ex.append(("si_msm_fotodedektor.json", p))

# 5) Mikro ısıtıcı - geçici ısıl analiz
p = project("Isıl analiz: mikro ısıtıcı (geçici)", [0, -3, 40, 20], [
    R("Si alt tabaka", rect(0, 0, 40, 20), "Si"),
    R("SiO2 yalıtım", rect(0, -2, 40, 0), "SiO2"),
    R("Ti ısıtıcı şerit", rect(15, -2.4, 25, -2), "Ti", heat=2e7),
], cuts=[CUT("Düşey kesit", [20, -3], [20, 20])],
    mesh={"maxSize": 1.0, "refineLevels": 0},
    electrical={"enabled": False},
    thermal={"enabled": True, "mode": "transient", "time": 2e-5, "steps": 80, "sides": {
        "top": {"kind": "convection", "h": 1000, "Tinf": 300, "T": 300, "q": 0},
        "bottom": {"kind": "temperature", "T": 300, "h": 10, "Tinf": 300, "q": 0},
        "left": {"kind": "adiabatic", "T": 300, "h": 10, "Tinf": 300, "q": 0},
        "right": {"kind": "adiabatic", "T": 300, "h": 10, "Tinf": 300, "q": 0}}})
p["regions"][2]["electrode"] = {"name": "ısıtıcı", "voltage": 0, "contact": "ohmic"}
ex.append(("mikro_isitici.json", p))

# 6) Elektro-ısıl k↔r bağlaşımı: SOI n-Si direncinde öz-ısınma
p = project("Elektro-ısıl: SOI n-Si direnç öz-ısınması (k↔r)", [0, -0.5, 30, 9.5], [
    R("Safir taban", rect(0, 1.5, 30, 9.5), "Al2O3"),
    R("Gömülü oksit (BOX)", rect(0, 0.5, 30, 1.5), "SiO2"),
    R("n-Si film", rect(4, 0, 26, 0.5), "Si", [U("donor", 1e17)], mesh=0.12),
    E("Sol kontak", rect(2.5, -0.3, 5.5, 0), "Al", "sol", 0),
    E("Sağ kontak", rect(24.5, -0.3, 27.5, 0), "Al", "sağ", 5.0),
], cuts=[CUT("Film boyunca", [3, 0.25], [27, 0.25])],
    mesh={"maxSize": 0.6, "refineLevels": 2},
    electrical={"sweep": {"enabled": True, "electrode": "sağ", "start": 0, "stop": 6, "step": 0.5}},
    thermal={"enabled": True, "sides": {
        "top": {"kind": "convection", "h": 100, "Tinf": 300, "T": 300, "q": 0},
        "bottom": {"kind": "temperature", "T": 300, "h": 10, "Tinf": 300, "q": 0},
        "left": {"kind": "adiabatic", "T": 300, "h": 10, "Tinf": 300, "q": 0},
        "right": {"kind": "adiabatic", "T": 300, "h": 10, "Tinf": 300, "q": 0}}},
    coupling={"compareIso": True})
ex.append(("soi_direnc_oz_isinma.json", p))

index = []
for fn, p in ex:
    with open(os.path.join(OUT, fn), "w", encoding="utf-8") as f:
        json.dump(p, f, ensure_ascii=False, indent=1)
    index.append({"file": fn, "name": p["name"]})
with open(os.path.join(OUT, "index.json"), "w", encoding="utf-8") as f:
    json.dump(index, f, ensure_ascii=False, indent=1)
print("ok", [i["name"] for i in index])
