"""Malzeme veritabanı (300 K, yaklaşık literatür değerleri).

Birimler: eps (bağıl), Eg/chi/wf (eV), Nc/Nv (cm^-3), mobilite (cm^2/Vs),
tau (s), Brad (cm^3/s), Cn/Cp (cm^6/s), kth (W/cm/K), rho (g/cm^3), cp (J/g/K).
Optik: 'nk' tablosu (nm, n, k) veya parametrik model (n_r, alpha0 [cm^-1 eV^-1/2]).
"""
import copy
import json
import math
import os

import numpy as np
_trapz = getattr(np, "trapezoid", None) or np.trapz  # numpy 2.x uyumu

HC_EVNM = 1239.841984  # eV*nm
SEMI, INS, MET, AIR = "semiconductor", "insulator", "metal", "air"

MATERIALS = {}


def _add(key, **kw):
    kw["key"] = key
    MATERIALS[key] = kw


# ----------------------------------------------------------------- yarıiletkenler
_add("Si", label="Silisyum (Si)", category=SEMI, color="#8c9bb0",
     eps=11.7, Eg=1.12, chi=4.05, Nc=3.2e19, Nv=1.8e19,
     mun=1414.0, mup=470.5,
     mob=dict(n=[68.5, 1414.0, 9.2e16, 0.711], p=[44.9, 470.5, 2.23e17, 0.719]),
     tau_n=1e-5, tau_p=1e-5, Brad=4.7e-15, Cn=2.8e-31, Cp=9.9e-32,
     kth=1.48, rho=2.329, cp=0.705,
     nk=[(300, 5.00, 4.17), (350, 5.44, 2.90), (400, 5.57, 0.387), (450, 4.67, 0.0913),
         (500, 4.30, 0.0442), (550, 4.08, 0.0280), (600, 3.94, 0.0198), (650, 3.85, 0.0145),
         (700, 3.78, 0.0106), (750, 3.73, 0.0078), (800, 3.69, 0.0054), (850, 3.66, 0.0036),
         (900, 3.63, 0.0022), (950, 3.60, 0.0012), (1000, 3.57, 5.1e-4), (1050, 3.55, 1.36e-4),
         (1100, 3.54, 3.1e-5), (1150, 3.53, 2.7e-6), (1200, 3.52, 1e-9)])

_add("GaAs", label="Galyum arsenit (GaAs)", category=SEMI, color="#5f8f6e",
     eps=12.9, Eg=1.424, chi=4.07, Nc=4.7e17, Nv=9.0e18,
     mun=8500.0, mup=400.0,
     mob=dict(n=[500.0, 9400.0, 6.0e16, 0.394], p=[20.0, 491.5, 1.48e17, 0.38]),
     tau_n=1e-8, tau_p=1e-8, Brad=2.0e-10, Cn=1e-30, Cp=1e-30,
     kth=0.55, rho=5.32, cp=0.33,
     nk=[(300, 3.60, 1.92), (350, 3.50, 2.06), (400, 4.10, 2.10), (450, 4.72, 0.85),
         (500, 4.40, 0.45), (550, 4.10, 0.32), (600, 3.94, 0.24), (650, 3.85, 0.18),
         (700, 3.78, 0.13), (750, 3.73, 0.10), (800, 3.68, 0.080), (850, 3.65, 0.055),
         (870, 3.63, 0.020), (880, 3.62, 0.002), (900, 3.60, 1e-7), (1000, 3.55, 1e-9),
         (1200, 3.48, 1e-9)])

_add("AlGaAs", label="Al0.3Ga0.7As", category=SEMI, color="#7fae8c",
     eps=12.0, Eg=1.798, chi=3.84, Nc=6.1e17, Nv=1.0e19,
     mun=2000.0, mup=150.0,
     tau_n=5e-9, tau_p=5e-9, Brad=1.5e-10, Cn=1e-30, Cp=1e-30,
     kth=0.11, rho=4.86, cp=0.38,
     n_r=3.40, alpha0=6.0e4)

_add("InP", label="İndiyum fosfit (InP)", category=SEMI, color="#a0785a",
     eps=12.5, Eg=1.344, chi=4.38, Nc=5.7e17, Nv=1.1e19,
     mun=5200.0, mup=170.0,
     mob=dict(n=[400.0, 5200.0, 3.0e17, 0.47], p=[10.0, 170.0, 4.87e17, 0.62]),
     tau_n=1e-8, tau_p=1e-8, Brad=1.2e-10, Cn=9e-31, Cp=9e-31,
     kth=0.68, rho=4.81, cp=0.31,
     n_r=3.45, alpha0=5.5e4)

_add("InGaAs", label="In0.53Ga0.47As", category=SEMI, color="#b0905a",
     eps=13.9, Eg=0.75, chi=4.51, Nc=2.1e17, Nv=7.7e18,
     mun=12000.0, mup=300.0,
     tau_n=1e-7, tau_p=1e-7, Brad=1.0e-10, Cn=7e-29, Cp=7e-29,
     kth=0.05, rho=5.50, cp=0.30,
     n_r=3.60, alpha0=3.2e4)

_add("GaN", label="Galyum nitrür (GaN)", category=SEMI, color="#6a7fc0",
     eps=8.9, Eg=3.39, chi=4.10, Nc=2.2e18, Nv=4.6e19,
     mun=1000.0, mup=30.0,
     mob=dict(n=[80.0, 1000.0, 1.0e17, 0.7], p=[30.0, 30.0, 1.0e17, 1.0]),
     tau_n=1e-9, tau_p=1e-9, Brad=2.4e-11, Cn=1e-31, Cp=1e-31,
     kth=1.30, rho=6.15, cp=0.49,
     n_r=2.40, alpha0=2.0e5)

_add("Ge", label="Germanyum (Ge)", category=SEMI, color="#9a8fb5",
     eps=16.0, Eg=0.66, chi=4.00, Nc=1.04e19, Nv=6.0e18,
     mun=3900.0, mup=1900.0,
     tau_n=1e-6, tau_p=1e-6, Brad=6.4e-14, Cn=1e-30, Cp=1e-30,
     kth=0.60, rho=5.33, cp=0.32,
     n_r=4.20, alpha0=3.0e4, Eg_opt=0.80)

_add("CdTe", label="Kadmiyum tellür (CdTe)", category=SEMI, color="#b56f7d",
     eps=10.2, Eg=1.50, chi=4.28, Nc=7.8e17, Nv=1.8e19,
     mun=1100.0, mup=100.0,
     tau_n=1e-9, tau_p=1e-9, Brad=1.0e-10, Cn=1e-30, Cp=1e-30,
     kth=0.06, rho=5.85, cp=0.21,
     n_r=2.90, alpha0=6.5e4)

_add("MAPbI3", label="Perovskit (MAPbI3)", category=SEMI, color="#c0a050",
     eps=25.0, Eg=1.55, chi=3.90, Nc=2.2e18, Nv=2.2e18,
     mun=2.0, mup=2.0,
     tau_n=1e-7, tau_p=1e-7, Brad=1.0e-10, Cn=1e-29, Cp=1e-29,
     kth=0.005, rho=4.10, cp=0.30,
     n_r=2.50, alpha0=5.5e4)

# ----------------------------------------------------------------- yalıtkanlar
_add("SiO2", label="Silisyum dioksit (SiO2)", category=INS, color="#d9e6f2",
     eps=3.9, kth=0.014, rho=2.20, cp=0.74, n_r=1.46)
_add("Si3N4", label="Silisyum nitrür (Si3N4)", category=INS, color="#c9d6a0",
     eps=7.5, kth=0.030, rho=3.10, cp=0.70, n_r=2.00)
_add("Al2O3", label="Alümina (Al2O3)", category=INS, color="#e8d8c8",
     eps=9.3, kth=0.30, rho=3.95, cp=0.88, n_r=1.77)
_add("Glass", label="Cam", category=INS, color="#bfe3e8",
     eps=4.6, kth=0.011, rho=2.50, cp=0.84, n_r=1.50)
_add("PMMA", label="Polimer (PMMA)", category=INS, color="#e3d1ef",
     eps=3.0, kth=0.0019, rho=1.18, cp=1.42, n_r=1.49)

# ----------------------------------------------------------------- metaller (elektrot)
_add("Al", label="Alüminyum (Al)", category=MET, color="#c8c8c8",
     wf=4.28, kth=2.37, rho=2.70, cp=0.90,
     nk=[(300, 0.28, 3.60), (400, 0.49, 4.86), (500, 0.77, 6.08), (600, 1.20, 7.26),
         (700, 1.83, 8.31), (800, 2.80, 8.45), (900, 2.06, 8.30), (1000, 1.35, 9.58),
         (1200, 1.20, 11.5)])
_add("Au", label="Altın (Au)", category=MET, color="#e0b84a",
     wf=5.10, kth=3.17, rho=19.3, cp=0.129,
     nk=[(300, 1.53, 1.89), (400, 1.47, 1.95), (500, 0.97, 1.87), (550, 0.43, 2.45),
         (600, 0.25, 2.98), (700, 0.16, 3.95), (800, 0.15, 4.90), (1000, 0.22, 6.35),
         (1200, 0.28, 7.60)])
_add("Ag", label="Gümüş (Ag)", category=MET, color="#dcdcea",
     wf=4.26, kth=4.29, rho=10.5, cp=0.235,
     nk=[(300, 1.34, 0.96), (350, 0.30, 1.30), (400, 0.05, 2.10), (500, 0.05, 3.10),
         (600, 0.06, 4.00), (700, 0.04, 4.80), (800, 0.03, 5.24), (1000, 0.04, 6.99),
         (1200, 0.04, 8.40)])
_add("Cu", label="Bakır (Cu)", category=MET, color="#c87a4a",
     wf=4.65, kth=4.00, rho=8.96, cp=0.385,
     nk=[(300, 1.38, 1.69), (400, 1.17, 2.40), (500, 1.12, 2.60), (600, 0.25, 3.40),
         (700, 0.21, 4.20), (800, 0.26, 5.00), (1000, 0.30, 6.50), (1200, 0.35, 7.8)])
_add("Ti", label="Titanyum (Ti)", category=MET, color="#9aa0a6",
     wf=4.33, kth=0.22, rho=4.50, cp=0.52,
     nk=[(300, 1.60, 2.40), (400, 2.00, 2.90), (600, 2.50, 3.40), (800, 3.00, 3.90),
         (1200, 3.60, 4.60)])
_add("ITO", label="İndiyum kalay oksit (ITO)", category=MET, color="#9fd3c7",
     wf=4.70, kth=0.11, rho=7.10, cp=0.34,
     nk=[(300, 2.20, 0.10), (400, 2.00, 0.010), (600, 1.88, 0.006), (800, 1.76, 0.010),
         (1000, 1.62, 0.030), (1200, 1.48, 0.060)])

# ----------------------------------------------------------------- hava
_add("Air", label="Hava / boşluk", category=AIR, color="#ffffff",
     eps=1.0, kth=2.6e-4, rho=1.2e-3, cp=1.0, n_r=1.0)


# ----------------------------------------------------------------- mikroskobik (k-uzayı) veri
# Alan teorisi motoru (fieldtheory.py) bu verilerden μ(T,N), S(T,N), κ(T,N), Nc,v(T), Eg(T), BGN
# ve c_p(T) hesaplar. Birimler: kütleler m0, enerjiler eV, D (optik/vadiler-arası DP) eV/cm,
# Ξ (akustik DP) eV, nat atom/cm³, M amu, ses hızları cm/s, L (sınır) cm, Wd eV²·cm³, a Å.
# 'from'/'to': vadi/bant indeksleri (-1: tüm bantlar). Z: son durum vadi sayısı.
def _iv(E, D, Z, fr, to):
    return {"E": E, "D": D, "Z": Z, "from": fr, "to": to}


def _iv3(E, D, pairs):
    return [_iv(E, D, Z, a, b) for a, b, Z in pairs]


FT = {
    "Si": dict(
        n=dict(bands=[dict(name="X", deg=6, ml=0.916, mt=0.191, alpha=0.5)], Xi=9.0,
               modes=[_iv(0.012, 0.5e8, 1, 0, 0), _iv(0.0185, 0.8e8, 1, 0, 0), _iv(0.062, 11e8, 1, 0, 0),
                      _iv(0.019, 0.3e8, 4, 0, 0), _iv(0.0474, 2e8, 4, 0, 0), _iv(0.059, 2e8, 4, 0, 0)]),
        p=dict(bands=[dict(name="hh", m=0.74), dict(name="lh", m=0.153), dict(name="so", m=0.234, dE=0.044)],
               Xi=5.0, interband=True, modes=[_iv(0.063, 6e8, 1, -1, -1)]),
        lat=dict(nat=5.0e22, M=28.09, thetaD=645, vl=8.43e5, vt=5.84e5, gamma=0.56, Gm=2e-4, Gdop=0.2, L=0.1),
        diel=dict(eps_inf=11.7, hwLO=0.0), ahc=dict(aB=0.070, thB=420)),
    "GaAs": dict(
        n=dict(bands=[dict(name="Γ", m=0.067, alpha=0.64),
                      dict(name="L", dE=0.29, deg=4, ml=1.9, mt=0.075, alpha=0.46),
                      dict(name="X", dE=0.48, deg=3, ml=1.3, mt=0.23, alpha=0.2)], Xi=7.0,
               modes=_iv3(0.0278, 1e9, [(0, 1, 4), (1, 0, 1), (1, 1, 3)])
               + _iv3(0.0299, 1e9, [(0, 2, 3), (2, 0, 1)]) + _iv3(0.0293, 5e8, [(1, 2, 3), (2, 1, 4)])
               + [_iv(0.0299, 7e8, 2, 2, 2), _iv(0.0343, 3e8, 1, 1, 1)]),
        p=dict(bands=[dict(name="hh", m=0.46), dict(name="lh", m=0.082), dict(name="so", m=0.15, dE=0.34)],
               Xi=3.5, interband=True, modes=[_iv(0.036, 4e8, 1, -1, -1)]),
        lat=dict(nat=4.42e22, M=72.3, thetaD=360, vl=5.24e5, vt=3.35e5, gamma=0.75, Gm=1.2e-4, Gdop=0.2, L=0.1),
        diel=dict(eps_inf=10.92, hwLO=0.036), ahc=dict(aB=0.059, thB=240)),
    "AlGaAs": dict(
        n=dict(bands=[dict(name="Γ", m=0.085, alpha=0.5),
                      dict(name="L", dE=0.13, deg=4, ml=1.9, mt=0.09, alpha=0.4),
                      dict(name="X", dE=0.20, deg=3, ml=1.2, mt=0.22, alpha=0.2)], Xi=7.5,
               modes=_iv3(0.03, 1e9, [(0, 1, 4), (1, 0, 1), (1, 1, 3), (0, 2, 3), (2, 0, 1), (1, 2, 3),
                                       (2, 1, 4), (2, 2, 2)])),
        p=dict(bands=[dict(name="hh", m=0.57), dict(name="lh", m=0.1), dict(name="so", m=0.17, dE=0.32)],
               Xi=3.8, interband=True, modes=[_iv(0.037, 4e8, 1, -1, -1)]),
        lat=dict(nat=4.42e22, M=65.9, thetaD=370, vl=5.5e5, vt=3.5e5, gamma=0.75, Gm=0.02, Gdop=0.2, L=0.1),
        diel=dict(eps_inf=10.06, hwLO=0.0375), alloy=dict(x=0.3, U=0.5, a=5.655), ahc=dict(aB=0.06, thB=240)),
    "InP": dict(
        n=dict(bands=[dict(name="Γ", m=0.08, alpha=0.63),
                      dict(name="L", dE=0.59, deg=4, ml=1.2, mt=0.12, alpha=0.3),
                      dict(name="X", dE=0.85, deg=3, ml=1.3, mt=0.25, alpha=0.2)], Xi=8.3,
               modes=_iv3(0.029, 1e9, [(0, 1, 4), (1, 0, 1), (1, 1, 3), (0, 2, 3), (2, 0, 1)])
               + [_iv(0.03, 7e8, 2, 2, 2)]),
        p=dict(bands=[dict(name="hh", m=0.55), dict(name="lh", m=0.089), dict(name="so", m=0.17, dE=0.108)],
               Xi=5.0, interband=True, modes=[_iv(0.043, 6e8, 1, -1, -1)]),
        lat=dict(nat=3.96e22, M=72.9, thetaD=425, vl=5.13e5, vt=3.0e5, gamma=0.75, Gm=1e-4, Gdop=0.2, L=0.1),
        diel=dict(eps_inf=9.61, hwLO=0.0427), ahc=dict(aB=0.070, thB=330)),
    "InGaAs": dict(
        n=dict(bands=[dict(name="Γ", m=0.041, alpha=1.2),
                      dict(name="L", dE=0.55, deg=4, ml=1.5, mt=0.07, alpha=0.4),
                      dict(name="X", dE=0.75, deg=3, ml=1.2, mt=0.25, alpha=0.2)], Xi=7.0,
               modes=_iv3(0.03, 1e9, [(0, 1, 4), (1, 0, 1), (1, 1, 3), (0, 2, 3), (2, 0, 1)])),
        p=dict(bands=[dict(name="hh", m=0.444), dict(name="lh", m=0.052), dict(name="so", m=0.15, dE=0.36)],
               Xi=4.0, interband=True, modes=[_iv(0.034, 4e8, 1, -1, -1)]),
        lat=dict(nat=3.96e22, M=84.0, thetaD=300, vl=4.76e5, vt=2.9e5, gamma=0.75, Gm=0.03, Gdop=0.2, L=0.1),
        diel=dict(eps_inf=11.6, hwLO=0.034), alloy=dict(x=0.53, U=0.6, a=5.869), ahc=dict(aB=0.055, thB=240)),
    "GaN": dict(
        n=dict(bands=[dict(name="Γ", m=0.2, alpha=0.19), dict(name="U", dE=1.9, deg=6, m=0.5)], Xi=8.3,
               modes=_iv3(0.065, 1e9, [(0, 1, 6), (1, 0, 1)])),
        p=dict(bands=[dict(name="hh", m=1.3), dict(name="lh", m=0.3), dict(name="ch", m=0.6, dE=0.02)],
               Xi=8.0, interband=True, modes=[_iv(0.0912, 5e8, 1, -1, -1)]),
        lat=dict(nat=8.76e22, M=41.9, thetaD=600, vl=8.0e5, vt=4.1e5, gamma=0.75, Gm=3e-4, Gdop=0.2, L=0.1),
        diel=dict(eps_inf=5.35, hwLO=0.0912), ahc=dict(aB=0.13, thB=460)),
    "Ge": dict(
        n=dict(bands=[dict(name="L", deg=4, ml=1.59, mt=0.0815, alpha=0.3),
                      dict(name="Γ", dE=0.14, m=0.037, alpha=0.65),
                      dict(name="X", dE=0.19, deg=3, ml=1.35, mt=0.29, alpha=0.2)], Xi=11.0,
               modes=[_iv(0.0275, 3e8, 3, 0, 0), _iv(0.037, 5.5e8, 1, 0, 0), _iv(0.0276, 2e8, 1, 0, 1),
                      _iv(0.0276, 2e8, 4, 1, 0), _iv(0.0276, 4.06e8, 3, 0, 2), _iv(0.0276, 4.06e8, 4, 2, 0),
                      _iv(0.0372, 9.46e8, 2, 2, 2), _iv(0.0276, 1e9, 3, 1, 2), _iv(0.0276, 1e9, 1, 2, 1)]),
        p=dict(bands=[dict(name="hh", m=0.37), dict(name="lh", m=0.043), dict(name="so", m=0.084, dE=0.29)],
               Xi=4.6, interband=True, modes=[_iv(0.037, 6e8, 1, -1, -1)]),
        lat=dict(nat=4.42e22, M=72.6, thetaD=374, vl=4.9e5, vt=3.3e5, gamma=0.75, Gm=5.9e-4, Gdop=0.2, L=0.1),
        diel=dict(eps_inf=16.0, hwLO=0.0), ahc=dict(aB=0.057, thB=265)),
    "CdTe": dict(
        n=dict(bands=[dict(name="Γ", m=0.09, alpha=0.5)], Xi=4.0, modes=[]),
        p=dict(bands=[dict(name="hh", m=0.77), dict(name="lh", m=0.12), dict(name="so", m=0.3, dE=0.93)],
               Xi=4.0, interband=True, modes=[]),
        lat=dict(nat=2.94e22, M=120.0, thetaD=200, vl=3.4e5, vt=1.8e5, gamma=0.75, Gm=2e-4, Gdop=0.2, L=0.1),
        diel=dict(eps_inf=7.1, hwLO=0.021), ahc=dict(aB=0.04, thB=200)),
    "MAPbI3": dict(
        n=dict(bands=[dict(name="R", m=0.2)], Xi=2.0, modes=[], gb=dict(L=0.3, phiB=0.2)),
        p=dict(bands=[dict(name="R", m=0.2)], Xi=2.0, modes=[], gb=dict(L=0.3, phiB=0.2)),
        lat=dict(nat=4.8e22, M=17.0, thetaD=120, vl=2.3e5, vt=1.2e5, gamma=1.0, Gm=0.0, amorph=True),
        diel=dict(eps_inf=6.5, hwLO=0.0165), ahc=dict(aB=-0.03, thB=150)),
    # yalıtkanlar (yalnızca örgü)
    "SiO2": dict(lat=dict(nat=6.6e22, M=20.0, thetaD=492, vl=5.9e5, vt=3.75e5, amorph=True)),
    "Si3N4": dict(lat=dict(nat=9.3e22, M=20.0, thetaD=900, vl=1.0e6, vt=6.0e5, amorph=True)),
    "Al2O3": dict(lat=dict(nat=1.17e23, M=20.4, thetaD=1047, vl=1.1e6, vt=6.4e5, gamma=1.0, Gm=1e-5, L=0.1)),
    "Glass": dict(lat=dict(nat=7.0e22, M=20.0, thetaD=400, vl=5.8e5, vt=3.4e5, amorph=True)),
    "PMMA": dict(lat=dict(nat=1.07e23, M=6.7, thetaD=300, vl=2.8e5, vt=1.4e5, amorph=True)),
    # metaller: Bloch–Grüneisen + Wiedemann–Franz (rr: artık direnç oranı, fph: fonon payı)
    "Al": dict(lat=dict(thetaD=428), metal=dict(thetaD=428, rr=0.02, fph=0.02)),
    "Au": dict(lat=dict(thetaD=165), metal=dict(thetaD=165, rr=0.02, fph=0.01)),
    "Ag": dict(lat=dict(thetaD=225), metal=dict(thetaD=225, rr=0.01, fph=0.01)),
    "Cu": dict(lat=dict(thetaD=343), metal=dict(thetaD=343, rr=0.01, fph=0.01)),
    "Ti": dict(lat=dict(thetaD=420), metal=dict(thetaD=420, rr=0.1, fph=0.2)),
    "ITO": dict(lat=dict(thetaD=420), metal=dict(thetaD=420, rr=0.8, fph=0.65)),
}
for _k, _v in FT.items():
    MATERIALS[_k]["ft"] = _v
# kalibrasyon öncesi ham mikroskobik veri (tools/calibrate_ft.py her zaman bundan başlar)
FT_RAW = json.loads(json.dumps(FT))


def _apply_calibration():
    """tools/calibrate_ft.py çıktısı: 300 K mobilite/ısıl iletkenlik kalibrasyonu."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ft_calibration.json")
    try:
        with open(path, encoding="utf-8") as f:
            cal = json.load(f)
    except (OSError, ValueError):
        return
    for key, c in cal.items():
        ftd = MATERIALS.get(key, {}).get("ft")
        if not ftd:
            continue
        for kind in ("n", "p"):
            if kind not in ftd:
                continue
            if f"popv_{kind}" in c:
                ftd[kind]["popv"] = c[f"popv_{kind}"]
            if f"phiB_{kind}" in c and "gb" in ftd[kind]:
                ftd[kind]["gb"]["phiB"] = c[f"phiB_{kind}"]
            s = c.get(f"s_{kind}")
            if s:
                ftd[kind]["Xi"] = float(f"{ftd[kind].get('Xi', 0.0) * s:.4g}")
                for md in ftd[kind].get("modes", []):
                    md["D"] = float(f"{md['D'] * s:.4g}")
            if f"Wd_{kind}" in c:
                ftd[kind]["Wd"] = c[f"Wd_{kind}"]
        if "gamma" in c and "lat" in ftd:
            ftd["lat"]["gamma"] = c["gamma"]


_apply_calibration()


# Kullanıcı arayüzünde düzenlenebilir parametreler: (anahtar, etiket, birim)
EDITABLE = {
    SEMI: [("eps", "εr", ""), ("Eg", "Eg", "eV"), ("chi", "χ", "eV"), ("Nc", "Nc", "cm⁻³"),
           ("Nv", "Nv", "cm⁻³"), ("mun", "μn", "cm²/Vs"), ("mup", "μp", "cm²/Vs"),
           ("tau_n", "τn", "s"), ("tau_p", "τp", "s"), ("Brad", "B (ışınımsal)", "cm³/s"),
           ("Cn", "Cn (Auger)", "cm⁶/s"), ("Cp", "Cp (Auger)", "cm⁶/s"),
           ("kth", "k (ısıl)", "W/cm·K"), ("rho", "ρ", "g/cm³"), ("cp", "cp", "J/g·K")],
    INS: [("eps", "εr", ""), ("n_r", "n (optik)", ""), ("kth", "k (ısıl)", "W/cm·K"),
          ("rho", "ρ", "g/cm³"), ("cp", "cp", "J/g·K")],
    MET: [("wf", "İş fonksiyonu Φm", "eV"), ("kth", "k (ısıl)", "W/cm·K"),
          ("rho", "ρ", "g/cm³"), ("cp", "cp", "J/g·K")],
    AIR: [],
}


# Mikroskobik (alan teorisi) parametreleri: yaprak anahtar -> (etiket, birim)
FT_LEAF = {
    "m": ("Etkin kütle m*", "m₀"), "ml": ("Boyuna kütle m_l", "m₀"), "mt": ("Enine kütle m_t", "m₀"),
    "alpha": ("Kane parabolik olmama α", "1/eV"), "dE": ("Vadi/bant ofseti ΔE", "eV"),
    "Xi": ("Akustik deformasyon potansiyeli Ξ", "eV"), "Wd": ("Kısa menzilli düzensizlik W_d", "eV²·cm³"),
    "popv": ("Fröhlich tepe (vertex) çarpanı", ""),
    "nat": ("Atom yoğunluğu", "cm⁻³"), "M": ("Ortalama atom kütlesi", "amu"),
    "thetaD": ("Debye sıcaklığı Θ_D", "K"), "vl": ("Boyuna ses hızı v_L", "cm/s"),
    "vt": ("Enine ses hızı v_T", "cm/s"), "gamma": ("Grüneisen parametresi γ (Umklapp)", ""),
    "Gm": ("İzotop/kütle düzensizliği Γ_m", ""), "Gdop": ("Katkı nokta-kusuru katsayısı", ""),
    "L": ("Sınır saçılma uzunluğu", "cm"),
    "eps_inf": ("Yüksek frekans dielektrik sabiti ε∞", ""), "hwLO": ("LO fonon enerjisi ħω_LO", "eV"),
    "aB": ("Elektron-fonon Eg yeniden normalleşmesi a_B", "eV"), "thB": ("Bose sıcaklığı Θ_B", "K"),
    "x": ("Alaşım oranı x", ""), "U": ("Alaşım saçılma potansiyeli U", "eV"), "a": ("Örgü sabiti a", "Å"),
    "rr": ("Artık direnç oranı ρ₀/ρ₃₀₀", ""), "fph": ("Fonon ısıl iletim payı", ""),
    "phiB": ("Tane sınırı engeli Φ_B", "eV"),
}
FT_GROUP = {"n": "Elektronlar (iletim bandı)", "p": "Boşluklar (valans bandı)", "lat": "Örgü (fononlar)",
            "diel": "Dielektrik / Fröhlich", "ahc": "Eg(T): Allen–Heine–Cardona", "alloy": "Alaşım düzensizliği",
            "metal": "Metal (Bloch–Grüneisen + Wiedemann–Franz)"}


def ft_params(ftd):
    """Mikroskobik veriyi düzenleyici için düz listeye çevirir: [{path, group, sub, label, unit, value}]."""
    out = []
    if not ftd:
        return out
    for top, grp in FT_GROUP.items():
        d = ftd.get(top)
        if not isinstance(d, dict):
            continue
        for k, v in d.items():
            if k == "bands":
                for i, b in enumerate(v):
                    for bk, bv in b.items():
                        if bk in FT_LEAF and isinstance(bv, (int, float)) and not isinstance(bv, bool):
                            lab, unit = FT_LEAF[bk]
                            out.append({"path": f"{top}.bands.{i}.{bk}", "group": grp,
                                        "sub": f"Bant/vadi {b.get('name', i)} (×{b.get('deg', 1)})",
                                        "label": lab, "unit": unit, "value": bv})
            elif k == "modes":
                for i, md in enumerate(v):
                    fr, to = md.get("from", -1), md.get("to", -1)
                    tr = "tüm bantlar" if fr < 0 else f"vadi {fr}→{to}, Z={md.get('Z', 1)}"
                    out.append({"path": f"{top}.modes.{i}.E", "group": grp, "sub": f"Optik/vadiler-arası mod {i + 1} ({tr})",
                                "label": "Fonon enerjisi ħω", "unit": "eV", "value": md["E"]})
                    out.append({"path": f"{top}.modes.{i}.D", "group": grp, "sub": f"Optik/vadiler-arası mod {i + 1} ({tr})",
                                "label": "Deformasyon potansiyeli D_tK", "unit": "eV/cm", "value": md["D"]})
            elif k == "gb" and isinstance(v, dict):
                for gk, gv in v.items():
                    lab, unit = {"L": ("Tane boyu L", "µm"), "phiB": FT_LEAF["phiB"]}.get(gk, (gk, ""))
                    out.append({"path": f"{top}.gb.{gk}", "group": grp, "sub": "Tane sınırı (Seto)",
                                "label": lab, "unit": unit, "value": gv})
            elif k in FT_LEAF and isinstance(v, (int, float)) and not isinstance(v, bool):
                lab, unit = FT_LEAF[k]
                out.append({"path": f"{top}.{k}", "group": grp, "sub": "", "label": lab, "unit": unit, "value": v})
    return out


def _set_path(d, path, value):
    parts = path.split(".")
    cur = d
    for p in parts[:-1]:
        cur = cur[int(p)] if isinstance(cur, list) else cur[p]
    last = parts[-1]
    if isinstance(cur, list):
        cur[int(last)] = value
    else:
        cur[last] = value


def resolve(overrides=None):
    """Kullanıcı geçersiz kılmalarını uygulanmış malzeme sözlüğü döndürür.
    Makroskobik anahtarlar doğrudan, mikroskobik (k-uzayı) veriler 'ft' altında yol->değer
    sözlüğüyle verilir (ör. {"ft": {"n.bands.0.ml": 0.9}}). '_ov' geçersiz kılınan makroskobik
    anahtarları tutar (300 K sabitleme kuralı için)."""
    mats = copy.deepcopy(MATERIALS)
    for m in mats.values():
        m["_ov"] = []
        m["_ftov"] = []
    for key, ov in (overrides or {}).items():
        if key not in mats or not isinstance(ov, dict):
            continue
        for p, v in ov.items():
            if p == "ft":
                if isinstance(v, dict) and "ft" in mats[key]:
                    for path, val in v.items():
                        try:
                            _set_path(mats[key]["ft"], path, float(val))
                            mats[key]["_ftov"].append(path)
                        except (TypeError, ValueError, KeyError, IndexError):
                            continue
                continue
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            mats[key][p] = v
            mats[key]["_ov"].append(p)
            # Mobilite elle girildiyse katkıya bağlı modeli kapat
            if p == "mun" and "mob" in mats[key]:
                mats[key]["mob"] = dict(mats[key]["mob"])
                mats[key]["mob"].pop("n", None)
            if p == "mup" and "mob" in mats[key]:
                mats[key]["mob"] = dict(mats[key]["mob"])
                mats[key]["mob"].pop("p", None)
    return mats


def get(mats, key):
    return mats.get(key) or mats["Si"]


def refractive_index(mat, lam_nm):
    """Karmaşık kırılma indisi n + ik (dizi veya skaler dalga boyu, nm)."""
    lam = np.asarray(lam_nm, float)
    if "nk" in mat:
        tab = np.asarray(mat["nk"], float)
        n = np.interp(lam, tab[:, 0], tab[:, 1])
        k = np.exp(np.interp(lam, tab[:, 0], np.log(np.maximum(tab[:, 2], 1e-12))))
        k = np.where(k < 1e-9, 0.0, k)
        return n + 1j * k
    n = float(mat.get("n_r", 1.0))
    if mat["category"] == SEMI and "alpha0" in mat:
        E = HC_EVNM / lam
        Eg = float(mat.get("Eg_opt", mat["Eg"]))
        Eu = 0.015  # Urbach kuyruğu (eV)
        a0 = float(mat["alpha0"])
        dE = E - Eg
        alpha = np.where(dE > Eu / 2, a0 * np.sqrt(np.maximum(dE, 0.0)),
                         a0 * math.sqrt(Eu / 2) * np.exp(np.minimum(dE / Eu - 0.5, 0.0)))
        k = alpha * lam * 1e-7 / (4 * math.pi)
        return n + 1j * k
    return n + 1j * float(mat.get("k_r", 0.0)) + 0 * lam


def absorption_coeff(mat, lam_nm):
    """Soğurma katsayısı alpha (cm^-1)."""
    nc = refractive_index(mat, lam_nm)
    return 4 * math.pi * np.imag(nc) / (np.asarray(lam_nm, float) * 1e-7)


def mobility(mat, N_total, carrier):
    """Caughey-Thomas katkıya bağlı mobilite (cm^2/Vs)."""
    N_total = np.asarray(N_total, float)
    base = float(mat["mun"] if carrier == "n" else mat["mup"])
    mob = (mat.get("mob") or {}).get(carrier)
    if not mob:
        return np.full_like(N_total, base)
    mumin, mumax, nref, alpha = mob
    return mumin + (mumax - mumin) / (1.0 + (np.maximum(N_total, 0.0) / nref) ** alpha)


# ----------------------------------------------------------------- AM1.5G spektrumu
# Kaba ASTM G173 küresel spektrum tablosu (nm, W/m^2/nm) - yaklaşık değerler
AM15G = np.array([
    (280, 0.0), (300, 0.001), (310, 0.05), (320, 0.18), (330, 0.37), (340, 0.42), (350, 0.43),
    (360, 0.47), (370, 0.60), (380, 0.62), (390, 0.66), (400, 1.11), (420, 1.25), (440, 1.35),
    (460, 1.60), (480, 1.58), (500, 1.55), (520, 1.48), (540, 1.53), (560, 1.51), (580, 1.50),
    (600, 1.48), (620, 1.44), (640, 1.43), (660, 1.42), (680, 1.38), (700, 1.28), (720, 1.05),
    (740, 1.26), (760, 0.60), (780, 1.20), (800, 1.13), (820, 0.98), (840, 1.03), (860, 1.00),
    (880, 0.92), (900, 0.75), (920, 0.55), (940, 0.25), (960, 0.50), (980, 0.70), (1000, 0.75),
    (1020, 0.72), (1040, 0.70), (1060, 0.67), (1080, 0.62), (1100, 0.42), (1120, 0.12),
    (1140, 0.15), (1160, 0.30), (1180, 0.38), (1200, 0.42)], float)


def am15_bins(lmin, lmax, nbins):
    """AM1.5G spektrumunu nbins aralığa böler: (merkez dalga boyları nm, güç W/cm^2)."""
    lmin = max(float(lmin), 280.0)
    lmax = min(float(lmax), 1200.0)
    nbins = max(int(nbins), 1)
    edges = np.linspace(lmin, lmax, nbins + 1)
    centers = 0.5 * (edges[1:] + edges[:-1])
    powers = np.zeros(nbins)
    for i in range(nbins):
        xs = np.linspace(edges[i], edges[i + 1], 64)
        ys = np.interp(xs, AM15G[:, 0], AM15G[:, 1])
        powers[i] = _trapz(ys, xs) * 1e-4  # W/m^2 -> W/cm^2
    return centers, powers


def public_list(mats=None):
    """Arayüze gönderilecek malzeme listesi."""
    mats = mats or MATERIALS
    out = []
    for key, m in mats.items():
        item = {"key": key, "label": m["label"], "category": m["category"], "color": m["color"],
                "params": {}}
        for p, lab, unit in EDITABLE[m["category"]]:
            if p in m:
                item["params"][p] = {"label": lab, "unit": unit, "value": m[p]}
        if m["category"] == SEMI:
            Vt = 0.025852
            ni = math.sqrt(m["Nc"] * m["Nv"]) * math.exp(-m["Eg"] / (2 * Vt))
            item["ni"] = ni
        if "ft" in m:
            item["ft"] = ft_params(m["ft"])
        out.append(item)
    return out
