"""r-uzayı ↔ k-uzayı arayüzü: malzeme tepki sağlayıcısı.

r-uzayı çözücüleri (sürüklenme-difüzyon, ısı denklemi, optik) malzeme katsayılarını yerel
sıcaklık T(r) ve katkı N(r) ile buradan ister:

  model = 'field' : k-uzayı alan teorisi tabloları (fieldtheory.py)
      μ(T,N), Seebeck/taşınım enerjisi, Nc,v(T), Eg(T)/χ(T) (AHC), BGN (COHSEX, plazmon kutbu),
      κ_L(T,N) (fonon öz-enerjisi), c_p(T) (Debye), B(T) (van Roosbroeck–Shockley), τ(T)
      300 K sabitleme kuralı: kullanıcı bir makroskobik değeri (mun, mup, kth, Nc, Nv, cp, Brad,
      tau) girerse 300 K değeri o olur, sıcaklık/katkı bağımlılığı alan teorisinden gelir.
  model = 'db'    : önceki davranış (sabit katsayılar, Caughey–Thomas, Nc ∝ T^1.5)
"""
import math

import numpy as np

from . import fieldtheory as ft
from . import materials as matdb

N_LOW = 1e13
T_REF = 300.0


class _DBResp:
    """Veritabanı (eski) modeli."""

    def __init__(self, m):
        self.m = m
        self.cat = m["category"]
        self.field = False

    def band(self, T):
        m = self.m
        T = np.asarray(T, float)
        ts = np.log((T / T_REF) ** 1.5)
        return {"Eg": np.full(T.shape, float(m.get("Eg", 1.0))), "chi": np.full(T.shape, float(m.get("chi", 4.0))),
                "lnNc": math.log(max(float(m.get("Nc", 1e19)), 1.0)) + ts,
                "lnNv": math.log(max(float(m.get("Nv", 1e19)), 1.0)) + ts}

    def mobility(self, T, N, use_mob=True):
        T = np.asarray(T, float)
        if use_mob:
            return matdb.mobility(self.m, N, "n"), matdb.mobility(self.m, N, "p")
        return np.full(T.shape, float(self.m["mun"])), np.full(T.shape, float(self.m["mup"]))

    def bgn(self, T, C):
        z = np.zeros(np.shape(T))
        return z, z

    def tau_scale(self, T):
        return np.ones(np.shape(T))

    def brad(self, T):
        return np.full(np.shape(T), float(self.m.get("Brad", 0.0)))

    def etr(self, T, N):
        return None

    def kappa(self, T, N=None, C=None):
        return np.full(np.shape(T), float(self.m.get("kth", 0.01)))

    def cp(self, T):
        return np.full(np.shape(T), float(self.m.get("cp", 0.5)))


class _FieldResp(_DBResp):
    """Alan teorisi tablolarından tepki (300 K sabitleme kuralıyla)."""

    def __init__(self, m, log=None):
        super().__init__(m)
        self.field = True
        self.tab = ft.tables(m, log)
        tab = self.tab
        ov = set(m.get("_ov", []))
        self.ov = ov
        self.semi = self.cat == matdb.SEMI
        a = (m.get("ft") or {}).get("ahc") or {}
        self.split = float(a.get("split", 0.5))
        if self.semi:
            T3 = np.array([T_REF])
            n3 = np.array([N_LOW])
            self.pin_mun = float(m["mun"]) / float(ft.interp_TN(tab["mob_n"], T3, n3, log=True)[0]) \
                if "mun" in ov else 1.0
            self.pin_mup = float(m["mup"]) / float(ft.interp_TN(tab["mob_p"], T3, n3, log=True)[0]) \
                if "mup" in ov else 1.0
            self.amorph = "kr" in tab
            if self.amorph:
                self.pin_k = 1.0
            else:
                k3 = float(ft.interp_TN(tab["kL_n"], T3, n3)[0])
                self.pin_k = float(m["kth"]) / k3 if "kth" in ov and k3 > 0 else 1.0
            self.lnNc_tab = np.log(tab["Nc_n"])
            self.lnNv_tab = np.log(tab["Nc_p"])
            if "Nc" in ov:
                self.lnNc_tab = self.lnNc_tab + math.log(float(m["Nc"])) - float(ft.interp_T(self.lnNc_tab, T_REF))
            if "Nv" in ov:
                self.lnNv_tab = self.lnNv_tab + math.log(float(m["Nv"])) - float(ft.interp_T(self.lnNv_tab, T_REF))

    # ---------------------------------------------------------------- bant yapısı
    def band(self, T):
        m = self.m
        T = np.asarray(T, float)
        if not self.semi:
            return super().band(T)
        dEg = ft.ahc_shift(m, T)
        return {"Eg": float(m["Eg"]) + dEg, "chi": float(m["chi"]) - self.split * dEg,
                "lnNc": ft.interp_T(self.lnNc_tab, T), "lnNv": ft.interp_T(self.lnNv_tab, T)}

    def dEg(self, T):
        return ft.ahc_shift(self.m, T)

    # ---------------------------------------------------------------- taşınım
    def mobility(self, T, N, use_mob=True):
        T = np.asarray(T, float)
        N = np.asarray(N, float) if use_mob else np.full(T.shape, N_LOW)
        N = np.broadcast_to(N, T.shape)
        mun = ft.interp_TN(self.tab["mob_n"], T, N, log=True) * self.pin_mun
        mup = ft.interp_TN(self.tab["mob_p"], T, N, log=True) * self.pin_mup
        return mun, mup

    def etr(self, T, N):
        """(E_tr − E_kenar)/kT: Seebeck için taşınım enerjisi (elektron, boşluk)."""
        T = np.asarray(T, float)
        N = np.broadcast_to(np.asarray(N, float), T.shape)
        return ft.interp_TN(self.tab["etr_n"], T, N), ft.interp_TN(self.tab["etr_p"], T, N)

    def bgn(self, T, C):
        """Katkıdan kaynaklı bant kenarı kaymaları (dEc ↓, dEv ↑, eV ≥ 0), COHSEX/plazmon kutbu."""
        T = np.asarray(T, float)
        C = np.broadcast_to(np.asarray(C, float), T.shape)
        N = np.maximum(np.abs(C), 1.0)
        nt = C >= 0
        Sxn = ft.interp_TN(self.tab["Sx_n"], T, N)
        Schn = ft.interp_TN(self.tab["Sch_n"], T, N)
        Sxp = ft.interp_TN(self.tab["Sx_p"], T, N)
        Schp = ft.interp_TN(self.tab["Sch_p"], T, N)
        dEc = np.where(nt, -(Sxn + Schn), -Schp)
        dEv = np.where(nt, -Schn, -(Sxp + Schp))
        small = N < N_LOW
        dEc = np.where(small, 0.0, np.maximum(dEc, 0.0))
        dEv = np.where(small, 0.0, np.maximum(dEv, 0.0))
        return dEc, dEv

    def tau_scale(self, T):
        """SRH ömrü: τ = 1/(σ v_th N_t), v_th ∝ √T."""
        return np.sqrt(T_REF / np.asarray(T, float))

    def brad(self, T):
        return float(self.m.get("Brad", 0.0)) * ft.interp_T(self.tab["Bratio"], T, log=True)

    # ---------------------------------------------------------------- ısıl
    def kappa(self, T, N=None, C=None):
        T = np.asarray(T, float)
        if self.semi and not self.amorph:
            N = np.full(T.shape, N_LOW) if N is None else np.broadcast_to(np.maximum(np.asarray(N, float), 1.0), T.shape)
            C = np.ones(T.shape) if C is None else np.broadcast_to(np.asarray(C, float), T.shape)
            kn = ft.interp_TN(self.tab["kL_n"], T, N, log=True)
            kp = ft.interp_TN(self.tab["kL_p"], T, N, log=True)
            return np.where(C >= 0, kn, kp) * self.pin_k
        return float(self.m.get("kth", 0.01)) * ft.interp_T(self.tab["kr"], T, log=True)

    def cp(self, T):
        return float(self.m.get("cp", 0.5)) * ft.interp_T(self.tab["cpr"], T)


class Provider:
    def __init__(self, mats, settings=None, log=None):
        ph = (settings or {}).get("physics", {}) or {}
        self.mode = ph.get("model", "field")
        self.field = self.mode == "field"
        self.use_bgn = self.field and bool(ph.get("bgn", True))
        self.use_te = self.field and bool(ph.get("thermoelectric", True))
        self.use_optshift = self.field and bool(ph.get("opticalShift", True))
        self.mats = mats
        self.log = log or (lambda msg: None)
        self._r = {}

    def get(self, m):
        if isinstance(m, str):
            m = matdb.get(self.mats, m)
        k = m["key"]
        if k not in self._r:
            if self.field and "ft" in m:
                self._r[k] = _FieldResp(m, self.log)
            else:
                self._r[k] = _DBResp(m)
        return self._r[k]

    def prepare(self, mats_list, progress=None):
        """Kullanılan malzemelerin k-uzayı tablolarını hazırla (önbellek yoksa hesaplanır)."""
        if not self.field:
            return
        todo = [m for m in mats_list if "ft" in m]
        for i, m in enumerate(todo):
            if progress:
                progress(i / max(len(todo), 1), f"k-uzayı: {m['key']} (SCBA + Kubo + fonon öz-enerjisi)")
            self.get(m)

    def derived(self, m, T):
        """Arayüz için türetilmiş makroskobik değerler (T'de, düşük katkı)."""
        r = self.get(m)
        T1 = np.array([float(T)])
        out = {"key": m["key"], "label": m["label"], "category": m["category"], "T": float(T)}
        if m["category"] == matdb.SEMI:
            b = r.band(T1)
            mun, mup = r.mobility(T1, np.array([N_LOW]))
            out.update({"Eg": float(b["Eg"][0]), "chi": float(b["chi"][0]),
                        "Nc": float(np.exp(b["lnNc"][0])), "Nv": float(np.exp(b["lnNv"][0])),
                        "mun": float(mun[0]), "mup": float(mup[0]),
                        "kth": float(r.kappa(T1)[0]), "cp": float(r.cp(T1)[0]),
                        "Brad": float(r.brad(T1)[0]),
                        "db": {k: float(m[k]) for k in ("Eg", "chi", "Nc", "Nv", "mun", "mup", "kth", "cp", "Brad")
                               if k in m}})
            if r.field:
                T2 = np.array([float(T) - 1.0, float(T) + 1.0])
                out["dEgdT"] = float(np.diff(r.band(T2)["Eg"])[0] / 2.0)
                en, ep = r.etr(T1, np.array([1e16]))
                Nc1 = math.exp(float(b["lnNc"][0]))
                Nv1 = math.exp(float(b["lnNv"][0]))
                out["Sn_1e16"] = -ft.KB_EV * (float(en[0]) - math.log(1e16 / Nc1)) * 1e3
                out["Sp_1e16"] = ft.KB_EV * (float(ep[0]) - math.log(1e16 / Nv1)) * 1e3
                dEc, dEv = r.bgn(np.array([float(T)]), np.array([1e19]))
                out["BGN_1e19"] = float(dEc[0] + dEv[0]) * 1e3
        else:
            out.update({"kth": float(r.kappa(T1)[0]), "cp": float(r.cp(T1)[0]),
                        "db": {k: float(m[k]) for k in ("kth", "cp") if k in m}})
        return out
