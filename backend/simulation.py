"""Simülasyon akışı: ağ -> optik -> elektrik -> ısıl, sonuç alanları ve rasterleştirme."""
import math
import threading
import time
import traceback

import numpy as np
from matplotlib.tri import LinearTriInterpolator, Triangulation

from . import materials as matdb
from . import mesher, optics, response, thermal
from .electrical import ConvergenceError, Electrical, Q
from .fem import Geom

CAT = {matdb.AIR: 0, matdb.SEMI: 1, matdb.INS: 2, matdb.MET: 3}

# anahtar: (etiket, birim, grup, varsayılan ölçek)
META = {
    "G": ("Optik üretim hızı G", "cm⁻³·s⁻¹", "Optik", "log"),
    "Pabs": ("Soğurulan optik güç", "W/cm³", "Optik", "log"),
    "E2": ("Optik alan şiddeti |E|²/|E₀|²", "", "Optik", "lin"),
    "Ere": ("Dalga alanı Re(Ez)", "", "Optik", "div"),
    "psi": ("Elektrostatik potansiyel ψ", "V", "Elektrik", "lin"),
    "n": ("Elektron yoğunluğu n", "cm⁻³", "Elektrik", "log"),
    "p": ("Boşluk yoğunluğu p", "cm⁻³", "Elektrik", "log"),
    "Nnet": ("Net katkı Nd − Na", "cm⁻³", "Elektrik", "symlog"),
    "Nd": ("Verici katkısı Nd", "cm⁻³", "Elektrik", "log"),
    "Na": ("Alıcı katkısı Na", "cm⁻³", "Elektrik", "log"),
    "Ec": ("İletim bandı kenarı Ec", "eV", "Elektrik", "lin"),
    "Ev": ("Valans bandı kenarı Ev", "eV", "Elektrik", "lin"),
    "EFn": ("Elektron yarı-Fermi seviyesi", "eV", "Elektrik", "lin"),
    "EFp": ("Boşluk yarı-Fermi seviyesi", "eV", "Elektrik", "lin"),
    "R": ("Toplam rekombinasyon R", "cm⁻³·s⁻¹", "Elektrik", "symlog"),
    "Rrad": ("Işınımsal rekombinasyon (ışık yayımı)", "cm⁻³·s⁻¹", "Elektrik", "symlog"),
    "Rsrh": ("SRH rekombinasyonu", "cm⁻³·s⁻¹", "Elektrik", "symlog"),
    "Raug": ("Auger rekombinasyonu", "cm⁻³·s⁻¹", "Elektrik", "symlog"),
    "Jmag": ("Toplam akım yoğunluğu |J|", "A/cm²", "Elektrik", "log"),
    "Jnmag": ("Elektron akım yoğunluğu |Jn|", "A/cm²", "Elektrik", "log"),
    "Jpmag": ("Boşluk akım yoğunluğu |Jp|", "A/cm²", "Elektrik", "log"),
    "Emag": ("Elektrik alanı |E|", "V/cm", "Elektrik", "log"),
    "T": ("Sıcaklık T", "K", "Termal", "lin"),
    "Q": ("Isı kaynağı yoğunluğu", "W/cm³", "Termal", "symlog"),
    "qmag": ("Isı akısı |q|", "W/cm²", "Termal", "log"),
    "mun": ("Elektron mobilitesi μn(T,N)", "cm²/V·s", "Alan teorisi (k↔r)", "log"),
    "mup": ("Boşluk mobilitesi μp(T,N)", "cm²/V·s", "Alan teorisi (k↔r)", "log"),
    "Eg_loc": ("Yerel bant aralığı Eg(T,N)", "eV", "Alan teorisi (k↔r)", "lin"),
    "BGN": ("Bant aralığı daralması ΔEg (COHSEX)", "meV", "Alan teorisi (k↔r)", "lin"),
    "Sn": ("Elektron Seebeck katsayısı Sn", "mV/K", "Alan teorisi (k↔r)", "lin"),
    "Sp": ("Boşluk Seebeck katsayısı Sp", "mV/K", "Alan teorisi (k↔r)", "lin"),
    "kth": ("Isıl iletkenlik κ(T,N)", "W/cm·K", "Alan teorisi (k↔r)", "lin"),
    "Hpel": ("Peltier/Thomson ısısı", "W/cm³", "Alan teorisi (k↔r)", "symlog"),
}
VEC_META = {
    "J": "Toplam akım J", "Jn": "Elektron akımı Jn", "Jp": "Boşluk akımı Jp",
    "E": "Elektrik alanı E", "q": "Isı akısı q",
}


class Cancelled(Exception):
    pass


class Model:
    def __init__(self, project):
        self.project = project
        self.mats = matdb.resolve(project.get("materialOverrides"))
        self.domain = mesher.domain_of(project)
        self.reg_mat = [matdb.get(self.mats, r.get("material", "Si"))
                        for r in project.get("regions", [])]

    def build_mesh(self, log):
        ms = self.project.get("settings", {}).get("mesh", {})
        V, T, reg, polys = mesher.generate(self.project, self.mats, "main", log=log,
                                           max_nodes=int(ms.get("maxNodes", 60000)))
        self.geom = Geom(V, T)
        self.reg_t = reg
        self.polys = polys
        cats = np.array([CAT[m["category"]] for m in self.reg_mat] + [0], int)
        self.cat_t = cats[reg]


class Result:
    def __init__(self, model):
        self.model = model
        g = model.geom
        self.domain = model.domain
        self.meshes = {"main": (g.p_um, g.t)}
        self.masks = {"all": model.reg_t >= 0, "semi": model.cat_t == 1,
                      "elec": (model.cat_t == 1) | (model.cat_t == 2), "therm": model.cat_t > 0}
        self.fields = {}
        self.vecs = {}
        self.snapshots = []
        self.summary = {"log": []}
        self._cache = {}
        self._tri = {}

    def add(self, key, data, kind="node", mesh="main", mask="all"):
        data = np.asarray(data, float)
        if not np.isfinite(data).any():
            return
        lab, unit, group, scale = META[key]
        self.fields[key] = {"key": key, "label": lab, "unit": unit, "group": group, "scale": scale,
                            "kind": kind, "mesh": mesh, "mask": mask, "data": data}

    def add_vec(self, key, vx, vy, mask):
        self.vecs[key] = {"key": key, "label": VEC_META[key], "vx": np.asarray(vx, float),
                          "vy": np.asarray(vy, float), "mask": mask}

    # ------------------------------------------------------------ değerlendirme
    def _trio(self, mesh, mask):
        key = (mesh, mask)
        if key not in self._tri:
            V, T = self.meshes[mesh]
            m = self.masks.get(mask) if mesh == "main" else None
            tr = Triangulation(V[:, 0], V[:, 1], T, mask=(~m if m is not None else None))
            self._tri[key] = (tr, tr.get_trifinder())
        return self._tri[key]

    def _eval(self, f, X, Y, data=None):
        data = f["data"] if data is None else data
        tr, finder = self._trio(f["mesh"], f["mask"])
        if f["kind"] == "node":
            interp = LinearTriInterpolator(tr, np.nan_to_num(data), trifinder=finder)
            return np.ma.filled(interp(X, Y).astype(float), np.nan)
        ti = finder(X, Y)
        return np.where(ti >= 0, data[np.maximum(ti, 0)], np.nan)

    def grid(self, maxpx):
        x0, y0, x1, y1 = self.domain
        W, H = x1 - x0, y1 - y0
        if W >= H:
            nx, ny = maxpx, max(2, int(round(maxpx * H / W)))
        else:
            ny, nx = maxpx, max(2, int(round(maxpx * W / H)))
        xs = x0 + (np.arange(nx) + 0.5) * W / nx
        ys = y0 + (np.arange(ny) + 0.5) * H / ny
        return nx, ny, xs, ys

    def raster(self, key, maxpx=520, snap=None):
        ck = (key, maxpx, snap)
        if ck in self._cache:
            return self._cache[ck]
        f = self.fields[key]
        data = None
        if snap is not None and key == "T" and self.snapshots:
            data = self.snapshots[max(0, min(int(snap), len(self.snapshots) - 1))]["T"]
        nx, ny, xs, ys = self.grid(maxpx)
        X, Y = np.meshgrid(xs, ys)
        vals = self._eval(f, X.ravel(), Y.ravel(), data).reshape(ny, nx)
        d = f["data"] if data is None else data
        fin = d[np.isfinite(d)]
        out = {"key": key, "nx": nx, "ny": ny, "values": vals.astype(np.float32),
               "min": float(fin.min()) if len(fin) else 0.0,
               "max": float(fin.max()) if len(fin) else 1.0}
        if len(self._cache) > 60:
            self._cache.clear()
        self._cache[ck] = out
        return out

    def linecut(self, p0, p1, keys, n=400):
        s = np.linspace(0.0, 1.0, int(n))
        X = p0[0] + s * (p1[0] - p0[0])
        Y = p0[1] + s * (p1[1] - p0[1])
        L = math.hypot(p1[0] - p0[0], p1[1] - p0[1])
        out = {"s": (s * L).tolist(), "series": {}}
        for k in keys:
            if k in self.fields:
                v = self._eval(self.fields[k], X, Y)
                out["series"][k] = [None if not np.isfinite(a) else float(a) for a in v]
        return out

    def vectors(self, key, n=30):
        v = self.vecs[key]
        x0, y0, x1, y1 = self.domain
        step = max(x1 - x0, y1 - y0) / n
        xs = np.arange(x0 + step / 2, x1, step)
        ys = np.arange(y0 + step / 2, y1, step)
        X, Y = np.meshgrid(xs, ys)
        X, Y = X.ravel(), Y.ravel()
        _, finder = self._trio("main", v["mask"])
        ti = finder(X, Y)
        ok = ti >= 0
        vx = v["vx"][ti[ok]]
        vy = v["vy"][ti[ok]]
        good = np.isfinite(vx) & np.isfinite(vy)
        return {"x": X[ok][good].tolist(), "y": Y[ok][good].tolist(),
                "vx": vx[good].tolist(), "vy": vy[good].tolist(), "step": step}

    def mesh_edges(self):
        g = self.model.geom
        e = g.edges
        P = g.p_um
        seg = np.concatenate([P[e[:, 0]], P[e[:, 1]]], axis=1).astype(np.float32)
        return seg

    def field_list(self):
        out = []
        for k, f in self.fields.items():
            d = f["data"]
            fin = d[np.isfinite(d)]
            out.append({"key": k, "label": f["label"], "unit": f["unit"], "group": f["group"],
                        "scale": f["scale"], "kind": f["kind"],
                        "min": float(fin.min()) if len(fin) else 0.0,
                        "max": float(fin.max()) if len(fin) else 0.0})
        return out


def mesh_preview(project):
    logs = []
    model = Model(project)
    model.build_mesh(lambda m: logs.append(m))
    res = Result(model)
    g = model.geom
    q = _quality(g)
    return {"edges": res.mesh_edges(), "nodes": int(g.N), "triangles": int(g.M),
            "minAngle": q, "log": logs}


def _quality(g):
    X = g.p_um[g.t]
    angs = []
    for k in range(3):
        a, b = (k + 1) % 3, (k + 2) % 3
        u = X[:, a] - X[:, k]
        v = X[:, b] - X[:, k]
        c = (u * v).sum(1) / (np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1))
        angs.append(np.degrees(np.arccos(np.clip(c, -1, 1))))
    return float(np.min(angs))


class Job:
    def __init__(self, project):
        self.project = project
        self.state = "running"
        self.progress = 0.0
        self.stage = "Başlatılıyor"
        self.logs = []
        self.error = None
        self.result = None
        self.cancel_flag = False
        self.t0 = time.time()
        self._range = (0.0, 1.0)

    # ---------------------------------------------------------------- yardımcı
    def log(self, msg):
        self.logs.append(f"[{time.time() - self.t0:6.1f}s] {msg}")

    def cancelled(self):
        return self.cancel_flag

    def set_stage(self, name, a, b):
        if self.cancel_flag:
            raise Cancelled()
        self.stage = name
        self._range = (a, b)
        self.progress = a
        self.log(name)

    def sub(self, frac, msg=""):
        a, b = self._range
        self.progress = a + (b - a) * max(0.0, min(1.0, frac))
        if msg:
            self.stage = msg
        if self.cancel_flag:
            raise Cancelled()

    # ---------------------------------------------------------------- akış
    def run(self):
        try:
            self._run()
            self.state = "done"
            self.progress = 1.0
            self.stage = "Tamamlandı"
            self.log(f"Simülasyon tamamlandı ({time.time() - self.t0:.1f} s)")
        except Cancelled:
            self.state = "error"
            self.error = "Simülasyon durduruldu."
            self.log(self.error)
        except Exception as ex:  # noqa: BLE001
            self.state = "error"
            self.error = str(ex)
            self.log("HATA: " + str(ex))
            self.log(traceback.format_exc())

    def _run(self):
        P = self.project
        S = P.setdefault("settings", {})
        o = S.get("optics", {})
        es = S.get("electrical", {})
        ts = S.get("thermal", {})
        cs = S.get("coupling", {}) or {}
        T0 = float(S.get("T", 300.0))
        self.set_stage("Ağ oluşturuluyor", 0.0, 0.04)
        model = Model(P)
        model.build_mesh(self.log)
        g = model.geom
        res = Result(model)
        summ = res.summary
        summ["mesh"] = {"nodes": int(g.N), "triangles": int(g.M), "minAngle": _quality(g)}
        summ["domain"] = list(model.domain)
        light = bool(o.get("enabled", False))
        semi_t = model.cat_t == 1
        th_on = bool(ts.get("enabled", False))
        steady = ts.get("mode", "steady") != "transient"

        # ------------------------------------------------ k-uzayı: alan teorisi tepki tabloları
        prov = response.Provider(model.mats, S, self.log)
        used = []
        for m in model.reg_mat:
            if m["category"] != matdb.AIR and all(u["key"] != m["key"] for u in used):
                used.append(m)
        summ["physics"] = {"model": prov.mode, "bgn": prov.use_bgn, "thermoelectric": prov.use_te,
                           "opticalShift": prov.use_optshift}
        if prov.field:
            self.set_stage("k-uzayı: alan teorisi tepki tabloları (SCBA, Kubo, fonon öz-enerjisi)", 0.04, 0.14)
            t1 = time.time()
            prov.prepare(used, self.sub)
            summ["derived"] = [prov.derived(m, T0) for m in used if "ft" in m]
            self.log(f"k-uzayı tabloları hazır ({len(used)} malzeme, {time.time() - t1:.1f} s)")
            for d in summ["derived"]:
                if d["category"] == matdb.SEMI:
                    self.log(f"  {d['key']} @ {T0:g} K: Eg={d['Eg']:.4f} eV, μn={d['mun']:.0f}, μp={d['mup']:.0f} "
                             f"cm²/Vs, Nc={d['Nc']:.3g}, Nv={d['Nv']:.3g} cm⁻³, κ={d['kth']:.3g} W/cmK")

        # malzeme bölgeleri (üçgen seçimleri) — κ(T,N), ρc_p(T) kapanışları için
        reg_sel = [(model.reg_t == k, m, prov.get(m)) for k, m in enumerate(model.reg_mat)
                   if m["category"] != matdb.AIR and (model.reg_t == k).any()]

        def semi_mean_dEg(Tt):
            """Malzeme başına alan-ağırlıklı ortalama T'de soğurma kenarı kayması ΔEg(T)."""
            out, Tm = {}, {}
            for sel, m, R in reg_sel:
                if m["category"] != matdb.SEMI or not hasattr(R, "dEg"):
                    continue
                k = m["key"]
                a = g.area[sel]
                Tm.setdefault(k, [0.0, 0.0])
                Tm[k][0] += float(np.sum(Tt[sel] * a))
                Tm[k][1] += float(np.sum(a))
            for k, (s, a) in Tm.items():
                out[k] = (s / a, float(prov.get(k).dEg(np.array([s / a]))[0]))
            return out

        # ------------------------------------------------ optik
        p_t = np.zeros(g.M)
        g_t = np.zeros(g.M)
        opt_T = {}
        Gnode = np.zeros(g.N)

        def run_optics(Tt, first):
            nonlocal p_t, g_t, Gnode, opt_T
            if prov.use_optshift:
                sh = semi_mean_dEg(Tt)
                model.opt_dEg = {k: v[1] for k, v in sh.items()}
                opt_T = {k: v[0] for k, v in sh.items()}
            out = optics.run(model, o, self.log if first else (lambda m: None),
                             self.sub if first else (lambda f, m="": None))
            p_t, g_t = out["p_t"], out["g_t"]
            if first:
                summ["optics"] = out["info"]
            else:
                summ["optics"].update({k: v for k, v in out["info"].items() if k not in ("spectrum",)})
            res.add("Pabs", np.where(model.reg_t >= 0, p_t, np.nan), kind="tri", mask="all")
            if "optic_mesh" in out:
                res.meshes["optic"] = out["optic_mesh"]
                summ["mesh"]["optic_nodes"] = int(len(out["optic_mesh"][0]))
                if out["optic_fields"]:
                    res.add("E2", out["optic_fields"]["E2"], mesh="optic", mask="opt")
                    res.add("Ere", out["optic_fields"]["Ere"], mesh="optic", mask="opt")
            Gavg = g.node_average_tri(semi_t, g_t)
            Gnode = np.nan_to_num(Gavg)
            if semi_t.any():
                res.add("G", np.where(np.isfinite(Gavg), Gnode, np.nan), mask="semi")
            if prov.use_optshift and first and any(abs(v) > 5e-5 for v in model.opt_dEg.values()):
                self.log("Soğurma kenarı (AHC) kayması: " + ", ".join(
                    f"{k} ΔEg={v * 1e3:+.1f} meV" for k, v in model.opt_dEg.items()))

        if light:
            self.set_stage("Optik çözüm", 0.14, 0.30)
            run_optics(np.full(g.M, T0), True)

        # ------------------------------------------------ elektrik: çalışma noktası (T0'da)
        dd = None
        eq = op = None
        Gs = None
        gl = 1.0 if light else 0.0
        Vset = {}
        if es.get("enabled", True) and semi_t.any():
            self.set_stage("Elektriksel çözüm (sürüklenme-difüzyon)", 0.30, 0.45)
            dd = Electrical(model, S, self.log, self.cancelled, prov)
            Gs = Gnode[dd.semi_nodes]
            eq = dd.equilibrium()
            self.sub(0.2)
            Vset = {c["name"]: c["V"] for c in dd.contacts}
            if dd.has_ohmic:
                op = dd.solve_to(eq, Vset, gl, Gs, "çalışma noktası")
                self.log("Çalışma noktası: " + ", ".join(f"{k}={v:g} V" for k, v in Vset.items()))
            else:
                op = eq
                if light or any(abs(v) > 0 for v in Vset.values()):
                    self.log("Uyarı: omik/Schottky kontak yok; yalnızca denge çözümü yapıldı.")

        # ------------------------------------------------ ısıl katsayı kapanışları (k-uzayından)
        Ntot_t = np.zeros(g.M)
        C_t = np.zeros(g.M)
        if dd is not None:
            Ntot_t, C_t = dd.Ntot_t, dd.C_t
        kfun = cfun = None
        if prov.field:
            def kfun(Tt):
                out = np.full(g.M, 0.01)
                for sel, m, R in reg_sel:
                    if m["category"] == matdb.SEMI:
                        out[sel] = R.kappa(Tt[sel], Ntot_t[sel], C_t[sel])
                    else:
                        out[sel] = R.kappa(Tt[sel])
                return out

            def cfun(Tt):
                out = np.ones(g.M)
                for sel, m, R in reg_sel:
                    out[sel] = float(m.get("rho", 1.0)) * R.cp(Tt[sel])
                return out

        incl_opt = bool(ts.get("includeOptical", True))
        incl_el = bool(ts.get("includeElectrical", True))

        def heat(st, gl_):
            Qn = np.zeros(g.N)
            hd = None
            if incl_opt and gl_ > 0:
                Qn += gl_ * g.node_volume(model.reg_t >= 0, p_t)
            if dd is not None and st is not None and incl_el:
                hd = dd.heat_nodes(st, Gs * gl_)
                Qn += hd["H"]
            return Qn, hd

        def thermal_solve(Qn, T_init=None, quiet=False, prog=None):
            return thermal.solve(model, S, Qn, self.log, prog, self.cancelled, kfun, cfun, T_init, quiet)

        def tfill(Tn):
            return np.where(np.isfinite(Tn), Tn, T0)

        T_LIMIT = 1500.0
        max_it = int(max(1, min(int(cs.get("maxIter", 12)), 60)))
        tol = max(float(cs.get("tol", 0.01)), 1e-4)
        relax = min(max(float(cs.get("relax", 0.8)), 0.05), 1.0)
        coupled = (th_on and steady and bool(cs.get("enabled", True))
                   and (dd is not None or (light and prov.use_optshift)))

        def couple(st, gl_, T_start, nit, quiet_thermal=True, prog=None, opt_update=False):
            """Elektro-ısıl (ve optik) öz-uyumlu döngü: elektrik(T) → ısı → ısıl(κ(T,N)) → T (gevşetmeli).
            Döner: (durum, uygulanan T, son ısıl çözüm, geçmiş, yakınsadı mı, ısıl kaçak mı)."""
            T_cur = T_start.copy()
            hist = []
            conv = runaway = False
            th = None
            for it in range(1, nit + 1):
                Qn, hd = heat(st, gl_)
                th = thermal_solve(Qn, T_init=T_cur if th is None else th["T"], quiet=quiet_thermal)
                T_th = tfill(th["T"])
                fin = np.isfinite(th["T"])
                dT = float(np.max(np.abs(T_th - T_cur)[fin])) if fin.any() else 0.0
                rec = {"it": it, "dTmax": dT, "Tmax": th["Tmax"], "P": th["P_total"], "picard": th["picard"]}
                if hd is not None:
                    rec.update({"Pj": hd["Pj"], "Pr": hd["Pr"], "Ppel": hd["Ppel"]})
                if dd is not None and st is not None and dd.has_ohmic:
                    I = dd.currents(st)
                    rec["I"] = I
                hist.append(rec)
                if prog:
                    prog(it / nit, f"k↔r öz-uyum iterasyonu {it}: max|ΔT| = {dT:.3g} K, Tmax = {th['Tmax']:.2f} K")
                if dT < tol:
                    conv = True
                    break
                if th["Tmax"] > T_LIMIT:
                    runaway = True
                    break
                if it == nit:
                    break
                T_new = T_cur + relax * (T_th - T_cur)
                if opt_update and light and prov.use_optshift:
                    Tt = T_new[g.t].mean(axis=1)
                    sh = semi_mean_dEg(Tt)
                    if any(abs(v[0] - opt_T.get(k, T0)) > 0.5 for k, v in sh.items()):
                        run_optics(Tt, False)
                        if dd is not None:
                            Gs_new = Gnode[dd.semi_nodes]
                            Gs[:] = Gs_new
                        rec["optics"] = True
                if dd is not None and st is not None:
                    try:
                        st = dd.solve_T(st, T_new, Gs)
                    except ConvergenceError as ex:
                        self.log(f"Uyarı: {ex} Öz-uyum döngüsü son yakınsayan durumda durduruldu.")
                        dd.set_temperature(T_cur)
                        break
                T_cur = T_new
            return st, T_cur, th, hist, conv, runaway

        # ------------------------------------------------ ısıl çözüm ve k↔r geri besleme
        th = None
        T_op = np.full(g.N, T0)
        if th_on:
            if coupled:
                self.set_stage("k↔r öz-uyumlu elektro-ısıl çözüm", 0.45, 0.70)
                self.log(f"Öz-uyum: ω={relax:g}, tolerans={tol:g} K, en çok {max_it} iterasyon")
                op, T_op, th, hist, conv, runaway = couple(op, gl, T_op, max_it, prog=self.sub, opt_update=True)
                if conv:
                    self.log(f"k↔r öz-uyum yakınsadı: {len(hist)} iterasyon, Tmax = {th['Tmax']:.2f} K")
                elif runaway:
                    self.log(f"Uyarı: ısıl kaçak — Tmax {th['Tmax']:.0f} K'i aştı; döngü durduruldu.")
                else:
                    self.log(f"Uyarı: öz-uyum {len(hist)} iterasyonda tam yakınsamadı "
                             f"(max|ΔT| = {hist[-1]['dTmax']:.3g} K). İterasyon sayısını artırın veya ω'yı küçültün.")
                summ["coupling"] = {"enabled": True, "iterations": len(hist), "converged": conv,
                                    "runaway": runaway, "history": hist, "relax": relax, "tol": tol,
                                    "Tmax": th["Tmax"]}
                # son ısıl çözümün günlüğü
                self.log(f"Isıl: Tmax = {th['Tmax']:.2f} K, toplam ısı = {th['P_total']:.4g} W/cm")
            else:
                self.set_stage("Isıl çözüm (ısı denklemi)", 0.45, 0.70)
                Qn, _ = heat(op, gl)
                th = thermal_solve(Qn, prog=self.sub)
                summ["coupling"] = {"enabled": False,
                                    "reason": ("geçici çözüm" if not steady else
                                               "kapalı" if not cs.get("enabled", True) else "elektrik yok")}
                if not steady and kfun is not None:
                    self.log("Not: geçici çözümde κ(T,N) ve c_p(T) k-uzayından güncellenir; elektrik çözümü "
                             "başlangıç sıcaklığındadır (tam geri besleme yalnız kararlı halde).")

        # ------------------------------------------------ elektrik alanları ve güç dengesi
        if dd is not None:
            f, tri = dd.fields(op, Gs * gl)
            for k, v in f.items():
                if k in META and k != "G":
                    res.add(k, v, mask="elec" if k == "psi" else "semi")
            Jx = tri["Jnx"] + tri["Jpx"]
            Jy = tri["Jny"] + tri["Jpy"]
            res.add("Jmag", np.hypot(Jx, Jy), kind="tri", mask="semi")
            res.add("Jnmag", np.hypot(tri["Jnx"], tri["Jny"]), kind="tri", mask="semi")
            res.add("Jpmag", np.hypot(tri["Jpx"], tri["Jpy"]), kind="tri", mask="semi")
            res.add("Emag", np.hypot(tri["Ex"], tri["Ey"]), kind="tri", mask="elec")
            res.add("mun", tri["mun"], kind="tri", mask="semi")
            res.add("mup", tri["mup"], kind="tri", mask="semi")
            res.add_vec("J", Jx, Jy, "semi")
            res.add_vec("Jn", tri["Jnx"], tri["Jny"], "semi")
            res.add_vec("Jp", tri["Jpx"], tri["Jpy"], "semi")
            res.add_vec("E", tri["Ex"], tri["Ey"], "elec")
            Iop = dd.currents(op) if dd.has_ohmic else {}
            summ["contacts"] = [{"name": c["name"], "V": c["V"], "type": c["type"], "gate": bool(c["is_gate"]),
                                 "I": Iop.get(c["name"], 0.0)} for c in dd.contacts]
            hd = dd.heat_nodes(op, Gs * gl)
            if dd.thermo and np.any(hd["Hpel"] != 0):
                vol = g.node_volume(semi_t)
                with np.errstate(invalid="ignore", divide="ignore"):
                    res.add("Hpel", np.where(vol > 0, hd["Hpel"] / vol, np.nan), mask="semi")
            R, _, _, parts = dd.recomb(op["n"], op["p"])
            em = {}
            if "rad" in parts:
                rad = parts["rad"]
                em["photons"] = float(np.sum(np.maximum(rad, 0) * dd.Vol))  # 1/(s cm)
                em["power"] = float(Q * np.sum(np.maximum(rad, 0) * dd.Vol * dd.Eg))  # W/cm
                tot = float(np.sum(np.maximum(R, 0) * dd.Vol))
                em["IQE"] = em["photons"] / tot if tot > 0 else 0.0
                if np.any(rad > 0):
                    w = np.maximum(rad, 0) * dd.Vol
                    em["Eph_mean"] = float(np.sum(w * dd.Eg) / np.sum(w))
            Pin_el = float(sum(c["V"] * Iop.get(c["name"], 0.0) for c in dd.contacts))
            Ts = dd.T_node[dd.semi_nodes]
            summ["electrical"] = {"Pjoule": hd["Pj"], "Prec": hd["Pr"], "Ppel": hd["Ppel"], "Pelec": Pin_el,
                                  "emission": em, "Vt": dd.Vt, "T": dd.T, "thermo": bool(dd.thermo),
                                  "Tsemi": [float(Ts.min()), float(Ts.max())]}
            if em:
                self.log(f"Işınımsal yayım: {em['power']:.4g} W/cm, IQE={em['IQE']:.3f}"
                         + (f", ortalama foton enerjisi {em['Eph_mean']:.4f} eV" if "Eph_mean" in em else ""))
            Popt = float(np.sum(p_t * g.area)) * gl
            self.log(f"Güç dengesi [W/cm]: elektrik girişi ΣV·I={Pin_el:.4g}, optik soğurma={Popt:.4g}, "
                     f"ışıma={em.get('power', 0.0):.4g}, ısı={hd['Pj'] + hd['Pr'] + hd['Ppel'] + Popt:.4g} "
                     f"(Joule={hd['Pj']:.3g}, rek./üretim={hd['Pr']:.3g}"
                     + (f", Peltier/Thomson={hd['Ppel']:.3g}" if dd.thermo else "") + ")")

        if th is not None:
            res.add("T", th["T"], mask="therm")
            res.add("Q", th["Q"], mask="therm")
            res.add("qmag", np.hypot(th["qx"], th["qy"]), kind="tri", mask="therm")
            if kfun is not None:
                res.add("kth", th["kth"], kind="tri", mask="therm")
            res.add_vec("q", th["qx"], th["qy"], "therm")
            res.snapshots = th["snapshots"]
            summ["thermal"] = {"Tmax": th["Tmax"], "P_total": th["P_total"], "series": th["series"],
                               "snapshots": [s["t"] for s in th["snapshots"]],
                               "mode": ts.get("mode", "steady"), "picard": th["picard"],
                               "kT": kfun is not None}

        # ------------------------------------------------ I-V taraması
        sw = es.get("sweep", {})
        if dd is not None and sw.get("enabled") and dd.has_ohmic:
            name = sw.get("electrode")
            names = [c["name"] for c in dd.contacts if not c["is_gate"]]
            if name not in [c["name"] for c in dd.contacts]:
                name = names[0] if names else None
            if name:
                self.set_stage("I-V taraması", 0.70, 0.98)
                v0, v1 = float(sw.get("start", 0)), float(sw.get("stop", 1))
                st_ = abs(float(sw.get("step", 0.05))) or 0.05
                nstep = int(math.floor(abs(v1 - v0) / st_ + 1e-9))
                Vlist = [v0 + math.copysign(st_, v1 - v0) * k for k in range(nstep + 1)]
                if abs(Vlist[-1] - v1) > 1e-9:
                    Vlist.append(v1)
                mode = cs.get("sweep", "self") if (th_on and steady and coupled) else "iso"
                if mode not in ("self", "frozen", "iso"):
                    mode = "self"
                T_iso = np.full(g.N, T0)
                # (etiket, ışık, başlangıç durumu, durumun sıcaklığı, kip)
                plan = []
                bases = [("Aydınlık", 1.0)] + ([("Karanlık", 0.0)] if es.get("darkIV", True) else []) \
                    if light else [("Karanlık", 0.0)]
                for label, gl_ in bases:
                    start, T_st = (op, T_op) if (gl_ == gl and mode != "iso") else (eq, T_iso)
                    plan.append((label, gl_, start, T_st, mode))
                if mode != "iso" and cs.get("compareIso", False):
                    for label, gl_ in bases:
                        plan.append((label + " (izotermal)", gl_, eq, T_iso, "iso"))
                total = len(plan) * len(Vlist)
                done = 0
                curves = []
                nit_pt = max(1, min(max_it, 8))
                for label, gl_, start, T_st, md in plan:
                    dd.set_temperature(T_st)
                    T_run = T_st.copy()
                    st = start
                    if md == "frozen" and np.any(T_op != T_st):
                        st = dd.solve_T(st, T_op, Gs, "I-V başlangıcı")
                        T_run = T_op.copy()
                    elif md == "iso" and np.any(T_st != T_iso):
                        st = dd.solve_T(st, T_iso, Gs, "I-V başlangıcı")
                        T_run = T_iso.copy()
                    pts = []
                    rw_first = None
                    for V in Vlist:
                        st = dd.solve_to(st, {**Vset, name: V}, gl_, Gs, f"{label} V={V:.3f}")
                        pt = {"V": V}
                        if md == "self":
                            st, T_run, thp, _, cv, rw = couple(st, gl_, T_run, nit_pt)
                            pt["Tmax"] = float(thp["Tmax"])
                            if rw:
                                pt["runaway"] = True
                                if rw_first is None:
                                    rw_first = V
                                    self.log(f"Uyarı: {label} eğrisinde V={V:.3f} V'tan itibaren ısıl kaçak "
                                             f"(Tmax > {T_LIMIT:.0f} K); bu noktalarda akım son tutarlı T'de "
                                             "verilir. Isı çıkışını (sınır koşullarını) güçlendirin.")
                        elif md == "frozen":
                            pt["Tmax"] = float(np.max(T_run))
                        pt["I"] = dd.currents(st)
                        pts.append(pt)
                        done += 1
                        self.sub(done / total, f"I-V taraması ({label}) V={V:.3f} V")
                    curves.append({"label": label, "points": pts, "mode": md})
                summ["iv"] = {"electrode": name, "curves": curves, "mode": mode}
                if light:
                    summ["iv"]["metrics"] = _iv_metrics(curves, name, summ.get("optics", {}))
                self.log(f"I-V taraması tamamlandı ({len(Vlist)} nokta, sıcaklık kipi: "
                         f"{ {'self': 'öz-uyumlu elektro-ısıl', 'frozen': 'çalışma noktası T haritası', 'iso': 'izotermal'}[mode] })")

        res.masks["opt"] = None
        summ["fields"] = res.field_list()
        summ["vectors"] = [{"key": k, "label": v["label"]} for k, v in res.vecs.items()]
        self.result = res


def _iv_metrics(curves, name, oinfo):
    """Aydınlık I-V'den güneş hücresi ölçütleri; güç üretilmiyorsa fotodedektör ölçütleri."""
    light = curves[0]["points"]
    out = _solar_metrics(light, name, oinfo)
    if out.get("Pmax", 0) > 0 and "Voc" in out:
        out["kind"] = "solar"
        return out
    out = {"kind": "detector"}
    dark = next((c["points"] for c in curves[1:] if c["label"] == "Karanlık"), None)
    k = int(np.argmax([abs(p["V"]) for p in light]))
    Il = light[k]["I"].get(name, 0.0)
    Id = dark[k]["I"].get(name, 0.0) if dark and len(dark) == len(light) else 0.0
    Iph = abs(Il - Id)
    out.update({"Vbias": float(light[k]["V"]), "Ilight": float(Il), "Iph": float(Iph)})
    if dark:
        out["Idark"] = float(Id)
    pin = (oinfo.get("Pin_ref") or 0) * (oinfo.get("width_cm") or 0)
    if pin > 0:
        out["R_AW"] = Iph / pin
        spec = oinfo.get("spectrum") or []
        if len(spec) == 1 and spec[0].get("lambda"):
            out["EQE"] = out["R_AW"] * 1239.84 / float(spec[0]["lambda"])
        if dark and Id != 0:
            out["ratio"] = abs(Il / Id)
    return out


def _solar_metrics(points, name, oinfo):
    V = np.array([p["V"] for p in points])
    I = np.array([p["I"].get(name, 0.0) for p in points])
    order = np.argsort(V)
    V, I = V[order], I[order]
    out = {}
    width = oinfo.get("width_cm") or 1.0
    if V.min() <= 0 <= V.max():
        out["Isc"] = float(np.interp(0.0, V, I))
        out["Jsc_mAcm2"] = abs(out["Isc"]) / width * 1e3
    sgn = np.sign(I)
    cross = np.nonzero(sgn[:-1] * sgn[1:] < 0)[0]
    if len(cross):
        k = cross[0]
        out["Voc"] = float(V[k] - I[k] * (V[k + 1] - V[k]) / (I[k + 1] - I[k]))
    P = -V * I
    if P.max() > 0:
        k = int(np.argmax(P))
        out["Pmax"] = float(P[k])
        out["Vmp"] = float(V[k])
        if "Isc" in out and "Voc" in out and out["Isc"] != 0:
            out["FF"] = float(P[k] / abs(out["Isc"] * out["Voc"]))
        pin = oinfo.get("Pin_ref")
        if pin:
            out["eta"] = float(P[k] / (pin * width))
    return out


class Runner:
    def __init__(self):
        self.job = None
        self.lock = threading.Lock()

    def start(self, project):
        with self.lock:
            if self.job and self.job.state == "running":
                raise RuntimeError("Bir simülasyon zaten çalışıyor.")
            self.job = Job(project)
            th = threading.Thread(target=self.job.run, daemon=True)
            th.start()
            return True

    def cancel(self):
        if self.job:
            self.job.cancel_flag = True

    def status(self):
        j = self.job
        if not j:
            return {"state": "idle"}
        return {"state": j.state, "progress": j.progress, "stage": j.stage, "log": j.logs[-400:],
                "error": j.error, "elapsed": time.time() - j.t0}

    @property
    def result(self):
        return self.job.result if self.job else None
