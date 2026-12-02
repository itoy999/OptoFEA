"""Sürüklenme-difüzyon (drift-diffusion) yarıiletken çözücüsü.

Denklemler (kararlı hal):
    -div(eps grad psi) = q (p - n + Nd - Na)
     div(Jn) =  q (R - G),   Jn = q mu_n n E + q Dn grad n
     div(Jp) = -q (R - G),   Jp = q mu_p p E - q Dp grad p
Ayrıklaştırma: P1 FEM / kutu (box) yöntemi, akılar için Scharfetter-Gummel.
Heteroeklemler etkin potansiyellerle (chi, Eg, Nc, Nv düğüm değerleri) ele alınır.
Bilinmeyenler (psi, n, p) tam bağlı Newton yöntemiyle çözülür; gerilim, ışık ve sıcaklık
için uyarlamalı süreklilik (continuation) adımları kullanılır.
Rekombinasyon: SRH + ışınımsal + Auger. Kontaklar: omik, Schottky, kapı (gate).

Malzeme katsayıları response.Provider üzerinden yerel T(r) ve katkıya göre alınır
(alan teorisi modunda k-uzayı tabloları): μ(T,N), Eg(T), χ(T), Nc,v(T), BGN, τ(T), B(T).
Sıcaklık haritası değiştiğinde set_temperature() tüm düğüm/kenar katsayılarını yeniler;
Vt düğüm başına (kT/q), SG kenarlarında kenar ortalaması kullanılır.
"""
import math
import warnings

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import doping as dop
from . import materials as matdb
from .geometry import bbox
from .response import Provider

Q = 1.602176634e-19
KB = 1.380649e-23
EPS0 = 8.8541878128e-14  # F/cm
QE = Q / EPS0  # V*cm


def bern(x):
    """Bernoulli fonksiyonu B(x) = x / (exp(x) - 1)."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    sm = np.abs(x) < 1e-4
    xs = x[sm]
    out[sm] = 1.0 - xs / 2.0 + xs * xs / 12.0
    xl = x[~sm]
    with np.errstate(over="ignore"):
        out[~sm] = xl / np.expm1(xl)
    return out


def dbern(x):
    """B'(x)."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    sm = np.abs(x) < 1e-4
    out[sm] = -0.5 + x[sm] / 6.0
    xl = x[~sm]
    b = bern(xl)
    out[~sm] = b * (1.0 - b) / xl - b
    return out


class ConvergenceError(RuntimeError):
    pass


class Electrical:
    def __init__(self, model, settings, log=print, cancel=None, prov=None):
        self.log = log
        self.cancel = cancel or (lambda: False)
        g = model.geom
        self.g = g
        self.model = model
        self.prov = prov or Provider(model.mats, settings, log)
        es = settings.get("electrical", {})
        mods = es.get("models", {})
        self.use_srh = bool(mods.get("srh", True))
        self.use_rad = bool(mods.get("rad", True))
        self.use_auger = bool(mods.get("auger", True))
        self.use_mob = bool(mods.get("mobility", True))
        T0 = float(settings.get("T", 300.0))
        self.T0 = T0
        self.T = T0
        self.Vt = KB * T0 / Q
        cat = model.cat_t
        semi_t = cat == 1
        ins_t = cat == 2
        met_t = cat == 3
        elec_t = semi_t | ins_t
        self.semi_t, self.elec_t = semi_t, elec_t
        self.ok = bool(semi_t.any())
        if not self.ok:
            return
        regs = model.project.get("regions", [])
        reg_t = model.reg_t
        M = g.M

        def tri_param(name, default=0.0):
            arr = np.full(M, default, float)
            for k, m in enumerate(model.reg_mat):
                if name in m:
                    arr[reg_t == k] = float(m[name])
            return arr

        eps_t = tri_param("eps", 1.0)
        # katkı: üçgen-köşe değerleri
        Nd_tv = np.zeros((M, 3))
        Na_tv = np.zeros((M, 3))
        for k, r in enumerate(regs):
            sel = semi_t & (reg_t == k)
            if not sel.any():
                continue
            pts = g.p_um[g.t[sel]].reshape(-1, 2)
            Nd, Na = dop.evaluate(r.get("doping"), pts[:, 0], pts[:, 1], bbox(model.polys[k]))
            Nd_tv[sel] = Nd.reshape(-1, 3)
            Na_tv[sel] = Na.reshape(-1, 3)
        self.Ntot_t = (Nd_tv + Na_tv).mean(axis=1)
        self.C_t = (Nd_tv - Na_tv).mean(axis=1)
        # yarıiletken bölgeler ve tepki nesneleri
        self.regs = []
        for k, m in enumerate(model.reg_mat):
            sel = semi_t & (reg_t == k)
            if sel.any():
                self.regs.append((sel, m, self.prov.get(m)))
        self.base = {nm: tri_param(nm, dv) for nm, dv in
                     (("tau_n", 1e-6), ("tau_p", 1e-6), ("Cn", 0.0), ("Cp", 0.0))}

        # düğüm kümeleri
        elec_nodes = np.unique(g.t[elec_t])
        semi_nodes = np.unique(g.t[semi_t])
        self.elec_nodes, self.semi_nodes = elec_nodes, semi_nodes
        self.Ne, self.Ns = len(elec_nodes), len(semi_nodes)
        eidx = np.full(g.N, -1)
        eidx[elec_nodes] = np.arange(self.Ne)
        sidx = np.full(g.N, -1)
        sidx[semi_nodes] = np.arange(self.Ns)
        self.eidx, self.sidx = eidx, sidx
        self.s2e = eidx[semi_nodes]

        # Poisson rijitlik matrisi (eps_r ile, boyutsuz; sıcaklıktan bağımsız)
        self.K = g.stiffness(elec_t, eps_t, idx_map=eidx, n=self.Ne)
        Kc = self.K.tocoo()
        self._K_rc = (Kc.row, Kc.col, Kc.data)
        self.Vol = g.node_volume(semi_t)[semi_nodes]  # cm^2

        self.Nd = g.node_average(semi_t, Nd_tv)[semi_nodes]
        self.Na = g.node_average(semi_t, Na_tv)[semi_nodes]
        self.C = self.Nd - self.Na

        # Scharfetter-Gummel kenarları (yarıiletken-yarıiletken)
        Wg = g.edge_weights(semi_t, np.ones(M))
        ed = g.edges
        both = (sidx[ed[:, 0]] >= 0) & (sidx[ed[:, 1]] >= 0)
        sel = both & (np.abs(Wg) > 0)
        self.eid = np.nonzero(sel)[0]
        self.ei = sidx[ed[sel, 0]]
        self.ej = sidx[ed[sel, 1]]
        self.semi_edges = np.nonzero(both)[0]

        # referans: en büyük alanlı yarıiletken, ortam sıcaklığında (Delta sabit kalır)
        areas = {}
        for sel_, m, _ in self.regs:
            areas[m["key"]] = areas.get(m["key"], 0.0) + g.area[sel_].sum()
        ref = model.mats[max(areas, key=areas.get)]
        rb = self.prov.get(ref).band(np.array([T0]))
        Vt0 = self.Vt
        self.Delta = float(rb["chi"][0] - 0.5 * Vt0 * (rb["lnNv"][0] - rb["lnNc"][0]) + rb["Eg"][0] / 2.0)

        # kontaklar
        contacts = {}
        used = np.zeros(g.N, bool)
        for k, r in enumerate(regs):
            m = model.reg_mat[k]
            if m["category"] != matdb.MET:
                continue
            sel_ = met_t & (reg_t == k)
            if not sel_.any():
                continue
            el = r.get("electrode") or {}
            name = (el.get("name") or r.get("name") or f"kontak{k + 1}").strip()
            nodes = np.unique(g.t[sel_])
            nodes = nodes[(eidx[nodes] >= 0) & ~used[nodes]]
            used[nodes] = True
            c = contacts.setdefault(name, {"name": name, "V": float(el.get("voltage", 0.0) or 0.0),
                                           "type": el.get("contact", "ohmic"),
                                           "wf": float(m.get("wf", 4.5)), "nodes": []})
            c["nodes"].append(nodes)
        self.contacts = []
        for c in contacts.values():
            nodes = np.unique(np.concatenate(c["nodes"])) if c["nodes"] else np.zeros(0, int)
            if len(nodes) == 0:
                self.log(f"Uyarı: '{c['name']}' elektrodu hiçbir yarıiletken/yalıtkana değmiyor.")
                continue
            s = sidx[nodes]
            c["semi_s"] = s[s >= 0]
            c["semi_e"] = eidx[nodes[s >= 0]]
            c["gate_e"] = eidx[nodes[s < 0]]
            c["is_gate"] = len(c["semi_s"]) == 0
            del c["nodes"]
            self.contacts.append(c)
        self.has_ohmic = any(len(c["semi_s"]) > 0 for c in self.contacts)
        self.contact_mask = np.zeros(self.Ns, bool)
        for c in self.contacts:
            self.contact_mask[c["semi_s"]] = True

        # serbest bilinmeyenler
        Ntot = self.Ne + 2 * self.Ns
        free = np.ones(Ntot, bool)
        for c in self.contacts:
            free[c["semi_e"]] = False
            free[c["gate_e"]] = False
            free[self.Ne + c["semi_s"]] = False
            free[self.Ne + self.Ns + c["semi_s"]] = False
        self.free = free
        self.fidx = np.nonzero(free)[0]
        self.psi_free = np.nonzero(free[:self.Ne])[0]

        self.set_temperature(np.full(g.N, T0))
        self.log(f"Elektrik: {self.Ns} yarıiletken düğüm, {self.Ne} Poisson düğümü, "
                 f"{len(self.contacts)} elektrot ({', '.join(c['name'] for c in self.contacts)})"
                 + (" · k-uzayı tepki tabloları" if self.prov.field else ""))

    # ------------------------------------------------------------------ sıcaklık / malzeme katsayıları
    def set_temperature(self, T_node):
        """Düğüm sıcaklık haritasına (K, tüm ağ) göre tüm katsayıları yeniler."""
        g = self.g
        T_node = np.asarray(T_node, float)
        if T_node.ndim == 0:
            T_node = np.full(g.N, float(T_node))
        T_node = np.where(np.isfinite(T_node), T_node, self.T0)
        self.T_node = T_node.copy()
        Tt = T_node[g.t].mean(axis=1)
        self.T_tri = Tt
        M = g.M
        semi_t = self.semi_t
        z = np.zeros(M)
        chi_t, Eg_t, lnNc_t, lnNv_t = z.copy(), np.ones(M), np.full(M, 43.0), np.full(M, 43.0)
        mun_t, mup_t, dEc_t, dEv_t = z.copy(), z.copy(), z.copy(), z.copy()
        tsc_t, B_t, etn_t, etp_t = np.ones(M), z.copy(), np.full(M, 2.0), np.full(M, 2.0)
        te = False
        for sel, m, R in self.regs:
            T = Tt[sel]
            b = R.band(T)
            chi_t[sel], Eg_t[sel], lnNc_t[sel], lnNv_t[sel] = b["chi"], b["Eg"], b["lnNc"], b["lnNv"]
            mun_t[sel], mup_t[sel] = R.mobility(T, self.Ntot_t[sel], self.use_mob)
            if self.prov.use_bgn:
                dEc_t[sel], dEv_t[sel] = R.bgn(T, self.C_t[sel])
            tsc_t[sel] = R.tau_scale(T)
            B_t[sel] = R.brad(T)
            et = R.etr(T, np.maximum(self.Ntot_t[sel], 1.0)) if self.prov.use_te else None
            if et is not None:
                etn_t[sel], etp_t[sel] = et
                te = True
        self.thermo = te
        self.mun_t, self.mup_t = mun_t, mup_t

        sn = self.semi_nodes

        def navg(vals_t):
            return g.node_average_tri(semi_t, vals_t)[sn]

        self.chi0 = navg(chi_t)
        self.Eg0 = navg(Eg_t)
        dEc, dEv = navg(dEc_t), navg(dEv_t)
        self.BGN = dEc + dEv
        chi = self.chi0 + dEc
        Eg = self.Eg0 - dEc - dEv
        lnNc = navg(lnNc_t)
        lnNv = navg(lnNv_t)
        self.chi, self.Eg = chi, Eg
        self.lnNc, self.lnNv = lnNc, lnNv
        self.Eg_tri = Eg_t - dEc_t - dEv_t
        self.tau_n = navg(self.base["tau_n"] * tsc_t)
        self.tau_p = navg(self.base["tau_p"] * tsc_t)
        self.Brad = navg(B_t)
        self.Cn = navg(self.base["Cn"])
        self.Cp = navg(self.base["Cp"])
        self.etr_n, self.etr_p = navg(etn_t), navg(etp_t)

        Vtn = KB * T_node[sn] / Q
        self.Vtn = Vtn
        self.Vte = 0.5 * (Vtn[self.ei] + Vtn[self.ej])
        self.an = chi - self.Delta + Vtn * lnNc
        self.ap = chi + Eg - self.Delta - Vtn * lnNv
        self.ni2 = np.exp((self.an - self.ap) / Vtn)
        self.ni = np.sqrt(self.ni2)

        Wn = np.maximum(g.edge_weights(semi_t, mun_t), 0.0)[self.eid]
        Wp = np.maximum(g.edge_weights(semi_t, mup_t), 0.0)[self.eid]
        self.cn = self.Vte * Wn
        self.cp = self.Vte * Wp

        # yük nötrlüğü potansiyeli ve omik kontak değerleri (yerel T)
        self.psi_neu = self._neutral_psi(np.zeros(self.Ns))
        self.n_eq0 = np.exp(np.clip((self.psi_neu + self.an) / Vtn, -700, 700))
        self.p_eq0 = np.exp(np.clip((-self.psi_neu - self.ap) / Vtn, -700, 700))

    # ------------------------------------------------------------------ yardımcılar
    def _neutral_psi(self, phi):
        Vt = self.Vtn
        C = self.C
        lnab = (self.an - self.ap) / Vt  # ln(ni^2)
        s = np.sqrt(C * C + 4 * np.exp(lnab))
        with np.errstate(divide="ignore"):
            # n = exp((psi+an-phi)/Vt) -> x = exp(psi/Vt)
            pos = C >= 0
            lnx = np.empty_like(C)
            lnx[pos] = np.log((C[pos] + s[pos]) / 2.0) - (self.an[pos] - phi[pos]) / Vt[pos]
            # C<0: n = ni^2/p, p ~ |C|
            lnp = np.log((-C[~pos] + s[~pos]) / 2.0)
            lnx[~pos] = -(lnp + (self.ap[~pos] - phi[~pos]) / Vt[~pos])
        return Vt * lnx

    def bc_values(self, V):
        """Kontak düğümleri için (psi, n, p) değerleri."""
        out = []
        for c in self.contacts:
            Vc = float(V.get(c["name"], c["V"]))
            s = c["semi_s"]
            if c["type"] == "schottky":
                psi_s = np.full(len(s), Vc + self.Delta - c["wf"])
                n_s = np.exp(np.clip((psi_s + self.an[s] - Vc) / self.Vtn[s], -700, 700))
                p_s = np.exp(np.clip((Vc - psi_s - self.ap[s]) / self.Vtn[s], -700, 700))
            else:
                psi_s = Vc + self.psi_neu[s]
                n_s = self.n_eq0[s]
                p_s = self.p_eq0[s]
            psi_g = np.full(len(c["gate_e"]), Vc + self.Delta - c["wf"])
            out.append((c, psi_s, n_s, p_s, psi_g))
        return out

    def apply_bc(self, psi, n, p, V):
        for c, psi_s, n_s, p_s, psi_g in self.bc_values(V):
            psi[c["semi_e"]] = psi_s
            n[c["semi_s"]] = n_s
            p[c["semi_s"]] = p_s
            psi[c["gate_e"]] = psi_g

    def recomb(self, n, p):
        ex = n * p - self.ni2
        R = np.zeros_like(n)
        Rn = np.zeros_like(n)
        Rp = np.zeros_like(n)
        parts = {}
        if self.use_srh:
            D = self.tau_p * (n + self.ni) + self.tau_n * (p + self.ni)
            r = ex / D
            R += r
            Rn += p / D - ex * self.tau_p / D ** 2
            Rp += n / D - ex * self.tau_n / D ** 2
            parts["srh"] = r
        if self.use_rad:
            r = self.Brad * ex
            R += r
            Rn += self.Brad * p
            Rp += self.Brad * n
            parts["rad"] = r
        if self.use_auger:
            cc = self.Cn * n + self.Cp * p
            r = cc * ex
            R += r
            Rn += self.Cn * ex + cc * p
            Rp += self.Cp * ex + cc * n
            parts["auger"] = r
        return R, Rn, Rp, parts

    def fluxes(self, psi, n, p):
        Vt = self.Vte
        psi_s = psi[self.s2e]
        i, j = self.ei, self.ej
        dps = psi_s[j] - psi_s[i]
        dn = (dps + self.an[j] - self.an[i]) / Vt
        dp = (dps + self.ap[j] - self.ap[i]) / Vt
        Bn = bern(dn)
        Bnm = Bn + dn
        Bp = bern(dp)
        Bpm = Bp + dp
        fn = self.cn * (n[j] * Bn - n[i] * Bnm)
        fp = self.cp * (p[i] * Bp - p[j] * Bpm)
        return dn, dp, Bn, Bnm, Bp, Bpm, fn, fp

    # ------------------------------------------------------------------ montaj
    def assemble(self, psi, n, p, G, jac=True):
        Ne, Ns = self.Ne, self.Ns
        Vt = self.Vte
        i, j = self.ei, self.ej
        dn, dp, Bn, Bnm, Bp, Bpm, fn, fp = self.fluxes(psi, n, p)
        divn = np.bincount(i, fn, Ns) - np.bincount(j, fn, Ns)
        divp = np.bincount(i, fp, Ns) - np.bincount(j, fp, Ns)
        R, Rn, Rp, _ = self.recomb(n, p)
        Vol = self.Vol
        Fpsi = self.K @ psi
        Fpsi[self.s2e] -= QE * Vol * (p - n + self.C)
        Fn = divn - Vol * (R - G)
        Fp = divp + Vol * (R - G)
        F = np.concatenate([Fpsi, Fn, Fp])
        if not jac:
            return F, None
        on, op = Ne, Ne + Ns
        cn, cp = self.cn, self.cp
        gpsi = cn * (n[j] * dbern(dn) + n[i] * dbern(-dn)) / Vt
        hpsi = cp * (p[i] * dbern(dp) + p[j] * dbern(-dp)) / Vt
        ni_, nj_, pi_, pj_ = on + i, on + j, op + i, op + j
        si, sj = self.s2e[i], self.s2e[j]
        s = np.arange(Ns)
        Kr, Kc, Kv = self._K_rc
        rows = np.concatenate([ni_, ni_, ni_, ni_, nj_, nj_, nj_, nj_,
                               pi_, pi_, pi_, pi_, pj_, pj_, pj_, pj_,
                               on + s, on + s, op + s, op + s, self.s2e, self.s2e, Kr])
        cols = np.concatenate([nj_, ni_, sj, si, nj_, ni_, sj, si,
                               pi_, pj_, sj, si, pi_, pj_, sj, si,
                               on + s, op + s, on + s, op + s, on + s, op + s, Kc])
        vals = np.concatenate([cn * Bn, -cn * Bnm, gpsi, -gpsi, -cn * Bn, cn * Bnm, -gpsi, gpsi,
                               cp * Bp, -cp * Bpm, hpsi, -hpsi, -cp * Bp, cp * Bpm, -hpsi, hpsi,
                               -Vol * Rn, -Vol * Rp, Vol * Rn, Vol * Rp, QE * Vol, -QE * Vol, Kv])
        N = Ne + 2 * Ns
        J = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
        return F, J

    # ------------------------------------------------------------------ çözücüler
    def equilibrium(self):
        """Termal denge: doğrusal olmayan Poisson (phi_n = phi_p = 0)."""
        Vt = self.Vtn
        psi = np.zeros(self.Ne)
        psi[self.s2e] = self.psi_neu
        n = np.zeros(self.Ns)
        p = np.zeros(self.Ns)
        V0 = {c["name"]: 0.0 for c in self.contacts}
        self.apply_bc(psi, n, p, V0)
        free = self.psi_free
        Vol = self.Vol
        for it in range(200):
            ps = psi[self.s2e]
            n = np.exp(np.clip((ps + self.an) / Vt, -700, 700))
            p = np.exp(np.clip((-ps - self.ap) / Vt, -700, 700))
            F = self.K @ psi
            F[self.s2e] -= QE * Vol * (p - n + self.C)
            d = np.zeros(self.Ne)
            d[self.s2e] = QE * Vol * (n + p) / Vt
            J = (self.K + sp.diags(d)).tocsr()
            Jf = J[free][:, free]
            dx = spla.spsolve(Jf.tocsc(), -F[free])
            dx = np.sign(dx) * self.Vt * np.log1p(np.abs(dx) / self.Vt)
            psi[free] += dx
            if np.max(np.abs(dx), initial=0) < 1e-10:
                break
        ps = psi[self.s2e]
        n = np.exp(np.clip((ps + self.an) / Vt, -700, 700))
        p = np.exp(np.clip((-ps - self.ap) / Vt, -700, 700))
        self.log(f"Denge çözümü: {it + 1} Newton iterasyonu")
        return {"psi": psi, "n": n, "p": p, "V": V0, "g": 0.0}

    def newton(self, psi, n, p, V, G, maxit=40, tol_psi=1e-7, tol_rel=1e-7):
        psi = psi.copy()
        n = n.copy()
        p = p.copy()
        self.apply_bc(psi, n, p, V)
        Ne, Ns = self.Ne, self.Ns
        fidx = self.fidx
        lim = 0.5
        floor = 1e-2
        for it in range(maxit):
            if self.cancel():
                raise RuntimeError("Kullanıcı tarafından durduruldu")
            F, J = self.assemble(psi, n, p, G)
            Jf = J[fidx][:, fidx]
            D = np.concatenate([np.ones(Ne), n, p])[fidx]
            Js = Jf @ sp.diags(D)
            rmax = np.asarray(abs(Js).max(axis=1).todense()).ravel()
            rmax[rmax == 0] = 1.0
            rs = 1.0 / rmax
            Js = sp.diags(rs) @ Js
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("error", spla.MatrixRankWarning)
                    y = spla.spsolve(Js.tocsc(), -rs * F[fidx])
            except Exception:
                return False, psi, n, p, it
            if not np.all(np.isfinite(y)):
                return False, psi, n, p, it
            dx = np.zeros(Ne + 2 * Ns)
            dx[fidx] = y
            dpsi = dx[:Ne]
            yn = dx[Ne:Ne + Ns]
            yp = dx[Ne + Ns:]
            mx = float(np.max(np.abs(dpsi), initial=0))
            if mx > 50:
                return False, psi, n, p, it
            t = 1.0 if mx <= lim else lim / mx
            psi += t * dpsi
            un = t * yn
            up = t * yp
            n_old, p_old = n, p
            n = n * np.where(un > -0.5, 1.0 + un, 0.5 * np.exp(np.clip(un + 0.5, -700, 0)))
            p = p * np.where(up > -0.5, 1.0 + up, 0.5 * np.exp(np.clip(up + 0.5, -700, 0)))
            n = np.maximum(n, 1e-250)
            p = np.maximum(p, 1e-250)
            rel = max(float(np.max(np.abs(un) * n_old / (n_old + floor), initial=0)),
                      float(np.max(np.abs(up) * p_old / (p_old + floor), initial=0)))
            if t == 1.0 and mx < tol_psi and rel < tol_rel:
                return True, psi, n, p, it + 1
            if it > 6 and t == 1.0 and mx < 1e-9 and rel < 1e-5:
                return True, psi, n, p, it + 1
        return False, psi, n, p, maxit

    def solve_to(self, state, V_target, g_target, Gfull, what=""):
        """Uyarlamalı süreklilik ile durumdan hedef kutuplama / ışık seviyesine geçiş."""
        psi, n, p = state["psi"], state["n"], state["p"]
        V0 = dict(state["V"])
        g0 = float(state["g"])
        names = set(V0) | set(V_target)
        Vs = {k: V0.get(k, 0.0) for k in names}
        Vt_ = {k: V_target.get(k, Vs[k]) for k in names}
        lam = 0.0
        step = 1.0
        total_it = 0
        while lam < 1.0 - 1e-12:
            tr = min(1.0, lam + step)
            Vtr = {k: Vs[k] + tr * (Vt_[k] - Vs[k]) for k in names}
            gtr = g0 + tr * (g_target - g0)
            ok, psi2, n2, p2, its = self.newton(psi, n, p, Vtr, gtr * Gfull)
            total_it += its
            if ok:
                psi, n, p = psi2, n2, p2
                lam = tr
                if its <= 6:
                    step = min(1.0, step * 2.0)
            else:
                step *= 0.5
                if step < 2.0 ** -12:
                    raise ConvergenceError(f"Newton yakınsamadı ({what}). Ağı inceltmeyi veya "
                                           f"daha küçük gerilim adımı kullanmayı deneyin.")
        return {"psi": psi, "n": n, "p": p, "V": Vt_, "g": g_target, "its": total_it}

    def solve_T(self, state, T_new, Gfull, what="sıcaklık güncellemesi"):
        """Sıcaklık haritasını T_new'e taşıyıp çalışma noktasını yeniden çözer (T-sürekliliği)."""
        T_old = self.T_node.copy()
        T_new = np.where(np.isfinite(T_new), T_new, T_old)
        V = state["V"]
        G = float(state["g"]) * Gfull
        psi, n, p = state["psi"], state["n"], state["p"]
        lam, step = 0.0, 1.0
        while lam < 1.0 - 1e-12:
            tr = min(1.0, lam + step)
            self.set_temperature(T_old + tr * (T_new - T_old))
            ok, psi2, n2, p2, its = self.newton(psi, n, p, V, G)
            if ok:
                psi, n, p = psi2, n2, p2
                lam = tr
                if its <= 6:
                    step = min(1.0, step * 2.0)
            else:
                step *= 0.5
                if step < 2.0 ** -10:
                    self.set_temperature(T_old + lam * (T_new - T_old))
                    raise ConvergenceError(f"Newton yakınsamadı ({what}).")
        return {"psi": psi, "n": n, "p": p, "V": dict(V), "g": state["g"]}

    # ------------------------------------------------------------------ çıktılar
    def currents(self, state):
        """Her elektrottan cihaza giren akım (A/cm, birim derinlik başına)."""
        _, _, _, _, _, _, fn, fp = self.fluxes(state["psi"], state["n"], state["p"])
        Ns = self.Ns
        divn = np.bincount(self.ei, fn, Ns) - np.bincount(self.ej, fn, Ns)
        divp = np.bincount(self.ei, fp, Ns) - np.bincount(self.ej, fp, Ns)
        out = {}
        for c in self.contacts:
            s = c["semi_s"]
            out[c["name"]] = float(Q * np.sum(divn[s] + divp[s])) if len(s) else 0.0
        return out

    def seebeck(self, n, p):
        """Düğüm Seebeck katsayıları (V/K): S_n = −(k/q)(E_tr/kT − η_n), S_p = +(k/q)(E_tr/kT − η_p)."""
        kq = KB / Q
        eta_n = np.clip(np.log(np.maximum(n, 1e-300)) - self.lnNc, -80.0, 5.0)
        eta_p = np.clip(np.log(np.maximum(p, 1e-300)) - self.lnNv, -80.0, 5.0)
        return -kq * (self.etr_n - eta_n), kq * (self.etr_p - eta_p)

    def heat_nodes(self, state, G):
        """Elektriksel ısı kaynakları (W/cm, düğüm başına), enerji korunumlu biçim:
           H = -Jn.grad(phi_n) - Jp.grad(phi_p)  (Joule, >= 0)
             + q (R - G)(phi_p - phi_n) - q R_rad Eg  (rekombinasyon/üretim, yayılan foton çıkarılır)
             - T (Jn.grad S_n + Jp.grad S_p) + q (R - G) T (S_p - S_n)  (Peltier / Thomson)
           Termoelektrik terimler kontaklarda -T (S_n I_n + S_p I_p) ile kapanır; düzgün T'de
           toplamları tam olarak sıfırdır (yalnız ısıyı yeniden dağıtırlar).
        Optik soğurulan gücün tamamı ayrıca eklenir; toplam = P_elek + P_opt - P_ışıma."""
        g = self.g
        Vt = self.Vtn
        psi, n, p = state["psi"], state["n"], state["p"]
        _, _, _, _, _, _, fn, fp = self.fluxes(psi, n, p)
        ps = psi[self.s2e]
        phin = ps + self.an - Vt * np.log(np.maximum(n, 1e-300))
        phip = ps + self.ap + Vt * np.log(np.maximum(p, 1e-300))
        i, j = self.ei, self.ej
        Ns = self.Ns
        P = Q * (fn * (phin[i] - phin[j]) + fp * (phip[i] - phip[j]))
        Hs = 0.5 * (np.bincount(i, P, Ns) + np.bincount(j, P, Ns))
        R, _, _, parts = self.recomb(n, p)
        Rrad = parts.get("rad", 0.0)
        Hr = Q * self.Vol * ((R - G) * (phip - phin) - Rrad * self.Eg)
        Hpel = np.zeros(Ns)
        if self.thermo:
            Sn, Sp = self.seebeck(n, p)
            T = self.T_node[self.semi_nodes]
            Te = 0.5 * (T[i] + T[j])
            In, Ip = Q * fn, Q * fp
            Pe = -Te * (In * (Sn[j] - Sn[i]) + Ip * (Sp[j] - Sp[i]))
            Hpel = 0.5 * (np.bincount(i, Pe, Ns) + np.bincount(j, Pe, Ns))
            Hpel += Q * self.Vol * (R - G) * T * (Sp - Sn)
            divn = np.bincount(i, fn, Ns) - np.bincount(j, fn, Ns)
            divp = np.bincount(i, fp, Ns) - np.bincount(j, fp, Ns)
            cm = self.contact_mask
            Ins = Q * (divn - self.Vol * (R - G))
            Ips = Q * (divp + self.Vol * (R - G))
            Hpel[cm] -= (T * (Sn * Ins + Sp * Ips))[cm]
        out = np.zeros(g.N)
        out[self.semi_nodes] = Hs + Hr + Hpel
        hp = np.zeros(g.N)
        hp[self.semi_nodes] = Hpel
        return {"H": out, "Pj": float(P.sum()), "Pr": float(np.sum(Hr)), "Ppel": float(np.sum(Hpel)),
                "Hpel": hp}

    def fields(self, state, G):
        g = self.g
        psi, n, p = state["psi"], state["n"], state["p"]
        N = g.N
        nan = np.full(N, np.nan)

        def node(vals, which="s"):
            a = nan.copy()
            a[self.semi_nodes if which == "s" else self.elec_nodes] = vals
            return a

        Vt = self.Vtn
        ps = psi[self.s2e]
        phin = ps + self.an - Vt * np.log(np.maximum(n, 1e-300))
        phip = ps + self.ap + Vt * np.log(np.maximum(p, 1e-300))
        Ec = self.Delta - self.chi - ps
        R, _, _, parts = self.recomb(n, p)
        f = {
            "psi": node(psi, "e"), "n": node(n), "p": node(p),
            "Nd": node(self.Nd), "Na": node(self.Na), "Nnet": node(self.C),
            "phin": node(phin), "phip": node(phip),
            "Ec": node(Ec), "Ev": node(Ec - self.Eg), "EFn": node(-phin), "EFp": node(-phip),
            "R": node(R), "G": node(G if np.ndim(G) else np.full(self.Ns, G)),
            "Eg_loc": node(self.Eg),
        }
        if self.prov.use_bgn:
            f["BGN"] = node(self.BGN * 1e3)
        if self.thermo:
            Sn, Sp = self.seebeck(n, p)
            f["Sn"] = node(Sn * 1e3)
            f["Sp"] = node(Sp * 1e3)
        if "rad" in parts:
            f["Rrad"] = node(parts["rad"])
        if "srh" in parts:
            f["Rsrh"] = node(parts["srh"])
        if "auger" in parts:
            f["Raug"] = node(parts["auger"])
        # üçgen başına alanlar
        psi_full = np.zeros(N)
        psi_full[self.elec_nodes] = psi
        E = -g.tri_gradient(psi_full)
        E[~self.elec_t] = np.nan
        # akım yoğunluğu: SG kenar akılarından en küçük kareler
        ed = g.edges
        sidx = self.sidx
        nfull = np.zeros(N)
        pfull = np.zeros(N)
        nfull[self.semi_nodes] = n
        pfull[self.semi_nodes] = p
        an_f = np.zeros(N)
        ap_f = np.zeros(N)
        an_f[self.semi_nodes] = self.an
        ap_f[self.semi_nodes] = self.ap
        Vt_f = np.full(N, self.Vt)
        Vt_f[self.semi_nodes] = self.Vtn
        a, b = ed[:, 0], ed[:, 1]
        Vte = 0.5 * (Vt_f[a] + Vt_f[b])
        ok = (sidx[a] >= 0) & (sidx[b] >= 0)
        dps = psi_full[b] - psi_full[a]
        dn = np.where(ok, (dps + an_f[b] - an_f[a]) / Vte, 0.0)
        dp = np.where(ok, (dps + ap_f[b] - ap_f[a]) / Vte, 0.0)
        Bn, Bp = bern(dn), bern(dp)
        phi_n = Q * Vte / g.elen * (nfull[b] * Bn - nfull[a] * (Bn + dn))
        phi_p = Q * Vte / g.elen * (pfull[a] * Bp - pfull[b] * (Bp + dp))
        te = g.tri_edge
        d = g.edir[te]  # (M,3,2)
        A = np.einsum("mki,mkj->mij", d, d)
        det = A[:, 0, 0] * A[:, 1, 1] - A[:, 0, 1] ** 2
        det = np.where(np.abs(det) < 1e-30, 1e-30, det)

        def lsq(phi_e):
            bvec = np.einsum("mki,mk->mi", d, phi_e[te])
            x = (A[:, 1, 1] * bvec[:, 0] - A[:, 0, 1] * bvec[:, 1]) / det
            y = (A[:, 0, 0] * bvec[:, 1] - A[:, 0, 1] * bvec[:, 0]) / det
            return np.stack([x, y], axis=1)

        Jn = lsq(phi_n) * self.mun_t[:, None]
        Jp = lsq(phi_p) * self.mup_t[:, None]
        Jn[~self.semi_t] = np.nan
        Jp[~self.semi_t] = np.nan
        tri = {"Ex": E[:, 0], "Ey": E[:, 1], "Jnx": Jn[:, 0], "Jny": Jn[:, 1],
               "Jpx": Jp[:, 0], "Jpy": Jp[:, 1],
               "mun": np.where(self.semi_t, self.mun_t, np.nan), "mup": np.where(self.semi_t, self.mup_t, np.nan)}
        return f, tri
