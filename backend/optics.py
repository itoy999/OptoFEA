"""Optik çözücüler.

1) Beer-Lambert: düşey ışınlar boyunca soğurma + arayüzlerde Fresnel kaybı,
   eğik gelişte her malzemede Snell kırılma açısına göre yol uzunluğu düzeltmesi.
2) Helmholtz (TE, Ez): grad^2 E + k0^2 eps E = 0, P1 FEM; üstte gelen dalga
   Robin koşulu, altta soğurucu (Robin) koşul, yanlarda simetri veya soğurucu.
Her iki model de ana ağ üzerinde üçgen başına soğurulan güç yoğunluğu (W/cm^3)
ve taşıyıcı üretim hızı G (cm^-3 s^-1) üretir.
"""
import math

import numpy as np
_trapz = getattr(np, "trapezoid", None) or np.trapz  # numpy 2.x uyumu
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from matplotlib.tri import LinearTriInterpolator, Triangulation

from . import materials as matdb
from . import mesher
from .fem import Geom
from .geometry import region_index

Q = 1.602176634e-19
# üçgen içi 3 noktalı quadrature (barisentrik)
QP = np.array([[2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3]])


def spectrum(o):
    """(dalga boyları nm, her birinin ışınım şiddeti W/cm^2, verim için referans giriş gücü W/cm^2)."""
    if o.get("spectrum") == "am15":
        lam, pw = matdb.am15_bins(o.get("lambdaMin", 300), o.get("lambdaMax", 1100),
                                  o.get("nLambda", 12))
        suns = float(o.get("suns", 1.0))
        return lam, pw * suns, 0.1 * suns
    lam = float(o.get("wavelength", 600))
    I0 = float(o.get("intensity", 0.1))
    return np.array([lam]), np.array([I0]), I0


def _beam_profile(o, x_um):
    if o.get("beam") == "gaussian":
        xc = float(o.get("beamCenter", 0.0))
        w = max(float(o.get("beamWidth", 1.0)), 1e-6)
        return np.exp(-2.0 * (x_um - xc) ** 2 / w ** 2)
    return np.ones_like(x_um)


def _beam_width_cm(o, x0, x1):
    if o.get("beam") == "gaussian":
        w = max(float(o.get("beamWidth", 1.0)), 1e-6)
        xc = float(o.get("beamCenter", 0.0))
        xs = np.linspace(x0, x1, 4001)
        return float(_trapz(np.exp(-2 * (xs - xc) ** 2 / w ** 2), xs)) * 1e-4
    return (x1 - x0) * 1e-4


class _Slots:
    """Malzeme 'yuvaları': her bölgeyi malzemesine eşler; -1 (boşluk) -> hava."""

    def __init__(self, model):
        keys = []
        self.region_slot = []
        for r in model.project.get("regions", []):
            k = r.get("material", "Si")
            if k not in model.mats:
                k = "Si"
            if k not in keys:
                keys.append(k)
            self.region_slot.append(keys.index(k))
        if "Air" not in keys:
            keys.append("Air")
        self.air = keys.index("Air")
        self.keys = keys
        self.mats = [model.mats[k] for k in keys]
        self.region_slot = np.array(self.region_slot + [self.air], int)  # indeks -1 -> hava
        # sıcaklıkla soğurma kenarı kayması (k-uzayı AHC): ΔEg = Eg(T) − Eg(300 K), malzeme başına
        self.dEg = dict(getattr(model, "opt_dEg", None) or {})

    def of_region(self, reg):
        return self.region_slot[np.asarray(reg)]

    def nc(self, lam):
        out = []
        for k, m in zip(self.keys, self.mats):
            lm = lam
            d = self.dEg.get(k, 0.0)
            if d and m["category"] == matdb.SEMI:
                E = matdb.HC_EVNM / lam - d  # rijit kenar kayması: α_T(E) = α_300(E − ΔEg)
                lm = matdb.HC_EVNM / max(E, 1e-3)
            out.append(complex(np.asarray(matdb.refractive_index(m, lm)).item()))
        return np.array(out)

    def is_semi(self):
        return np.array([m["category"] == matdb.SEMI for m in self.mats])

    def Eg(self):
        return np.array([float(m.get("Eg", 99.0)) + self.dEg.get(k, 0.0) if m["category"] == matdb.SEMI else 99.0
                         for k, m in zip(self.keys, self.mats)])


def _cos_in(nc, sin0):
    nr = np.maximum(np.real(nc), 1e-3)
    s = np.clip(sin0 / nr, -0.999, 0.999)
    return np.sqrt(1 - s * s)


# ====================================================================== Beer-Lambert
def beer_lambert(model, o, log, progress):
    g = model.geom
    x0, y0, x1, y1 = model.domain
    slots = _Slots(model)
    lam, pw, pin_ref = spectrum(o)
    theta = math.radians(max(min(float(o.get("angle", 0.0)), 85.0), -85.0))
    sin0 = math.sin(theta)

    act = model.reg_t >= 0
    ti = np.nonzero(act)[0]
    tri_slot = slots.of_region(model.reg_t)
    # quadrature noktaları (µm)
    Xv = g.p_um[g.t[ti]]  # (k,3,2)
    pts = np.einsum("qj,kjd->kqd", QP, Xv).reshape(-1, 2)
    own = np.repeat(tri_slot[ti], 3)

    # bölge kenarları (ışın kesişimleri için)
    A_, B_ = [], []
    for poly in model.polys:
        if poly is None:
            continue
        P = np.asarray(poly)
        A_.append(P)
        B_.append(np.roll(P, -1, axis=0))
    if A_:
        A_ = np.vstack(A_)
        B_ = np.vstack(B_)
        keep = np.abs(B_[:, 0] - A_[:, 0]) > 1e-12
        A_, B_ = A_[keep], B_[keep]
    else:
        A_ = np.zeros((0, 2))
        B_ = np.zeros((0, 2))
    ne = len(A_)

    npts = len(pts)
    chunk = max(256, int(2.5e6 // max(ne, 1)))
    seg_slots, seg_lens = [], []
    for c0 in range(0, npts, chunk):
        P = pts[c0:c0 + chunk]
        x = P[:, 0:1]
        y = P[:, 1:2]
        L = (P[:, 1] - y0)
        if ne:
            xa, xb = A_[None, :, 0], B_[None, :, 0]
            ya, yb = A_[None, :, 1], B_[None, :, 1]
            cond = ((xa <= x) & (x < xb)) | ((xb <= x) & (x < xa))
            with np.errstate(divide="ignore", invalid="ignore"):
                w = (x - xa) / (xb - xa)
                yh = ya + w * (yb - ya)
            s = y - yh
            valid = cond & (s > 1e-12) & (s < L[:, None] - 1e-12)
            S = np.where(valid, s, np.inf)
            S.sort(axis=1)
            K = int(valid.sum(axis=1).max()) if len(P) else 0
            S = S[:, :K]
            S = np.where(np.isfinite(S), S, L[:, None])
        else:
            K = 0
            S = np.zeros((len(P), 0))
        b = np.concatenate([np.zeros((len(P), 1)), S, L[:, None]], axis=1)
        lens = np.diff(b, axis=1)
        mids = 0.5 * (b[:, :-1] + b[:, 1:])
        mp = np.stack([np.repeat(P[:, 0:1], K + 1, axis=1), P[:, 1:2] - mids], axis=2).reshape(-1, 2)
        sl = slots.of_region(region_index(model.polys, mp)).reshape(len(P), K + 1)
        sl[:, 0] = own[c0:c0 + chunk]
        for j in range(1, K + 1):
            sl[:, j] = np.where(lens[:, j] > 0, sl[:, j], sl[:, j - 1])
        seg_slots.append(sl)
        seg_lens.append(lens)

    p_t = np.zeros(g.M)
    g_t = np.zeros(g.M)
    semi_slot = slots.is_semi()
    Eg_slot = slots.Eg()
    width_cm = _beam_width_cm(o, x0, x1)
    beam = _beam_profile(o, pts[:, 0])
    spec_rows = []
    for il, (lm, I0) in enumerate(zip(lam, pw)):
        nc = slots.nc(lm)
        alpha = 4 * math.pi * np.imag(nc) / (lm * 1e-7)  # cm^-1
        cosm = _cos_in(nc, sin0)
        Eph = matdb.HC_EVNM / lm
        I_pts = np.empty(npts)
        c0 = 0
        for sl, ln in zip(seg_slots, seg_lens):
            n = len(sl)
            tau = (alpha[sl] * ln * 1e-4 / cosm[sl]).sum(axis=1)
            Tf = np.ones(n)
            ncs = nc[sl]
            for j in range(sl.shape[1] - 1):
                diff = sl[:, j] != sl[:, j + 1]
                if diff.any():
                    r = (ncs[:, j] - ncs[:, j + 1]) / (ncs[:, j] + ncs[:, j + 1])
                    Tf = np.where(diff, Tf * (1 - np.abs(r) ** 2), Tf)
            last = ncs[:, -1]
            r = (1.0 - last) / (1.0 + last)
            Tf = Tf * (1 - np.abs(r) ** 2)
            I_pts[c0:c0 + n] = I0 * math.cos(theta) * Tf * np.exp(-np.minimum(tau, 700))
            c0 += n
        I_pts *= beam
        p_pts = alpha[own] / cosm[own] * I_pts  # W/cm^3
        p_tri = p_pts.reshape(-1, 3).mean(axis=1)
        p_t[ti] += p_tri
        gen = semi_slot[own] & (Eph > Eg_slot[own])
        g_tri = (np.where(gen, p_pts, 0.0) / (Q * Eph)).reshape(-1, 3).mean(axis=1)
        g_t[ti] += g_tri
        # spektral soğurma (malzeme bazında)
        Pin = I0 * math.cos(theta) * width_cm
        absorbed = np.bincount(tri_slot[ti], weights=p_tri * g.area[ti], minlength=len(slots.keys))
        spec_rows.append({"lambda": float(lm), "Pin": float(Pin),
                          "A": {slots.keys[k]: float(absorbed[k] / Pin) if Pin > 0 else 0.0
                                for k in range(len(slots.keys)) if k != slots.air},
                          "Jph": float(Q * np.sum(g_tri * g.area[ti]) / width_cm * 1e3)})
        progress((il + 1) / len(lam), f"Beer-Lambert λ={lm:.0f} nm")
    info = {"model": "beer", "spectrum": spec_rows, "Pin_ref": pin_ref,
            "width_cm": width_cm, "materials": [k for k in slots.keys if k != "Air"],
            "Jph_total": float(Q * np.sum(g_t * g.area) / width_cm * 1e3)}
    log(f"Beer-Lambert: toplam üretim akımı üst sınırı Jph = {info['Jph_total']:.3f} mA/cm²")
    return {"p_t": p_t, "g_t": g_t, "info": info}


# ====================================================================== Helmholtz
def helmholtz(model, o, log, progress):
    x0, y0, x1, y1 = model.domain
    lam, pw, pin_ref = spectrum(o)
    ppw = float(o.get("ppw", 10))
    theta = math.radians(max(min(float(o.get("angle", 0.0)), 80.0), -80.0))
    sin0, cos0 = math.sin(theta), math.cos(theta)
    slots = _Slots(model)

    V, T, reg_o, _ = mesher.generate(model.project, model.mats, kind="optic",
                                     lam_min=float(lam.min()), ppw=ppw, log=log,
                                     max_nodes=int(o.get("maxNodes", 250000)))
    go = Geom(V, T)
    slot_o = slots.of_region(reg_o)
    alltri = np.ones(go.M, bool)
    K = go.stiffness(alltri, 1.0)
    be = go.boundary_edges(alltri)
    ev = go.p_um[go.edges[be]]  # (nb,2,2)
    tol = 1e-6 * max(x1 - x0, y1 - y0)
    top = be[(np.abs(ev[:, :, 1] - y0) < tol).all(axis=1)]
    bot = be[(np.abs(ev[:, :, 1] - y1) < tol).all(axis=1)]
    sides = be[((np.abs(ev[:, :, 0] - x0) < tol) | (np.abs(ev[:, :, 0] - x1) < tol)).all(axis=1)]
    # sınır kenarına komşu üçgenin malzemesi
    edge_tri = np.full(go.E, -1)
    for k in range(3):
        edge_tri[go.tri_edge[:, k]] = np.arange(go.M)
    absorbing_sides = o.get("sides", "symmetric") == "absorbing"

    def bmat(edges, coef):
        r, c, v = go.edge_mass_1d(edges, coef)
        return sp.coo_matrix((v, (r, c)), shape=(go.N, go.N)).tocsr()

    B_top = bmat(top, 1.0)
    x_nodes = go.p_um[:, 0]
    profile = _beam_profile(o, x_nodes)
    width_cm = _beam_width_cm(o, x0, x1)

    # ana ağ quadrature noktaları
    g = model.geom
    act = model.reg_t >= 0
    ti = np.nonzero(act)[0]
    qpts = np.einsum("qj,kjd->kqd", QP, g.p_um[g.t[ti]]).reshape(-1, 2)
    tri_slot_main = slots.of_region(model.reg_t)
    own = np.repeat(tri_slot_main[ti], 3)
    triang = Triangulation(V[:, 0], V[:, 1], go.t)
    semi_slot = slots.is_semi()
    Eg_slot = slots.Eg()

    p_t = np.zeros(g.M)
    g_t = np.zeros(g.M)
    spec_rows = []
    disp_lam = float(o.get("wavelength", lam[0]))
    idisp = int(np.argmin(np.abs(lam - disp_lam)))
    fields = {}
    for il, (lm, I0) in enumerate(zip(lam, pw)):
        nc = slots.nc(lm)
        k0 = 2 * math.pi / (lm * 1e-7)  # 1/cm
        eps_t = nc[slot_o] ** 2
        Mm = go.mass(alltri, eps_t)
        n_top = float(np.median(np.real(nc[slot_o[edge_tri[top]]]))) if len(top) else 1.0
        kx = k0 * n_top * sin0
        ky = k0 * n_top * cos0
        A = (K - (k0 ** 2) * Mm - 1j * ky * B_top).astype(complex)
        if len(bot):
            nb = nc[slot_o[edge_tri[bot]]]
            kyb = np.sqrt((k0 * nb) ** 2 - kx ** 2 + 0j)
            kyb = np.where(np.imag(kyb) < 0, -kyb, kyb)
            A = A - 1j * bmat(bot, kyb)
        if absorbing_sides and len(sides):
            ns = nc[slot_o[edge_tri[sides]]]
            A = A - 1j * bmat(sides, k0 * ns)
        Einc = profile * np.exp(1j * kx * x_nodes * 1e-4)
        b = -2j * ky * (B_top @ Einc)
        E = spla.spsolve(A.tocsc(), b)
        E2 = np.abs(E) ** 2
        Et = E[go.t]
        avgE2 = ((np.abs(Et) ** 2).sum(axis=1) + np.abs(Et.sum(axis=1)) ** 2) / 12.0
        p_o = k0 * np.imag(eps_t) * avgE2 * I0 / max(n_top, 1e-6)
        # R, T, A
        inc = float(np.real(np.vdot(Einc, B_top @ Einc)))
        Esc = E - Einc
        Rf = float(np.real(np.vdot(Esc, B_top @ Esc))) / inc if inc > 0 else 0.0
        Tf = 0.0
        if len(bot):
            B_b = bmat(bot, np.real(kyb) / ky)
            Tf = float(np.real(np.vdot(E, B_b @ E))) / inc if inc > 0 else 0.0
        Pin = I0 * cos0 * width_cm
        absorbed = np.bincount(slot_o, weights=p_o * go.area, minlength=len(slots.keys))
        # ana ağa aktarım
        interp = LinearTriInterpolator(triang, E2)
        E2q = np.ma.filled(interp(qpts[:, 0], qpts[:, 1]), 0.0)
        eps_main = nc[own] ** 2
        p_pts = k0 * np.imag(eps_main) * E2q * I0 / max(n_top, 1e-6)
        p_tri = p_pts.reshape(-1, 3).mean(axis=1)
        Eph = matdb.HC_EVNM / lm
        gen = semi_slot[own] & (Eph > Eg_slot[own])
        g_tri = (np.where(gen, p_pts, 0.0) / (Q * Eph)).reshape(-1, 3).mean(axis=1)
        # malzeme bazında soğurma korunumu: ana ağdaki toplamı optik ağdakiyle eşitle
        ts_ = tri_slot_main[ti]
        main_abs = np.bincount(ts_, weights=p_tri * g.area[ti], minlength=len(slots.keys))
        with np.errstate(divide="ignore", invalid="ignore"):
            fac = np.where(main_abs > 0, absorbed / np.where(main_abs > 0, main_abs, 1), 1.0)
        fac = np.clip(fac, 0.2, 5.0)
        p_tri = p_tri * fac[ts_]
        g_tri = g_tri * fac[ts_]
        p_t[ti] += p_tri
        g_t[ti] += g_tri
        spec_rows.append({"lambda": float(lm), "Pin": float(Pin), "R": Rf, "T": Tf,
                          "A": {slots.keys[k]: float(absorbed[k] / Pin) if Pin > 0 else 0.0
                                for k in range(len(slots.keys)) if k != slots.air},
                          "Jph": float(Q * np.sum(g_tri * g.area[ti]) / width_cm * 1e3)})
        if il == idisp:
            fields = {"E2": E2, "Ere": np.real(E), "lambda": float(lm)}
        progress((il + 1) / len(lam), f"Helmholtz λ={lm:.0f} nm ({go.N} düğüm)")
        Asum = sum(spec_rows[-1]["A"].values())
        log(f"  λ={lm:.0f} nm: R={Rf:.3f} T={Tf:.3f} A={Asum:.3f} (toplam={Rf + Tf + Asum:.3f})")
    info = {"model": "helmholtz", "spectrum": spec_rows, "Pin_ref": pin_ref, "width_cm": width_cm,
            "materials": [k for k in slots.keys if k != "Air"], "optic_nodes": int(go.N),
            "display_lambda": fields.get("lambda"),
            "Jph_total": float(Q * np.sum(g_t * g.area) / width_cm * 1e3)}
    log(f"Helmholtz: toplam üretim akımı üst sınırı Jph = {info['Jph_total']:.3f} mA/cm²")
    return {"p_t": p_t, "g_t": g_t, "info": info,
            "optic_mesh": (V, go.t), "optic_fields": fields}


def run(model, o, log, progress):
    if o.get("model", "beer") == "helmholtz":
        return helmholtz(model, o, log, progress)
    return beer_lambert(model, o, log, progress)
