"""Isı denklemi: rho*cp(T) dT/dt - div(k(T,N) grad T) = Q  (P1 FEM, kararlı veya geçici).

Sınır koşulları: sabit sıcaklık (Dirichlet), konveksiyon (Robin), ısı akısı (Neumann),
varsayılan adyabatik. Kenarlar (üst/alt/sol/sağ) ve kullanıcı çizgileriyle tanımlanır.
Sıcaklığa bağlı iletkenlik (k-uzayı fonon öz-enerjisinden κ(T,N)) kararlı halde Picard
iterasyonuyla, geçici çözümde yarı-örtük (katsayılar T değiştikçe yenilenir) ele alınır.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.sparse.csgraph import connected_components

from .geometry import dist_to_polyline

SIDES = ("top", "bottom", "left", "right")


def _bc_kind(b):
    return (b or {}).get("kind", "adiabatic")


def solve(model, settings, Q_node, log=print, progress=None, cancel=None, kfun=None, cfun=None,
          T_init=None, quiet=False):
    """Q_node: düğüm başına ısı kaynağı (W/cm, birim derinlik).
    kfun(T_tri) -> κ üçgen dizisi (W/cm·K), cfun(T_tri) -> ρc_p üçgen dizisi (J/cm³·K): verilirse
    sıcaklığa bağlı katsayılar kullanılır. T_init: başlangıç düğüm sıcaklıkları (tam ağ)."""
    progress = progress or (lambda f, m="": None)
    cancel = cancel or (lambda: False)
    g = model.geom
    th = settings.get("thermal", {})
    Tamb = float(settings.get("T", 300.0))
    act = model.cat_t > 0
    if not act.any():
        raise RuntimeError("Isıl analiz için malzeme bölgesi yok.")
    M = g.M
    kth = np.zeros(M)
    rcp = np.zeros(M)
    qv = np.zeros(M)
    for k, m in enumerate(model.reg_mat):
        sel = model.reg_t == k
        kth[sel] = float(m.get("kth", 0.01))
        rcp[sel] = float(m.get("rho", 1.0)) * float(m.get("cp", 1.0))
        try:
            qv[sel] = float(model.project["regions"][k].get("heat") or 0.0)
        except (TypeError, ValueError):
            pass
    nodes = np.unique(g.t[act])
    n = len(nodes)
    idx = np.full(g.N, -1)
    idx[nodes] = np.arange(n)
    Cap = g.node_volume(act, rcp)[nodes]  # J/(cm K) -> düğüm ısı kapasitesi
    F = Q_node[nodes].copy() + g.node_volume(act, qv)[nodes]
    P_total = float(F.sum())

    be = g.boundary_edges(act)
    ev = g.p_um[g.edges[be]]
    x0, y0, x1, y1 = model.domain
    tol = 1e-6 * max(x1 - x0, y1 - y0)
    # dış yüzey normaline göre sınıflandırma (y aşağı doğru): üst yüzeylerin normali -y
    edge_tri = np.full(g.E, -1)
    ai = np.nonzero(act)[0]
    for k in range(3):
        edge_tri[g.tri_edge[ai, k]] = ai
    tb = edge_tri[be]
    opp = np.zeros((len(be), 2))
    for k in range(3):
        on_k = g.tri_edge[tb, k] == be
        opp[on_k] = g.p_um[g.t[tb[on_k], k]]
    d = ev[:, 1] - ev[:, 0]
    nrm = np.stack([d[:, 1], -d[:, 0]], axis=1)
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-30)[:, None]
    mid = ev.mean(axis=1)
    flip = ((mid - opp) * nrm).sum(axis=1) < 0
    nrm[flip] *= -1
    side_mask = {"top": nrm[:, 1] < -0.7, "bottom": nrm[:, 1] > 0.7,
                 "left": nrm[:, 0] < -0.7, "right": nrm[:, 0] > 0.7}
    groups = []  # (kind, params, edge ids, extra dirichlet nodes)
    sides = th.get("sides", {})
    for s in SIDES:
        b = sides.get(s) or {}
        if _bc_kind(b) != "adiabatic":
            groups.append((_bc_kind(b), b, be[side_mask[s]], np.zeros(0, int), s))
    for bc in model.project.get("bcs", []):
        b = bc.get("thermal") or {}
        if _bc_kind(b) == "adiabatic":
            continue
        pts = bc.get("points") or []
        if len(pts) < 2:
            continue
        d0 = dist_to_polyline(ev[:, 0], pts)
        d1 = dist_to_polyline(ev[:, 1], pts)
        sel = be[(d0 < tol * 10) & (d1 < tol * 10)]
        extra = np.zeros(0, int)
        if _bc_kind(b) == "temperature":
            dn = dist_to_polyline(g.p_um[nodes], pts)
            extra = nodes[dn < tol * 10]
        groups.append((_bc_kind(b), b, sel, extra, bc.get("name", "çizgi")))

    fixed = np.zeros(n, bool)
    Tfix = np.full(n, Tamb)
    has_sink = False
    Kb = sp.csr_matrix((n, n))
    for kind, b, eids, extra, name in groups:
        if len(eids) == 0 and len(extra) == 0:
            if not quiet:
                log(f"Uyarı: '{name}' ısıl sınır koşulu hiçbir sınır kenarına denk gelmedi.")
            continue
        if kind == "temperature":
            T = float(b.get("T", Tamb))
            nn = np.unique(np.concatenate([g.edges[eids].ravel(), extra]))
            fixed[idx[nn]] = True
            Tfix[idx[nn]] = T
            has_sink = True
        elif kind == "convection":
            h = float(b.get("h", 10.0)) * 1e-4  # W/m^2K -> W/cm^2K
            Tinf = float(b.get("Tinf", Tamb))
            r, c, v = g.edge_mass_1d(eids, h)
            Kb = Kb + sp.coo_matrix((v, (idx[r], idx[c])), shape=(n, n)).tocsr()
            L = g.elen[eids]
            e = g.edges[eids]
            F += np.bincount(idx[e[:, 0]], h * Tinf * L / 2, n) + np.bincount(idx[e[:, 1]], h * Tinf * L / 2, n)
            has_sink = has_sink or h > 0
        elif kind == "flux":
            qf = float(b.get("q", 0.0))  # W/cm^2, içeri doğru pozitif
            L = g.elen[eids]
            e = g.edges[eids]
            F += np.bincount(idx[e[:, 0]], qf * L / 2, n) + np.bincount(idx[e[:, 1]], qf * L / 2, n)
            P_total += float(qf * L.sum())

    def tri_T(Tn):
        full = np.full(g.N, Tamb)
        full[nodes] = Tn
        return full[g.t].mean(axis=1)

    def kmat(kt):
        return (g.stiffness(act, kt, idx_map=idx, n=n) + Kb).tocsr()

    K = kmat(kth)

    # ısı çıkışı olmayan bağımsız parçalar
    ncomp, lab = connected_components(K, directed=False)
    if ncomp > 1 or not has_sink:
        rowsum = np.asarray(K.sum(axis=1)).ravel()
        kd = np.abs(K.diagonal())
        for cidx in range(ncomp):
            sel = lab == cidx
            if fixed[sel].any() or (rowsum[sel] > 1e-9 * kd[sel].max()).any():
                continue
            if th.get("mode", "steady") == "steady":
                first = np.nonzero(sel)[0][0]
                fixed[first] = True
                Tfix[first] = Tamb
                if not quiet:
                    log("Uyarı: ısı çıkışı olmayan bir bölge bulundu; bir noktası ortam sıcaklığına "
                        "sabitlendi. Sabit sıcaklık veya konveksiyon sınır koşulu ekleyin.")

    free = ~fixed
    mode = th.get("mode", "steady")
    T = np.full(n, Tamb)
    if T_init is not None:
        Ti = np.asarray(T_init, float)[nodes]
        T = np.where(np.isfinite(Ti), Ti, Tamb)
    T[fixed] = Tfix[fixed]
    series = []
    snaps = []
    picard = 0
    if mode == "transient":
        t_end = float(th.get("time", 1e-3))
        steps = int(max(1, min(int(th.get("steps", 50)), 2000)))
        dt = t_end / steps
        nsnap = min(steps, 40)
        snap_at = set(np.unique(np.linspace(1, steps, nsnap).round().astype(int)).tolist())
        T_fact = None
        lu = Afx = None
        series.append({"t": 0.0, "Tmax": float(T.max()), "Tavg": float(np.average(T, weights=Cap))})
        for k in range(1, steps + 1):
            if cancel():
                raise RuntimeError("Kullanıcı tarafından durduruldu")
            # yarı-örtük: katsayılar, son çarpanlamadan bu yana T > 2 K değiştiyse yenilenir
            if lu is None or ((kfun is not None or cfun is not None)
                              and float(np.max(np.abs(T - T_fact))) > 2.0):
                if kfun is not None:
                    kth = np.where(act, kfun(tri_T(T)), kth)
                if cfun is not None:
                    Cap = g.node_volume(act, np.where(act, cfun(tri_T(T)), rcp))[nodes]
                A = (sp.diags(Cap / dt) + kmat(kth)).tocsr()
                lu = spla.splu(A[free][:, free].tocsc())
                Afx = A[free][:, fixed]
                T_fact = T.copy()
                picard += 1
            rhs = Cap / dt * T + F
            T_new = T.copy()
            T_new[free] = lu.solve(rhs[free] - Afx @ Tfix[fixed])
            T = T_new
            series.append({"t": k * dt, "Tmax": float(T.max()),
                           "Tavg": float(np.average(T, weights=Cap))})
            if k in snap_at:
                full = np.full(g.N, np.nan)
                full[nodes] = T
                snaps.append({"t": k * dt, "T": full})
            if k % max(1, steps // 50) == 0:
                progress(k / steps, f"Geçici ısıl çözüm t={k * dt:.3g} s")
    else:
        # kararlı hal: κ(T) için Picard iterasyonu
        nit = 40 if kfun is not None else 1
        for it in range(nit):
            if cancel():
                raise RuntimeError("Kullanıcı tarafından durduruldu")
            if kfun is not None:
                kth = np.where(act, kfun(tri_T(T)), kth)
            K = kmat(kth)
            Kff = K[free][:, free].tocsc()
            Kfx = K[free][:, fixed]
            T_new = T.copy()
            T_new[free] = spla.spsolve(Kff, F[free] - Kfx @ Tfix[fixed])
            dT = float(np.max(np.abs(T_new - T)))
            T = T_new
            picard = it + 1
            if dT < 1e-4 * max(1.0, float(np.max(np.abs(T - Tamb)))) or dT < 1e-6:
                break
        progress(1.0, "Kararlı ısıl çözüm")
    Tfull = np.full(g.N, np.nan)
    Tfull[nodes] = T
    if kfun is not None:
        kth = np.where(act, kfun(tri_T(T)), kth)
    qflux = -g.tri_gradient(np.nan_to_num(Tfull)) * kth[:, None]  # W/cm^2
    qflux[~act] = np.nan
    vol = g.node_volume(act)
    Qdens = np.full(g.N, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        Qdens[nodes] = (Q_node[nodes] + g.node_volume(act, qv)[nodes]) / vol[nodes]
    if not quiet:
        log(f"Isıl: Tmax = {np.nanmax(Tfull):.2f} K, Tmin = {np.nanmin(Tfull):.2f} K, "
            f"toplam ısı = {P_total:.4g} W/cm"
            + (f" (κ(T) Picard: {picard} iterasyon)" if kfun is not None and mode != "transient" else ""))
    return {"T": Tfull, "qx": qflux[:, 0], "qy": qflux[:, 1], "Q": Qdens,
            "series": series, "snapshots": snaps, "P_total": P_total,
            "Tmax": float(np.nanmax(Tfull)), "mask": act, "kth": np.where(act, kth, np.nan),
            "picard": picard}
