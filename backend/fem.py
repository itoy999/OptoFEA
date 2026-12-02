"""P1 (doğrusal) üçgen sonlu eleman geometrisi ve montaj yardımcıları."""
import numpy as np
import scipy.sparse as sp


class Geom:
    """Üçgen ağın geometrik büyüklükleri. Koordinatlar µm olarak verilir, cm'de saklanır."""

    def __init__(self, p_um, t):
        p_um = np.asarray(p_um, float)
        t = np.asarray(t, np.int64).copy()
        X = p_um[t]
        a2 = (X[:, 1, 0] - X[:, 0, 0]) * (X[:, 2, 1] - X[:, 0, 1]) - \
             (X[:, 1, 1] - X[:, 0, 1]) * (X[:, 2, 0] - X[:, 0, 0])
        neg = a2 < 0
        if neg.any():
            t[neg] = t[neg][:, [0, 2, 1]]
        self.p_um = p_um
        self.p = p_um * 1e-4
        self.t = t
        self.N = len(p_um)
        self.M = len(t)
        X = self.p[t]
        a2 = (X[:, 1, 0] - X[:, 0, 0]) * (X[:, 2, 1] - X[:, 0, 1]) - \
             (X[:, 1, 1] - X[:, 0, 1]) * (X[:, 2, 0] - X[:, 0, 0])
        a2 = np.maximum(a2, 1e-40)
        self.area = 0.5 * a2  # cm^2
        g = np.empty((self.M, 3, 2))
        cot = np.empty((self.M, 3))
        for k in range(3):
            a, b = (k + 1) % 3, (k + 2) % 3
            g[:, k, 0] = (X[:, a, 1] - X[:, b, 1]) / a2
            g[:, k, 1] = (X[:, b, 0] - X[:, a, 0]) / a2
            u = X[:, a] - X[:, k]
            v = X[:, b] - X[:, k]
            cot[:, k] = (u * v).sum(1) / a2
        self.grad = g  # 1/cm
        self.cot = cot
        pairs = np.stack([t[:, [1, 2]], t[:, [2, 0]], t[:, [0, 1]]], axis=1)  # kenar k: köşe k'nin karşısı
        ps = np.sort(pairs, axis=2).reshape(-1, 2)
        edges, inv = np.unique(ps, axis=0, return_inverse=True)
        self.edges = edges
        self.E = len(edges)
        self.tri_edge = inv.reshape(self.M, 3)
        d = self.p[edges[:, 1]] - self.p[edges[:, 0]]
        self.elen = np.hypot(d[:, 0], d[:, 1])  # cm
        self.edir = d / self.elen[:, None]
        self.centroid_um = p_um[t].mean(axis=1)

    # ------------------------------------------------------------------ montaj
    def stiffness(self, mask, coef, idx_map=None, n=None):
        """sum_t coef_t * int grad(phi_i).grad(phi_j) (2B'de boyutsuz)."""
        ti = np.nonzero(mask)[0]
        T = self.t[ti]
        G = self.grad[ti]
        c = np.broadcast_to(np.asarray(coef, float), (self.M,))[ti] * self.area[ti]
        Kloc = np.einsum("mid,mjd->mij", G, G) * c[:, None, None]
        rows = np.repeat(T, 3, axis=1).ravel()
        cols = np.tile(T, (1, 3)).ravel()
        if idx_map is not None:
            rows, cols = idx_map[rows], idx_map[cols]
        n = n or self.N
        return sp.coo_matrix((Kloc.ravel(), (rows, cols)), shape=(n, n)).tocsr()

    def mass(self, mask, coef, idx_map=None, n=None, lumped=False):
        ti = np.nonzero(mask)[0]
        T = self.t[ti]
        c = np.broadcast_to(np.asarray(coef), (self.M,))[ti] * self.area[ti]
        n = n or self.N
        if lumped:
            rows = T.ravel()
            vals = np.repeat(c / 3.0, 3)
            if idx_map is not None:
                rows = idx_map[rows]
            return sp.coo_matrix((vals, (rows, rows)), shape=(n, n)).tocsr()
        loc = np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], float) / 12.0
        Mloc = c[:, None, None] * loc[None]
        rows = np.repeat(T, 3, axis=1).ravel()
        cols = np.tile(T, (1, 3)).ravel()
        if idx_map is not None:
            rows, cols = idx_map[rows], idx_map[cols]
        return sp.coo_matrix((Mloc.ravel(), (rows, cols)), shape=(n, n)).tocsr()

    def node_volume(self, mask, coef=1.0):
        ti = np.nonzero(mask)[0]
        c = np.broadcast_to(np.asarray(coef, float), (self.M,))[ti] * self.area[ti] / 3.0
        return np.bincount(self.t[ti].ravel(), weights=np.repeat(c, 3), minlength=self.N)

    def node_average(self, mask, tri_vertex_vals):
        """Üçgen-köşe değerlerinin (M,3) hacim ağırlıklı düğüm ortalaması."""
        ti = np.nonzero(mask)[0]
        w = np.repeat(self.area[ti] / 3.0, 3)
        num = np.bincount(self.t[ti].ravel(), weights=w * np.asarray(tri_vertex_vals)[ti].ravel(),
                          minlength=self.N)
        den = np.bincount(self.t[ti].ravel(), weights=w, minlength=self.N)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)

    def node_average_tri(self, mask, tri_vals):
        return self.node_average(mask, np.repeat(np.asarray(tri_vals, float)[:, None], 3, axis=1))

    def edge_weights(self, mask, coef):
        """Kenar bağlaşım katsayıları: sum_t 0.5*cot(karşı açı)*coef_t."""
        ti = np.nonzero(mask)[0]
        c = np.broadcast_to(np.asarray(coef, float), (self.M,))[ti]
        w = 0.5 * self.cot[ti] * c[:, None]
        return np.bincount(self.tri_edge[ti].ravel(), weights=w.ravel(), minlength=self.E)

    def boundary_edges(self, mask):
        """Maskeli üçgen kümesinin sınır kenarları (indeksler)."""
        cnt = np.bincount(self.tri_edge[mask].ravel(), minlength=self.E)
        return np.nonzero(cnt == 1)[0]

    def tri_gradient(self, f):
        """Düğüm alanının üçgen başına gradyanı (birim/cm)."""
        f = np.nan_to_num(np.asarray(f, float))
        return np.einsum("mkd,mk->md", self.grad, f[self.t])

    def edge_mass_1d(self, edge_ids, coef=1.0):
        """1B kenar kütle matrisi bileşenleri (satır, sütun, değer), uzunluk cm."""
        e = self.edges[edge_ids]
        L = self.elen[edge_ids] * np.broadcast_to(np.asarray(coef), (len(edge_ids),))
        rows = np.concatenate([e[:, 0], e[:, 1], e[:, 0], e[:, 1]])
        cols = np.concatenate([e[:, 0], e[:, 1], e[:, 1], e[:, 0]])
        vals = np.concatenate([L / 3, L / 3, L / 6, L / 6])
        return rows, cols, vals
