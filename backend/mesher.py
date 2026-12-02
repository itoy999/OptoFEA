"""Kısıtlı Delaunay üçgen ağ üretimi (Shewchuk Triangle)."""
import math

import numpy as np
import triangle

from . import doping as dop
from . import materials as matdb
from .geometry import bbox, clip_polygon_rect, clip_segment_rect, region_index

SQ3_4 = math.sqrt(3.0) / 4.0


def _fmt(a):
    s = f"{a:.15f}".rstrip("0")
    return s + "0" if s.endswith(".") else s


def domain_of(project):
    d = project["domain"]
    x0, x1 = sorted((float(d["x0"]), float(d["x1"])))
    y0, y1 = sorted((float(d["y0"]), float(d["y1"])))
    return x0, y0, x1, y1


def build_pslg(project):
    """Bölge çokgenleri + sınır çizgilerinden düzlemsel doğru grafiği (PSLG)."""
    x0, y0, x1, y1 = domain_of(project)
    scale = max(x1 - x0, y1 - y0)
    tol = 1e-9 * scale
    vmap, verts, segs = {}, [], set()

    def vid(p):
        key = (round(p[0] / tol), round(p[1] / tol))
        if key not in vmap:
            vmap[key] = len(verts)
            verts.append((float(p[0]), float(p[1])))
        return vmap[key]

    def add_seg(a, b):
        ia, ib = vid(a), vid(b)
        if ia != ib:
            segs.add((min(ia, ib), max(ia, ib)))

    corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    for i in range(4):
        add_seg(corners[i], corners[(i + 1) % 4])
    polys = []
    for r in project.get("regions", []):
        pts = r.get("points") or []
        poly = clip_polygon_rect(pts, x0, y0, x1, y1) if len(pts) >= 3 else None
        polys.append(poly)
        if poly is None:
            continue
        for i in range(len(poly)):
            add_seg(poly[i], poly[(i + 1) % len(poly)])
    for bc in project.get("bcs", []):
        pts = bc.get("points") or []
        for i in range(len(pts) - 1):
            c = clip_segment_rect(pts[i], pts[i + 1], x0, y0, x1, y1)
            if c is not None:
                add_seg(c[0], c[1])
    pslg = {"vertices": np.array(verts, float), "segments": np.array(sorted(segs), np.int32)}
    return pslg, polys


def region_categories(project, mats):
    cats = []
    for r in project.get("regions", []):
        m = matdb.get(mats, r.get("material", "Si"))
        cats.append(m["category"])
    return cats


def _tri_areas(V, T):
    X = V[T]
    return 0.5 * np.abs((X[:, 1, 0] - X[:, 0, 0]) * (X[:, 2, 1] - X[:, 0, 1]) -
                        (X[:, 1, 1] - X[:, 0, 1]) * (X[:, 2, 0] - X[:, 0, 0]))


def _refine(tri, maxarea, q):
    data = {"vertices": tri["vertices"], "triangles": tri["triangles"],
            "segments": tri["segments"], "triangle_max_area": np.asarray(maxarea, float)}
    return triangle.triangulate(data, f"rpq{q}a")


def _assign(tri, polys):
    V, T = tri["vertices"], tri["triangles"]
    return region_index(polys, V[T].mean(axis=1))


def generate(project, mats, kind="main", lam_min=None, ppw=10.0, max_nodes=150000, log=None):
    """Ağ üretir. kind='main' (elektrik/ısıl) veya 'optic' (dalga boyu çözünürlüklü).

    Dönüş: (vertices (N,2) µm, triangles (M,3), tri_region (M,), polys)
    """
    log = log or (lambda *a: None)
    ms = project.get("settings", {}).get("mesh", {})
    q = float(ms.get("minAngle", 28))
    q = min(max(q, 15.0), 33.0)
    x0, y0, x1, y1 = domain_of(project)
    span = max(x1 - x0, y1 - y0)
    h = float(ms.get("maxSize") or span / 40.0)
    h = min(max(h, span / 2000.0), span / 4.0)
    pslg, polys = build_pslg(project)
    regions = project.get("regions", [])

    if kind == "optic":
        lam_um = float(lam_min) * 1e-3
        # boşluk/hava için global boyut
        h_air = lam_um / ppw
        A0 = SQ3_4 * min(h, h_air) ** 2
        tri = triangle.triangulate(pslg, f"pq{q}a{_fmt(A0)}")
        hreg = []
        for r in regions:
            m = matdb.get(mats, r.get("material", "Si"))
            nabs = float(np.abs(matdb.refractive_index(m, lam_min)))
            nabs = min(max(nabs, 1.0), 4.5)
            hreg.append(min(h, lam_um / (ppw * nabs)))
        hreg = np.array(hreg + [min(h, h_air)])
        for _ in range(2):
            reg = _assign(tri, polys)
            amax = SQ3_4 * hreg[reg] ** 2
            areas = _tri_areas(tri["vertices"], tri["triangles"])
            if not (areas > amax * 1.05).any():
                break
            tri = _refine(tri, amax, q)
            if len(tri["vertices"]) > max_nodes:
                raise RuntimeError(
                    f"Optik ağ çok büyük ({len(tri['vertices'])} düğüm). Alanı küçültün, "
                    f"dalga boyu başına nokta sayısını azaltın veya Beer-Lambert modelini kullanın.")
        reg = _assign(tri, polys)
        log(f"Optik ağ: {len(tri['vertices'])} düğüm, {len(tri['triangles'])} üçgen")
        return tri["vertices"], tri["triangles"], reg, polys

    A0 = SQ3_4 * h * h
    tri = triangle.triangulate(pslg, f"pq{q}a{_fmt(A0)}")
    # bölgeye özel ağ boyutu
    hreg = []
    for r in regions:
        try:
            hs = float(r.get("meshSize") or 0)
        except (TypeError, ValueError):
            hs = 0
        hreg.append(min(hs, h) if hs > 0 else h)
    hreg = np.array(hreg + [h])
    reg = _assign(tri, polys)
    amax = SQ3_4 * hreg[reg] ** 2
    if (_tri_areas(tri["vertices"], tri["triangles"]) > amax * 1.05).any():
        tri = _refine(tri, amax, q)

    # katkı tabanlı uyarlamalı inceltme (eklem bölgeleri)
    cats = region_categories(project, mats)
    if ms.get("dopingRefine", True):
        levels = int(ms.get("refineLevels", 4))
        hmin = max(float(ms.get("minSize") or 0.002), span * 1e-5)
        amin = SQ3_4 * hmin * hmin
        for lev in range(levels):
            V, T = tri["vertices"], tri["triangles"]
            reg = _assign(tri, polys)
            f = np.zeros(T.shape)
            semi_any = False
            for k, r in enumerate(regions):
                if polys[k] is None or cats[k] != matdb.SEMI:
                    continue
                sel = reg == k
                if not sel.any():
                    continue
                semi_any = True
                pts = V[T[sel]].reshape(-1, 2)
                Nd, Na = dop.evaluate(r.get("doping"), pts[:, 0], pts[:, 1], bbox(polys[k]))
                net = (Nd - Na).reshape(-1, 3)
                f[sel] = np.arcsinh(net / 2e10) / math.log(10.0)
            if not semi_any:
                break
            rng = f.max(axis=1) - f.min(axis=1)
            areas = _tri_areas(V, T)
            need = (rng > 0.75) & (areas > 4 * amin)
            if not need.any():
                break
            amax = np.where(need, np.maximum(areas / 4.0, amin), -1.0)
            tri = _refine(tri, amax, q)
            if len(tri["vertices"]) > max_nodes:
                log("Uyarı: düğüm sınırına ulaşıldı, inceltme durduruldu.")
                break
    reg = _assign(tri, polys)
    log(f"Ağ: {len(tri['vertices'])} düğüm, {len(tri['triangles'])} üçgen")
    return tri["vertices"], tri["triangles"], reg, polys
