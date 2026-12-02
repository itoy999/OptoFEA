"""2B geometri yardımcıları: kırpma, çokgen içi testi, mesafe."""
import numpy as np


def polygon_area(pts):
    p = np.asarray(pts, float)
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def clip_polygon_rect(pts, x0, y0, x1, y1):
    """Sutherland-Hodgman ile çokgeni dikdörtgene kırpar. <3 nokta kalırsa None."""
    poly = [(float(p[0]), float(p[1])) for p in pts]

    def clip(poly, axis, val, keep_greater):
        out = []
        n = len(poly)
        for i in range(n):
            cur, prev = poly[i], poly[i - 1]
            ci = cur[axis] >= val if keep_greater else cur[axis] <= val
            pi_ = prev[axis] >= val if keep_greater else prev[axis] <= val
            if ci != pi_:
                t = (val - prev[axis]) / (cur[axis] - prev[axis])
                r = [prev[0] + t * (cur[0] - prev[0]), prev[1] + t * (cur[1] - prev[1])]
                r[axis] = val
                out.append((r[0], r[1]))
            if ci:
                out.append(cur)
        return out

    for axis, val, kg in ((0, x0, True), (0, x1, False), (1, y0, True), (1, y1, False)):
        if len(poly) < 3:
            return None
        poly = clip(poly, axis, val, kg)
    # ardışık tekrarları sil
    out = []
    for p in poly:
        if not out or abs(p[0] - out[-1][0]) > 1e-12 or abs(p[1] - out[-1][1]) > 1e-12:
            out.append(p)
    if len(out) > 1 and abs(out[0][0] - out[-1][0]) < 1e-12 and abs(out[0][1] - out[-1][1]) < 1e-12:
        out.pop()
    if len(out) < 3 or abs(polygon_area(out)) < 1e-14:
        return None
    return out


def clip_segment_rect(a, b, x0, y0, x1, y1):
    """Liang-Barsky doğru parçası kırpma. Dışarıda kalırsa None."""
    ax, ay = a
    dx, dy = b[0] - ax, b[1] - ay
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, ax - x0), (dx, x1 - ax), (-dy, ay - y0), (dy, y1 - ay)):
        if abs(p) < 1e-15:
            if q < 0:
                return None
            continue
        r = q / p
        if p < 0:
            t0 = max(t0, r)
        else:
            t1 = min(t1, r)
        if t0 > t1:
            return None
    return (ax + t0 * dx, ay + t0 * dy), (ax + t1 * dx, ay + t1 * dy)


def points_in_polygon(P, poly):
    """Çift-tek kuralı ile vektörel çokgen içi testi."""
    P = np.asarray(P, float)
    x, y = P[:, 0], P[:, 1]
    V = np.asarray(poly, float)
    inside = np.zeros(len(P), bool)
    n = len(V)
    for i in range(n):
        xi, yi = V[i]
        xj, yj = V[i - 1]
        if yi == yj:
            continue
        cond = (yi > y) != (yj > y)
        xint = (xj - xi) * (y - yi) / (yj - yi) + xi
        inside ^= cond & (x < xint)
    return inside


def region_index(polys, P):
    """Her nokta için en üstteki bölgenin indeksi (listede sonra gelen üstte). Yoksa -1."""
    P = np.asarray(P, float)
    res = np.full(len(P), -1, int)
    for k, poly in enumerate(polys):
        if poly is None:
            continue
        V = np.asarray(poly)
        bb = (P[:, 0] >= V[:, 0].min()) & (P[:, 0] <= V[:, 0].max()) & \
             (P[:, 1] >= V[:, 1].min()) & (P[:, 1] <= V[:, 1].max())
        if not bb.any():
            continue
        idx = np.nonzero(bb)[0]
        ins = points_in_polygon(P[idx], poly)
        res[idx[ins]] = k
    return res


def dist_to_polyline(P, pts):
    P = np.asarray(P, float)
    pts = np.asarray(pts, float)
    d = np.full(len(P), np.inf)
    for i in range(len(pts) - 1):
        a, b = pts[i], pts[i + 1]
        ab = b - a
        L2 = float(ab @ ab)
        if L2 < 1e-30:
            dd = np.hypot(P[:, 0] - a[0], P[:, 1] - a[1])
        else:
            t = np.clip(((P - a) @ ab) / L2, 0.0, 1.0)
            proj = a + t[:, None] * ab
            dd = np.hypot(P[:, 0] - proj[:, 0], P[:, 1] - proj[:, 1])
        d = np.minimum(d, dd)
    return d


def bbox(poly):
    V = np.asarray(poly, float)
    return float(V[:, 0].min()), float(V[:, 1].min()), float(V[:, 0].max()), float(V[:, 1].max())
