"""Yerel HTTP sunucusu: statik arayüz dosyaları + JSON API."""
import base64
import json
import os
import sys
import time
import traceback
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

import numpy as np

from . import fieldtheory as ft
from . import materials as matdb
from . import response
from .simulation import Runner, mesh_preview

WEB_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "web")
MIME = {".html": "text/html; charset=utf-8", ".js": "application/javascript; charset=utf-8",
        ".css": "text/css; charset=utf-8", ".json": "application/json; charset=utf-8",
        ".svg": "image/svg+xml", ".png": "image/png", ".ico": "image/x-icon"}

RUNNER = Runner()


def b64f32(a):
    return base64.b64encode(np.ascontiguousarray(a, dtype=np.float32).tobytes()).decode("ascii")


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return f if np.isfinite(f) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    return o


def kspace(body):
    """Malzeme düzenleyicideki k-uzayı analizi: bant yapısı, etkileşimli DOS, saçılma hızları,
    spektral fonksiyon, μ(T,N), S(T), κ(T), Eg(T), BGN(N) ve türetilmiş makroskobik değerler."""
    mats = matdb.resolve(body.get("overrides"))
    key = body.get("key", "Si")
    if key not in mats:
        raise ValueError(f"Bilinmeyen malzeme: {key}")
    m = mats[key]
    if "ft" not in m:
        return {"key": key, "none": True}
    T = float(body.get("T", 300.0))
    N = float(body.get("N", 1e16))
    t0 = time.time()
    out = ft.analysis(m, T, N, ref=matdb.MATERIALS.get(key))
    prov = response.Provider(mats, {"physics": {"model": "field"}})
    r = prov.get(m)
    if m["category"] == matdb.SEMI:
        pins = {"n": r.pin_mun, "p": r.pin_mup}
        for kind, pin in pins.items():
            c = out[kind]
            for k in ("mob_T", "mob_T0", "mob_N"):
                c[k] = [v * pin for v in c[k]]
            c["mob"] *= pin
            if not r.amorph:
                c["kL_T"] = [v * r.pin_k for v in c["kL_T"]]
                c["kL_T0"] = [v * r.pin_k for v in c["kL_T0"]]
        out["pins"] = {"mun": r.pin_mun, "mup": r.pin_mup, "kth": r.pin_k}
        for kind in ("n", "p"):
            sp_ = out[kind]["spec"]
            A = np.asarray(sp_.pop("A"), np.float32)
            sp_["nE"], sp_["nk"] = int(A.shape[0]), int(A.shape[1])
            sp_["A"] = b64f32(A)
    out["derived"] = prov.derived(m, out["T"])
    out["ov"] = list(m.get("_ov", []))
    out["ftov"] = list(m.get("_ftov", []))
    out["elapsed"] = time.time() - t0
    return out


class Handler(BaseHTTPRequestHandler):
    server_version = "OptoFEA/1.0"

    def log_message(self, fmt, *args):  # yalnızca yavaş istekler ve hatalar yazılır
        pass

    def handle_one_request(self):
        t0 = time.time()
        try:
            super().handle_one_request()
        except (ConnectionResetError, ConnectionAbortedError, BrokenPipeError):
            print(f"[sunucu] bağlantı kesildi: {getattr(self, 'path', '?')}", flush=True)
            self.close_connection = True
            return
        dt = time.time() - t0
        if dt > 2.0:
            print(f"[sunucu] yavaş istek ({dt:.1f} s): {getattr(self, 'command', '')} {getattr(self, 'path', '?')}", flush=True)

    def _json(self, obj, code=200):
        body = json.dumps(_clean(obj), ensure_ascii=False).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self._write(body)

    def _write(self, data):
        # büyük yanıtları parça parça gönder (Windows'ta tek seferde büyük sendall kesilebiliyor)
        mv = memoryview(data)
        for i in range(0, len(mv), 65536):
            self.wfile.write(mv[i:i + 65536])
        self.wfile.flush()

    def _body(self):
        n = int(self.headers.get("Content-Length") or 0)
        return json.loads(self.rfile.read(n).decode("utf-8")) if n else {}

    def do_GET(self):
        u = urlparse(self.path)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        try:
            if u.path.startswith("/api/"):
                return self._api_get(u.path[5:], q)
            return self._static(u.path)
        except Exception as ex:  # noqa: BLE001
            traceback.print_exc()
            return self._json({"error": str(ex)}, 500)

    def do_POST(self):
        u = urlparse(self.path)
        try:
            body = self._body()
            return self._api_post(u.path[5:], body)
        except Exception as ex:  # noqa: BLE001
            traceback.print_exc()
            return self._json({"error": str(ex)}, 500)

    # ------------------------------------------------------------------ statik
    def _static(self, path):
        if path in ("", "/"):
            path = "/index.html"
        full = os.path.normpath(os.path.join(WEB_DIR, path.lstrip("/")))
        if not full.startswith(WEB_DIR) or not os.path.isfile(full):
            self.send_error(404)
            return
        ext = os.path.splitext(full)[1].lower()
        with open(full, "rb") as fh:
            data = fh.read()
        self.send_response(200)
        self.send_header("Content-Type", MIME.get(ext, "application/octet-stream"))
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-cache")
        self.end_headers()
        self._write(data)

    # ------------------------------------------------------------------ API
    def _api_get(self, name, q):
        if name == "materials":
            return self._json({"materials": matdb.public_list()})
        if name == "status":
            return self._json(RUNNER.status())
        res = RUNNER.result
        if name.startswith("result") and res is None:
            return self._json({"error": "Sonuç yok"}, 404)
        if name == "result/summary":
            return self._json(res.summary)
        if name == "result/field":
            key = q.get("key")
            if key not in res.fields:
                return self._json({"error": f"Alan yok: {key}"}, 404)
            snap = q.get("snap")
            r = res.raster(key, int(q.get("px", 520)), None if snap in (None, "") else int(snap))
            return self._json({"key": key, "nx": r["nx"], "ny": r["ny"], "min": r["min"],
                               "max": r["max"], "data": b64f32(r["values"]),
                               "domain": list(res.domain)})
        if name == "result/vectors":
            key = q.get("key")
            if key not in res.vecs:
                return self._json({"error": f"Vektör alanı yok: {key}"}, 404)
            return self._json(res.vectors(key, int(q.get("n", 30))))
        if name == "result/mesh":
            seg = res.mesh_edges()
            return self._json({"edges": b64f32(seg), "count": len(seg)})
        return self._json({"error": "Bilinmeyen istek"}, 404)

    def _api_post(self, name, body):
        if name == "simulate":
            RUNNER.start(body)
            return self._json({"ok": True})
        if name == "cancel":
            RUNNER.cancel()
            return self._json({"ok": True})
        if name == "mesh":
            out = mesh_preview(body)
            return self._json({"edges": b64f32(out["edges"]), "count": len(out["edges"]),
                               "nodes": out["nodes"], "triangles": out["triangles"],
                               "minAngle": out["minAngle"], "log": out["log"]})
        if name == "kspace":
            return self._json(kspace(body))
        if name == "result/linecut":
            res = RUNNER.result
            if res is None:
                return self._json({"error": "Sonuç yok"}, 404)
            return self._json(res.linecut(body["p0"], body["p1"], body.get("keys", []),
                                          int(body.get("n", 400))))
        return self._json({"error": "Bilinmeyen istek"}, 404)


def serve(port=8765, open_browser=True):
    httpd = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    url = f"http://127.0.0.1:{port}/"
    print(f"OptoFEA çalışıyor: {url}  (durdurmak için Ctrl+C)", flush=True)
    if open_browser:
        import webbrowser
        webbrowser.open(url)
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
