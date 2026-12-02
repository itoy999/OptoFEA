"""OptoFEA başlatıcı:  python app.py  [--port 8765] [--no-browser]"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for _s in (sys.stdout, sys.stderr):  # konsol kodlaması Türkçe karakterleri desteklemezse çökmesin
    try:
        _s.reconfigure(errors="replace", line_buffering=True)
    except Exception:  # noqa: BLE001
        pass

from backend.server import serve  # noqa: E402

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="OptoFEA - 2B optoelektronik FEM simülatörü")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args()
    serve(a.port, not a.no_browser)
