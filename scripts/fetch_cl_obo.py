"""Download cl.obo from GitHub raw mirror with verified parallel byte ranges."""
from __future__ import annotations

import hashlib
import os
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

URL = "https://raw.githubusercontent.com/obophenotype/cell-ontology/master/cl.obo"
TOTAL = 19_846_560
N = 16
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "data", "raw", "CellOntology", "cl.obo")
CHUNK = TOTAL // N


def fetch(i: int) -> tuple[int, bytes]:
    s = i * CHUNK
    e = s + CHUNK - 1 if i < N - 1 else TOTAL - 1
    for attempt in range(5):
        try:
            req = urllib.request.Request(URL, headers={"User-Agent": "P1/1.0", "Range": f"bytes={s}-{e}"})
            with urllib.request.urlopen(req, timeout=90) as r:
                data = r.read()
            if len(data) == e - s + 1:
                return i, data
        except Exception:
            pass
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"chunk {i} failed after 5 attempts")


def main():
    parts = {}
    with ThreadPoolExecutor(max_workers=N) as ex:
        for i, data in ex.map(fetch, range(N)):
            parts[i] = data
            print(f"chunk {i:02d}: {len(data)} bytes")
    blob = b"".join(parts[i] for i in range(N))
    assert len(blob) == TOTAL, (len(blob), TOTAL)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "wb") as fh:
        fh.write(blob)
    text = blob.decode("utf-8", errors="replace")
    print("bytes", len(blob))
    print("sha256", hashlib.sha256(blob).hexdigest())
    print("n_terms", text.count("[Term]"))
    print("tail", repr(text[-80:]))


if __name__ == "__main__":
    main()
