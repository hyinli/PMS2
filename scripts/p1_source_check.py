"""Check reachability of P1 public data sources. Records HTTP status only."""
from __future__ import annotations

import json
import os
import ssl
import urllib.request
from datetime import datetime, timezone

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

URLS = {
    "TAURUS_GSE282122": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282122",
    "TAURUS_Zenodo_14007626": "https://zenodo.org/records/14007626",
    "PANGEA_DOI": "https://doi.org/10.1038/s41592-026-03295-4",
    "CellOntology_OBO": "http://purl.obolibrary.org/obo/cl.obo",
    "CELLxGENE": "https://cellxgene.cziscience.com/",
}


def check(url: str) -> dict:
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    req = urllib.request.Request(url, headers={"User-Agent": "WorkBuddy-P1-source-check/0.1"})
    try:
        with urllib.request.urlopen(req, timeout=20, context=ctx) as r:
            return {"status": "OK", "http": r.status, "final_url": r.geturl()}
    except Exception as e:
        return {"status": "FAIL", "error": f"{type(e).__name__}: {e}"}


def main():
    result = {
        "checked_at_utc": datetime.now(timezone.utc).isoformat(),
        "note": "HTTP reachability only; does not verify data license or file integrity.",
        "sources": {k: check(v) for k, v in URLS.items()},
    }
    path = os.path.join(OUT, "P1_source_check.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    print(f"Written: {path}")


if __name__ == "__main__":
    main()
