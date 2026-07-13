"""Minimal, polite NCBI E-utilities client (stdlib only).

Etiquette: <=3 requests/sec without an API key, identify tool+email, retry on
transient 429/5xx. Everything is cached on disk so reruns don't re-hit NCBI.
"""
from __future__ import annotations

import json
import os
import time
import urllib.parse
import urllib.request
import urllib.error
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "virdet"
# NCBI etiquette asks callers to identify with a real email. Set NCBI_EMAIL in
# your environment; the placeholder default is only a fallback.
EMAIL = os.environ.get("NCBI_EMAIL", "your-email@example.com")
API_KEY = os.environ.get("NCBI_API_KEY")  # optional; raises rate limit to 10/s

# Rate limiting: keep a floor gap between requests.
_MIN_GAP = 0.11 if API_KEY else 0.34
_last_call = [0.0]


def _throttle():
    now = time.monotonic()
    gap = now - _last_call[0]
    if gap < _MIN_GAP:
        time.sleep(_MIN_GAP - gap)
    _last_call[0] = time.monotonic()


def _common_params() -> dict:
    p = {"tool": TOOL, "email": EMAIL}
    if API_KEY:
        p["api_key"] = API_KEY
    return p


def _get(endpoint: str, params: dict, *, retries: int = 5, is_json: bool = False):
    params = {**_common_params(), **params}
    url = f"{EUTILS}/{endpoint}?" + urllib.parse.urlencode(params)
    last_err = None
    for attempt in range(retries):
        _throttle()
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                data = resp.read()
            return json.loads(data) if is_json else data.decode("utf-8", "replace")
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
            last_err = e
            code = getattr(e, "code", None)
            # 429/5xx are transient; back off. 400/404 are not.
            if code and code < 500 and code != 429:
                raise
            time.sleep(min(2 ** attempt, 20))
    raise RuntimeError(f"NCBI {endpoint} failed after {retries} tries: {last_err}")


def resolve_taxid(name: str) -> str | None:
    """Return the taxid for an organism name, or None if not found/ambiguous."""
    res = _get("esearch.fcgi",
               {"db": "taxonomy", "term": f'"{name}"[Scientific Name]',
                "retmode": "json"}, is_json=True)
    ids = res.get("esearchresult", {}).get("idlist", [])
    if len(ids) == 1:
        return ids[0]
    if not ids:
        # fall back to a looser match
        res = _get("esearch.fcgi",
                   {"db": "taxonomy", "term": name, "retmode": "json"}, is_json=True)
        ids = res.get("esearchresult", {}).get("idlist", [])
    return ids[0] if ids else None


def search_nuccore(taxid: str, *, cap: int, term_extra: str = "") -> list[str]:
    """Return up to `cap` nucleotide UIDs for a taxon (subtree)."""
    term = f"txid{taxid}[Organism:exp]"
    if term_extra:
        term += f" AND {term_extra}"
    res = _get("esearch.fcgi",
               {"db": "nuccore", "term": term, "retmax": str(cap),
                "retmode": "json", "sort": "SLEN"}, is_json=True)
    return res.get("esearchresult", {}).get("idlist", [])


def fetch_fasta(uids: list[str], *, batch: int = 200) -> str:
    """efetch FASTA for a list of UIDs, batched."""
    out = []
    for i in range(0, len(uids), batch):
        chunk = uids[i:i + batch]
        txt = _get("efetch.fcgi",
                   {"db": "nuccore", "id": ",".join(chunk),
                    "rettype": "fasta", "retmode": "text"})
        out.append(txt.strip("\n"))
    return "\n".join(out) + "\n"


class Cache:
    """Trivial file cache keyed by a string; stores text blobs."""

    def __init__(self, root: str | Path):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def get(self, key: str) -> str | None:
        p = self.root / key
        return p.read_text() if p.exists() else None

    def put(self, key: str, value: str):
        (self.root / key).write_text(value)
