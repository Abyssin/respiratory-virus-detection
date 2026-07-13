#!/usr/bin/env python3
"""Build the flu/RSV typing panels from NCBI (cached).

Pulls a few reference sequences per subtype (see refdb/typing_panel.tsv), writes
one FASTA per typed-species group plus a metadata table mapping seqid -> (group,
axis, type). The typing engine (typing.py) maps a virus's reads against the
matching group panel and assigns each read to a type by best hit.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import ncbi

ROOT = Path(__file__).resolve().parent.parent


def safe(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")


def read_fasta(text: str):
    acc, seq = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if acc:
                yield acc, "".join(seq)
            acc = line[1:].split()[0]
            seq = []
        elif line:
            seq.append(line.strip())
    if acc:
        yield acc, "".join(seq)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", default=str(ROOT / "refdb" / "typing_panel.tsv"))
    ap.add_argument("--outdir", default=str(ROOT / "refdb" / "typing"))
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cache = ncbi.Cache(outdir / "cache")

    rows = []
    for line in Path(args.panel).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        group, axis, typ, cap, query = line.split("\t")
        rows.append((group, axis, typ, int(cap), query))

    meta = outdir / "typing_meta.tsv"
    meta_fh = meta.open("w")
    meta_fh.write("seqid\tgroup\taxis\ttype\tlength\n")
    group_fh: dict[str, object] = {}
    seen = set()
    counts = {}

    for group, axis, typ, cap, query in rows:
        key = f"{safe(group)}_{axis}_{typ}"
        raw = cache.get(key + ".fa")
        if raw is None:
            uids = ncbi._get("esearch.fcgi",
                             {"db": "nuccore", "term": query, "retmax": str(cap),
                              "retmode": "json", "sort": "SLEN"}, is_json=True)
            ids = uids.get("esearchresult", {}).get("idlist", [])
            raw = ncbi.fetch_fasta(ids) if ids else ""
            cache.put(key + ".fa", raw)
        recs = list(read_fasta(raw))
        gfa = group_fh.get(group)
        if gfa is None:
            gfa = (outdir / f"{safe(group)}.fasta").open("w")
            group_fh[group] = gfa
        n = 0
        for acc, seq in recs:
            if acc in seen or not seq:
                continue
            seen.add(acc)
            gfa.write(f">{acc}\n{seq}\n")
            meta_fh.write(f"{acc}\t{group}\t{axis}\t{typ}\t{len(seq)}\n")
            n += 1
        counts[(group, axis, typ)] = n
        print(f"[ok] {group:22s} {axis:8s} {typ:10s} pulled={len(recs):3d} kept={n:3d}",
              file=sys.stderr)

    for fh in group_fh.values():
        fh.close()
    meta_fh.close()
    print(f"\nTyping panels written under {outdir}", file=sys.stderr)


if __name__ == "__main__":
    main()
