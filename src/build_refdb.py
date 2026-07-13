#!/usr/bin/env python3
"""Build the curated respiratory reference DB.

For each panel row:
  1. resolve organism name -> taxid
  2. pull RefSeq records (backbone) + a capped GenBank set (cached on disk)
  3. cluster with MMseqs2, keep centroids (RefSeq records are always retained
     so coordinate anchors survive)
  4. append to combined FASTA and record taxonomy provenance per sequence

Outputs:
  refdb/refdb.fasta       clustered sequences (minimap2 target)
  refdb/taxonomy.tsv      seqid -> role, group, species, taxid, is_refseq, segment, length
  refdb/build_report.tsv  per-taxon counts (pulled / kept)
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

import ncbi
from lca import length_suspect

ROOT = Path(__file__).resolve().parent.parent
FLU_GENE_SEGMENT = {
    "pb2": 1, "pb1": 2, "pa": 3, "ha": 4, "hemagglutinin": 4,
    "np": 5, "nucleoprotein": 5, "na": 6, "neuraminidase": 6,
    "mp": 7, "matrix": 7, "m1": 7, "m2": 7, "ns": 8, "nonstructural": 8, "ns1": 8,
}


def parse_segment(defline: str) -> str:
    """Best-effort flu segment label from a FASTA defline; '' if none."""
    low = defline.lower()
    m = re.search(r"segment\s+(\d)", low)
    if m:
        return f"seg{m.group(1)}"
    for gene, seg in FLU_GENE_SEGMENT.items():
        if re.search(rf"\b{re.escape(gene)}\b", low):
            return f"seg{seg}"
    return ""


def read_fasta(text: str):
    """Yield (accession, full_defline, seq)."""
    acc, defline, seq = None, None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if acc is not None:
                yield acc, defline, "".join(seq)
            defline = line[1:].strip()
            acc = defline.split()[0]
            seq = []
        elif line:
            seq.append(line.strip())
    if acc is not None:
        yield acc, defline, "".join(seq)


def safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def cluster(in_fasta: Path, out_prefix: Path, min_id: float, cov: float) -> Path:
    """Run mmseqs easy-cluster; return path to representative-seq FASTA."""
    tmp = out_prefix.parent / f"{out_prefix.name}_tmp"
    subprocess.run(
        ["mmseqs", "easy-cluster", str(in_fasta), str(out_prefix), str(tmp),
         "--min-seq-id", str(min_id), "-c", str(cov), "--cov-mode", "1",
         "-v", "1"],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT,
    )
    return out_prefix.with_name(out_prefix.name + "_rep_seq.fasta")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", default=str(ROOT / "refdb" / "panel.tsv"))
    ap.add_argument("--outdir", default=str(ROOT / "refdb"))
    ap.add_argument("--min-id", type=float, default=0.97,
                    help="MMseqs2 clustering identity")
    ap.add_argument("--cov", type=float, default=0.90)
    ap.add_argument("--min-len", type=int, default=500)
    ap.add_argument("--only", default="", help="substring filter on organism (debug)")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    raw_dir = outdir / "raw"
    clust_dir = outdir / "clust"
    for d in (raw_dir, clust_dir):
        d.mkdir(parents=True, exist_ok=True)
    cache = ncbi.Cache(outdir / "cache")

    rows = []
    for line in Path(args.panel).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        role, group, organism, cap = line.split("\t")
        rows.append((role, group, organism, int(cap)))

    combined = outdir / "refdb.fasta"
    tax = outdir / "taxonomy.tsv"
    report = outdir / "build_report.tsv"

    fa_out = combined.open("w")
    tax_out = tax.open("w")
    tax_out.write("seqid\trole\tgroup\tspecies\ttaxid\tis_refseq\tsegment\tlength\n")
    rep_out = report.open("w")
    rep_out.write("organism\ttaxid\trole\tpulled\tkept\n")

    seen_ids = set()
    for role, group, organism, cap in rows:
        if args.only and args.only.lower() not in organism.lower():
            continue
        taxid = cache.get(f"taxid_{safe(organism)}")
        if taxid is None:
            taxid = ncbi.resolve_taxid(organism)
            cache.put(f"taxid_{safe(organism)}", taxid or "")
        if not taxid:
            print(f"[warn] no taxid for {organism!r}; skipping", file=sys.stderr)
            rep_out.write(f"{organism}\tNA\t{role}\t0\t0\n")
            continue

        raw_key = f"fasta_{safe(organism)}.fa"
        raw_text = cache.get(raw_key)
        if raw_text is None:
            refseq_uids = ncbi.search_nuccore(
                taxid, cap=60, term_extra="srcdb_refseq[PROP]")
            gb_uids = ncbi.search_nuccore(
                taxid, cap=cap,
                term_extra=f"{args.min_len}:2500000[SLEN] NOT srcdb_refseq[PROP]")
            # refseq first so it wins de-dup; keep order, unique
            uids, s = [], set()
            for u in refseq_uids + gb_uids:
                if u not in s:
                    s.add(u); uids.append(u)
            raw_text = ncbi.fetch_fasta(uids) if uids else ""
            cache.put(raw_key, raw_text)
            refseq_set = set(refseq_uids)
        else:
            refseq_set = None  # cached; recover refseq flag from defline below

        recs = list(read_fasta(raw_text))
        recs = [r for r in recs if len(r[2]) >= args.min_len]
        if not recs:
            print(f"[warn] no seqs for {organism} (taxid {taxid})", file=sys.stderr)
            rep_out.write(f"{organism}\t{taxid}\t{role}\t0\t0\n")
            continue

        # RefSeq accessions look like XX_###### (two letters, underscore).
        def is_refseq(acc: str) -> bool:
            return bool(re.match(r"^[A-Z]{2}_\d", acc))

        raw_fa = raw_dir / f"{safe(organism)}.fasta"
        with raw_fa.open("w") as fh:
            for acc, defline, seq in recs:
                fh.write(f">{acc} {defline}\n{seq}\n")

        # cluster to centroids
        kept_accs = set()
        if len(recs) > 1:
            try:
                rep_fa = cluster(raw_fa, clust_dir / safe(organism),
                                 args.min_id, args.cov)
                kept_accs = {acc for acc, _, _ in read_fasta(rep_fa.read_text())}
            except subprocess.CalledProcessError as e:
                print(f"[warn] cluster failed for {organism}: {e}; keeping all",
                      file=sys.stderr)
                kept_accs = {acc for acc, _, _ in recs}
        else:
            kept_accs = {recs[0][0]}
        # always keep RefSeq anchors
        kept_accs |= {acc for acc, _, _ in recs if is_refseq(acc)}

        # Reference length-QC is applied at the LCA stage (lca.Taxonomy.bad),
        # NOT here: keeping every clustered record in the FASTA means the index
        # stays consistent with any previously-computed alignments, and the
        # length filter (which flags mislabeled/chimeric NCBI records that would
        # corrupt LCA) is enforced when reads are assigned. `length_suspect` is
        # imported so the flagged count can be reported below.
        n_suspect = 0
        kept = 0
        for acc, defline, seq in recs:
            if acc not in kept_accs or acc in seen_ids:
                continue
            if length_suspect(group, len(seq)) and not is_refseq(acc):
                n_suspect += 1
            seen_ids.add(acc)
            seg = parse_segment(defline) if group == "influenza" else ""
            fa_out.write(f">{acc}\n{seq}\n")
            tax_out.write(f"{acc}\t{role}\t{group}\t{organism}\t{taxid}\t"
                          f"{int(is_refseq(acc))}\t{seg}\t{len(seq)}\n")
            kept += 1
        rep_out.write(f"{organism}\t{taxid}\t{role}\t{len(recs)}\t{kept}\n")
        sflag = f" qc-flagged={n_suspect}" if n_suspect else ""
        print(f"[ok] {organism:52s} taxid={taxid:>8} pulled={len(recs):4d} "
              f"kept={kept:4d}{sflag}", file=sys.stderr)

    fa_out.close(); tax_out.close(); rep_out.close()
    print(f"\nDB written: {combined}", file=sys.stderr)


if __name__ == "__main__":
    main()
