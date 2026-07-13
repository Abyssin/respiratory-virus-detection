#!/usr/bin/env python3
"""Between-pool contamination check via per-pool consensus diversity.

For each virus present in >=2 pools we build a per-pool consensus (map that
pool's reads for the virus to a single shared reference, then majority-call each
position via pileup — this smooths out ONT per-read error). Comparing consensus
sequences across pools then measures *between-pool* diversity:

  - near-identical consensus between two pools  -> candidate contamination /
    index hopping (the same molecules appear in both), because independent
    infections of a diverse virus (e.g. rhinovirus, 100+ types) should differ;
  - divergent consensus -> independent infections.

Consensus (not raw reads) is compared so ONT error does not masquerade as
between-pool diversity.

Output: results/contamination/<species>.tsv   pairwise identity + SNP matrix
        results/contamination/summary.tsv      flagged near-identical pairs
"""
from __future__ import annotations

import argparse
import gzip
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pysam

import mapping
import lca as lca_mod

ROOT = Path(__file__).resolve().parent.parent


def load_refs(fasta: Path) -> dict[str, str]:
    refs, acc, seq = {}, None, []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    refs[acc] = "".join(seq)
                acc = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip())
    if acc:
        refs[acc] = "".join(seq)
    return refs


def pool_name(path: Path) -> str:
    return path.name.split(".")[0]


def consensus(reads_fa: Path, ref_fa: Path, ref_name: str, ref_len: int,
              min_depth: int, threads: int = 4) -> np.ndarray:
    """Majority-base consensus array (bytes; 'N' where depth<min_depth)."""
    with tempfile.TemporaryDirectory() as td:
        sam = Path(td) / "a.sam"
        bam = Path(td) / "a.bam"
        with sam.open("w") as fh:
            subprocess.run(["minimap2", "-a", "-x", "map-ont", "-t", str(threads),
                            str(ref_fa), str(reads_fa)],
                           check=True, stdout=fh, stderr=subprocess.DEVNULL)
        pysam.sort("-o", str(bam), str(sam))
        pysam.index(str(bam))
        cons = np.full(ref_len, ord("N"), dtype=np.uint8)
        af = pysam.AlignmentFile(str(bam), "rb")
        for col in af.pileup(ref_name, min_base_quality=0, truncate=True):
            counts = Counter()
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip:
                    continue
                qp = pr.query_position
                if qp is None:
                    continue
                counts[pr.alignment.query_sequence[qp].upper()] += 1
            depth = sum(counts.values())
            if depth >= min_depth and counts:
                cons[col.reference_pos] = ord(counts.most_common(1)[0][0])
        af.close()
        return cons


def compare(a: np.ndarray, b: np.ndarray) -> tuple[float, int, int]:
    """Return (identity, snps, comparable_positions) over shared A/C/G/T sites."""
    N = ord("N")
    mask = (a != N) & (b != N)
    comp = int(mask.sum())
    if comp == 0:
        return float("nan"), 0, 0
    snps = int((a[mask] != b[mask]).sum())
    return 1.0 - snps / comp, snps, comp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pools", default=str(ROOT / "pools"))
    ap.add_argument("--refdb", default=str(ROOT / "refdb" / "refdb.fasta"))
    ap.add_argument("--taxonomy", default=str(ROOT / "refdb" / "taxonomy.tsv"))
    ap.add_argument("--workdir", default=str(ROOT / "work"))
    ap.add_argument("--outdir", default=str(ROOT / "results" / "contamination"))
    ap.add_argument("--margin", type=float, default=0.02)
    ap.add_argument("--cap", type=int, default=400, help="reads/consensus (subsample)")
    ap.add_argument("--min-reads", type=int, default=20, help="min reads for a consensus")
    ap.add_argument("--min-depth", type=int, default=3)
    ap.add_argument("--min-comparable", type=int, default=300,
                    help="min shared positions to trust a pool pair")
    ap.add_argument("--flag-identity", type=float, default=0.999,
                    help="between-pool identity above this = contamination candidate")
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    tax = lca_mod.Taxonomy(args.taxonomy)
    refs = load_refs(Path(args.refdb))
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)

    # pass 1: per pool, which reads are assigned to which species, + global ref votes
    want = defaultdict(lambda: defaultdict(list))   # species -> pool -> [read_ids]
    ref_votes = defaultdict(Counter)                # species -> Counter(best_ref)
    pools = sorted(Path(args.pools).glob("*.fasta.gz"))
    for pp in pools:
        pool = pool_name(pp)
        paf = Path(args.workdir) / f"{pool}.paf"
        if not paf.exists():
            print(f"[skip] no PAF for {pool}", file=sys.stderr); continue
        reads = mapping.group_by_read(mapping.parse_paf(paf))
        for c in lca_mod.call_all(reads, tax, margin=args.margin):
            if c.resolution != "species":
                continue
            ref_votes[c.taxon][c.best_ref] += 1
            lst = want[c.taxon][pool]
            if len(lst) < args.cap:
                lst.append(c.qname)
    # species present in >=2 pools with enough reads
    targets = {sp: {pl: ids for pl, ids in pools_ids.items()
                    if len(ids) >= args.min_reads}
               for sp, pools_ids in want.items()}
    targets = {sp: d for sp, d in targets.items() if len(d) >= 2}
    if not targets:
        print("No virus present in >=2 pools with enough reads.", file=sys.stderr)
        return

    # pass 2: pull the needed read sequences from each pool FASTA (one stream each)
    needed_by_pool = defaultdict(set)
    for sp, d in targets.items():
        for pl, ids in d.items():
            needed_by_pool[pl].update(ids)
    seqs = defaultdict(dict)   # pool -> id -> seq
    for pp in pools:
        pool = pool_name(pp)
        need = needed_by_pool.get(pool)
        if not need:
            continue
        cur = None
        with gzip.open(pp, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    rid = line[1:].split()[0]
                    cur = rid if rid in need else None
                elif cur:
                    seqs[pool][cur] = seqs[pool].get(cur, "") + line.strip()

    # pass 3: build consensus per (species, pool) on a shared reference
    summary_rows = []
    with tempfile.TemporaryDirectory() as td:
        for sp, d in sorted(targets.items()):
            common_ref = ref_votes[sp].most_common(1)[0][0]
            ref_len = tax.length.get(common_ref, len(refs.get(common_ref, "")))
            if common_ref not in refs or not ref_len:
                continue
            ref_fa = Path(td) / "ref.fa"
            ref_fa.write_text(f">{common_ref}\n{refs[common_ref]}\n")
            cons = {}
            for pl, ids in sorted(d.items()):
                rf = Path(td) / "reads.fa"
                with rf.open("w") as fh:
                    for rid in ids:
                        s = seqs[pl].get(rid)
                        if s:
                            fh.write(f">{rid}\n{s}\n")
                cons[pl] = consensus(rf, ref_fa, common_ref, ref_len,
                                     args.min_depth, args.threads)

            # pairwise compare
            plist = sorted(cons)
            mat = outdir / f"{sp.replace(' ', '_')}.tsv"
            with mat.open("w") as fh:
                fh.write(f"# {sp}  ref={common_ref} len={ref_len}\n")
                fh.write("pool_a\tpool_b\tidentity\tsnps\tcomparable\n")
                for i in range(len(plist)):
                    for j in range(i + 1, len(plist)):
                        pa, pb = plist[i], plist[j]
                        ident, snps, comp = compare(cons[pa], cons[pb])
                        fh.write(f"{pa}\t{pb}\t{ident:.5f}\t{snps}\t{comp}\n")
                        flag = (comp >= args.min_comparable and ident == ident
                                and ident >= args.flag_identity)
                        if comp >= args.min_comparable and ident == ident:
                            summary_rows.append((sp, pa, pb, ident, snps, comp, flag))
            print(f"[ok] {sp:24s} ref={common_ref} pools={len(plist)}", file=sys.stderr)

    # summary of flagged pairs
    summ = outdir / "summary.tsv"
    with summ.open("w") as fh:
        fh.write("species\tpool_a\tpool_b\tidentity\tsnps\tcomparable\tcontam_candidate\n")
        for sp, pa, pb, ident, snps, comp, flag in sorted(
                summary_rows, key=lambda r: -r[3]):
            fh.write(f"{sp}\t{pa}\t{pb}\t{ident:.5f}\t{snps}\t{comp}\t"
                     f"{'YES' if flag else 'no'}\n")
    n_flag = sum(1 for r in summary_rows if r[6])
    print(f"\nWrote {summ}  ({len(summary_rows)} pool-pairs, {n_flag} contamination "
          f"candidates at identity>={args.flag_identity})", file=sys.stderr)


if __name__ == "__main__":
    main()
