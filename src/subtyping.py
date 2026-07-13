#!/usr/bin/env python3
"""Sub-species typing for flu / RSV by mapping reads to a curated typed panel.

LCA resolves to species (the floor). For viruses that matter below species we
type instead: map the virus's reads against a small panel of typed references
and assign each read to a type by best hit (with a co-optimal margin). Flu is
per-segment, so HA reads set the H type and NA reads the N type; the call is
H<x>N<y>. RSV / flu-B use a single lineage axis.

Usage:
  subtyping.py --selftest         validate the engine on the panels themselves
  subtyping.py                    type any flu/RSV detected in the pools
"""
from __future__ import annotations

import argparse
import gzip
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import mapping
import lca as lca_mod

ROOT = Path(__file__).resolve().parent.parent


class TypingPanel:
    def __init__(self, group: str, panel_dir: Path):
        self.group = group
        self.axis: dict[str, str] = {}   # seqid -> axis
        self.type: dict[str, str] = {}   # seqid -> type
        safe = "".join(c if c.isalnum() else "_" for c in group).strip("_")
        self.fasta = panel_dir / f"{safe}.fasta"
        for line in (panel_dir / "typing_meta.tsv").read_text().splitlines()[1:]:
            seqid, g, axis, typ, length = line.split("\t")
            if g == group:
                self.axis[seqid] = axis
                self.type[seqid] = typ
        self.index = None
        if self.fasta.exists():
            self.index = mapping.build_index(
                self.fasta, panel_dir / f"{safe}.mmi")

    @property
    def axes(self) -> list[str]:
        return sorted(set(self.axis.values()))

    def type_reads(self, reads_fa: Path, *, margin: float = 0.02,
                   min_support: int = 3, threads: int = 4) -> dict:
        """Map reads to the panel; assign each to a type by best hit."""
        with tempfile.TemporaryDirectory() as td:
            paf = Path(td) / "t.paf"
            mapping.run_minimap2(self.index, reads_fa, paf, threads=threads,
                                 n_secondary=20, p_ratio=0.8)
            reads = mapping.group_by_read(mapping.parse_paf(paf))

        # per read: best hit -> (axis, type); co-optimal across types -> ambiguous
        axis_counts: dict[str, Counter] = defaultdict(Counter)
        n_typed = 0
        for alns in reads.values():
            best = max(alns, key=lambda a: a.score)
            thresh = best.score * (1.0 - margin)
            coopt = [a for a in alns if a.score >= thresh]
            axis = self.axis.get(best.tname)
            if axis is None:
                continue
            types = {self.type.get(a.tname) for a in coopt
                     if self.axis.get(a.tname) == axis}
            if len(types) == 1:
                axis_counts[axis][next(iter(types))] += 1
                n_typed += 1
            else:
                axis_counts[axis]["ambiguous"] += 1

        # call each axis (modal type with enough support)
        called = {}
        for axis, counts in axis_counts.items():
            real = {t: n for t, n in counts.items() if t != "ambiguous"}
            if real and max(real.values()) >= min_support:
                called[axis] = max(real, key=real.get)
        # combine into a subtype label
        if "HA" in called or "NA" in called:
            h = called.get("HA", "H?")
            n = called.get("NA", "N?")
            subtype = f"{h}{n}"
        elif "lineage" in called:
            subtype = called["lineage"]
        else:
            subtype = "untyped"
        return dict(subtype=subtype, called=called, axis_counts=axis_counts,
                    n_typed=n_typed)


def load_panels(panel_dir: Path) -> dict[str, TypingPanel]:
    groups = set()
    meta = panel_dir / "typing_meta.tsv"
    if not meta.exists():
        return {}
    for line in meta.read_text().splitlines()[1:]:
        groups.add(line.split("\t")[1])
    return {g: TypingPanel(g, panel_dir) for g in groups}


def selftest(panels: dict[str, TypingPanel]):
    """Each panel reference, typed against its own panel, must return its type."""
    print("=== typing self-test (panel references as reads) ===")
    all_ok = True
    for group, panel in panels.items():
        # write each ref as a 'read', type the batch, check per-axis modal call
        with tempfile.TemporaryDirectory() as td:
            reads = Path(td) / "r.fa"
            seqs = {}
            acc = None
            for line in panel.fasta.read_text().splitlines():
                if line.startswith(">"):
                    acc = line[1:].split()[0]; seqs[acc] = ""
                else:
                    seqs[acc] += line.strip()
            reads.write_text("".join(f">{a}\n{s}\n" for a, s in seqs.items()))
            res = panel.type_reads(reads, min_support=1)
        # expected subtype = the most common H/N (or lineage) in the panel
        exp_axis = {}
        for axis in panel.axes:
            exp_axis[axis] = Counter(
                panel.type[a] for a in panel.axis if panel.axis[a] == axis)
        ok = res["n_typed"] > 0 and all(
            a in res["called"] for a in panel.axes)
        # verify each ref self-assigns: re-type per ref
        mis = 0
        with tempfile.TemporaryDirectory() as td:
            for a, s in seqs.items():
                one = Path(td) / "one.fa"; one.write_text(f">{a}\n{s}\n")
                r = panel.type_reads(one, min_support=1)
                want = panel.type[a]
                got = r["called"].get(panel.axis[a])
                if got != want:
                    mis += 1
        status = "OK" if mis == 0 else f"{mis} misassigned"
        all_ok &= (mis == 0)
        print(f"  {group:24s} refs={len(seqs):3d} axes={panel.axes} "
              f"batch_subtype={res['subtype']:8s} self-assign={status}")
    print("self-test:", "PASS" if all_ok else "FAIL")
    return all_ok


def _pool_species_reads(pool_path: Path, tax, groups: set, margin: float, cap: int):
    """Return {group: [read_ids]} for reads resolved to a typeable species."""
    paf = ROOT / "work" / f"{pool_path.name.split('.')[0]}.paf"
    if not paf.exists():
        return {}
    reads = mapping.group_by_read(mapping.parse_paf(paf))
    want = defaultdict(list)
    for c in lca_mod.call_all(reads, tax, margin=margin):
        if c.resolution == "species" and c.taxon in groups and len(want[c.taxon]) < cap:
            want[c.taxon].append(c.qname)
    return want


def type_pools(panels, tax, args):
    groups = set(panels)
    outdir = ROOT / "results" / "typing"; outdir.mkdir(parents=True, exist_ok=True)
    summary = []
    for pool_path in sorted(Path(args.pools).glob("*.fasta.gz")):
        pool = pool_path.name.split(".")[0]
        want = _pool_species_reads(pool_path, tax, groups, args.margin, args.cap)
        want = {g: ids for g, ids in want.items() if len(ids) >= args.min_reads}
        if not want:
            continue
        need = set().union(*want.values())
        seqs, cur = {}, None
        with gzip.open(pool_path, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    rid = line[1:].split()[0]; cur = rid if rid in need else None
                elif cur:
                    seqs[cur] = seqs.get(cur, "") + line.strip()
        for g, ids in want.items():
            with tempfile.TemporaryDirectory() as td:
                rf = Path(td) / "r.fa"
                rf.write_text("".join(f">{i}\n{seqs[i]}\n" for i in ids if i in seqs))
                res = panels[g].type_reads(rf, margin=args.margin, threads=args.threads)
            summary.append((pool, g, res["subtype"], res["n_typed"], dict(
                {a: dict(c) for a, c in res["axis_counts"].items()})))
            print(f"[type] {pool} {g}: {res['subtype']} (n_typed={res['n_typed']})",
                  file=sys.stderr)
    out = outdir / "typing_summary.tsv"
    with out.open("w") as fh:
        fh.write("pool\tgroup\tsubtype\tn_typed\taxis_counts\n")
        for pool, g, sub, n, ax in summary:
            fh.write(f"{pool}\t{g}\t{sub}\t{n}\t{ax}\n")
    if not summary:
        print("No flu/RSV species detected in any pool — nothing to type "
              "(expected for this dataset).", file=sys.stderr)
    print(f"wrote {out}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel-dir", default=str(ROOT / "refdb" / "typing"))
    ap.add_argument("--taxonomy", default=str(ROOT / "refdb" / "taxonomy.tsv"))
    ap.add_argument("--pools", default=str(ROOT / "pools"))
    ap.add_argument("--margin", type=float, default=0.02)
    ap.add_argument("--min-reads", type=int, default=10)
    ap.add_argument("--cap", type=int, default=500)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    panels = load_panels(Path(args.panel_dir))
    if not panels:
        print("No typing panels built. Run build_typing.py first.", file=sys.stderr)
        return
    if args.selftest:
        selftest(panels)
        return
    tax = lca_mod.Taxonomy(args.taxonomy)
    type_pools(panels, tax, args)


if __name__ == "__main__":
    main()
