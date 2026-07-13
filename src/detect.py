#!/usr/bin/env python3
"""End-to-end detection driver: pools -> minimap2 -> LCA -> confidence table.

Per pool it writes:
  results/<pool>/detection.tsv     one row per detected species
  results/<pool>/<species>.png     coverage + identity-vs-floor panels
and a combined results/detection_summary.tsv across all pools.
"""
from __future__ import annotations

import argparse
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import mapping
import lca as lca_mod
import metrics as M
import conservation as CONS
from contam import load_refs

ROOT = Path(__file__).resolve().parent.parent


def count_reads(fasta_gz: Path) -> int:
    n = 0
    with gzip.open(fasta_gz, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


def pool_name(path: Path) -> str:
    return path.name.split(".")[0]


def plot_species(outpng: Path, species: str, depth: np.ndarray,
                 window, identities: np.ndarray, floor: float, jit=None,
                 cons=None):
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15, 3.4))
    x = np.arange(depth.size)
    ax1.fill_between(x, depth, step="mid", alpha=0.6, color="#3b6ea5")
    if window is not None:
        ax1.axvspan(window[0], window[1], color="#f2c14e", alpha=0.2,
                    label="ORF1ab scope")
    # conserved/variable labeling: smooth the track, then shade wide variable
    # REGIONS only (per-base thresholding on a variable genome is unreadable)
    has_cons = cons is not None and np.isfinite(cons).any() and cons.size == depth.size
    if has_cons:
        w = max(25, cons.size // 120) | 1              # odd smoothing window
        filled = np.nan_to_num(cons, nan=np.nanmedian(cons))
        smooth = np.convolve(filled, np.ones(w) / w, mode="same")
        var = smooth < 0.6
        edges = np.flatnonzero(np.diff(np.concatenate(([0], var.view(np.int8), [0]))))
        for s, e in zip(edges[0::2], edges[1::2]):
            if e - s >= max(30, w):                    # only regions, not blips
                ax1.axvspan(s, e, color="#c1440e", alpha=0.15)
        axc = ax1.twinx()
        axc.plot(x, smooth, color="#2e6b3e", lw=1.0, alpha=0.8)
        axc.set_ylim(0, 1.02); axc.set_ylabel("conservation", fontsize=8)
        axc.tick_params(labelsize=7)
        ax1.plot([], [], color="#c1440e", alpha=0.3, lw=6, label="variable region")
    if window is not None or has_cons:
        ax1.legend(loc="lower center", fontsize=7, ncol=2)
    ax1.set_title(f"{species}\ncoverage depth", fontsize=9)
    ax1.set_xlabel("reference position"); ax1.set_ylabel("depth")

    idv = identities[np.isfinite(identities)]
    if idv.size:
        ax2.hist(idv, bins=np.linspace(0.6, 1.0, 41), color="#6b8f71", alpha=0.8)
    if np.isfinite(floor):
        ax2.axvline(floor, color="#c1440e", lw=2, label=f"error floor {floor:.3f}")
        ax2.legend(loc="upper left", fontsize=8)
    ax2.set_title("read identity vs error floor", fontsize=9)
    ax2.set_xlabel("alignment identity"); ax2.set_ylabel("reads")

    # jitter: Δend distribution among same-start read pairs (the dedup bell)
    if jit is not None and jit.get("d_end") is not None and len(jit["d_end"]):
        de = jit["d_end"]
        de = de[np.abs(de) <= 60]
        ax3.hist(de, bins=np.arange(-60, 61, 2), color="#8a6fbf", alpha=0.8)
        js, je = jit["jitter_start"], jit["jitter_end"]
        ax3.set_title(f"endpoint jitter (bell)\nσ start={js:.1f} end={je:.1f} bp, "
                      f"dup_frac={jit['dup_frac']:.2f}", fontsize=9)
    else:
        ax3.set_title("endpoint jitter — insufficient pairs", fontsize=9)
    ax3.set_xlabel("Δend among same-start read pairs (bp)")
    ax3.set_ylabel("pairs")
    fig.tight_layout()
    fig.savefig(outpng, dpi=110)
    plt.close(fig)


def process_pool(pool_path: Path, index: Path, tax: lca_mod.Taxonomy,
                 outroot: Path, args, refs=None) -> list[dict]:
    pool = pool_name(pool_path)
    pdir = outroot / pool
    pdir.mkdir(parents=True, exist_ok=True)
    paf = ROOT / "work" / f"{pool}.paf"
    paf.parent.mkdir(exist_ok=True)
    if args.force or not paf.exists() or paf.stat().st_size == 0:
        mapping.run_minimap2(index, pool_path, paf, threads=args.threads,
                             n_secondary=args.n_secondary, p_ratio=args.p_ratio)

    reads = mapping.group_by_read(mapping.parse_paf(paf))
    calls = lca_mod.call_all(reads, tax, margin=args.margin)
    total = count_reads(pool_path)
    mapped = len(calls)

    # error floor from clean, species-resolved reads with decent query coverage
    clean_id = np.array([c.best_identity for c in calls
                         if c.resolution == "species" and c.best_qcov >= 0.5])
    floor = M.estimate_error_floor(clean_id)

    # bin reads for reporting: species-resolved by species; group- and
    # ambiguous-resolved into their own bins so present-but-unresolved signal
    # is not silently dropped from the table.
    bins = defaultdict(list)          # label -> [ReadCall]
    bin_meta = {}                     # label -> (resolution, group)
    for c in calls:
        if c.resolution == "species":
            label = c.taxon
            bin_meta[label] = ("species", tax.species_group.get(c.taxon, "?"))
        elif c.resolution == "group":
            label = f"[group] {c.taxon}"
            bin_meta[label] = ("group", c.taxon)
        else:  # ambiguous (spans groups) — low-confidence bin
            label = "[ambiguous]"
            bin_meta[label] = ("ambiguous", "mixed")
        bins[label].append(c)

    rows = []
    for label, cs in sorted(bins.items(), key=lambda kv: -len(kv[1])):
        if len(cs) < args.min_reads:
            continue
        resolution, group = bin_meta[label]
        role = Counter(c.role for c in cs).most_common(1)[0][0]
        # dominant reference for this bin
        ref_counts = Counter(c.best_ref for c in cs)
        dom_ref, _ = ref_counts.most_common(1)[0]
        ref_len = tax.length.get(dom_ref, 0)
        on_ref = [c for c in cs if c.best_ref == dom_ref]
        intervals = [(c.best_tstart, c.best_tend) for c in on_ref]
        med_softclip = int(np.median([c.best_softclip for c in on_ref])) if on_ref else 0
        # Dedup/jitter key on the aligned-block coords, NOT soft-clip-corrected
        # ones: empirically minimap2 reports consistent block tstart/tend across
        # duplicates, so the (mostly non-genomic) soft-clip variation only adds
        # noise and splits duplicates. median_softclip is kept as a QC signal;
        # the capped correction (Aln.frag_bounds) is available for data where it
        # helps. See METHODS.

        window = M.orf1ab_window(dom_ref, ref_len) if group == "coronavirus" else None
        depth = M.depth_array(intervals, ref_len) if ref_len else np.zeros(1)
        b_obs = M.breadth_observed(depth, window)
        b_exp = M.breadth_expected(intervals, ref_len, window)
        even = M.evenness(depth, window)
        # mean depth over the scored window, read straight off the depth track
        mean_depth = float(depth[window[0]:window[1]].mean()) if window \
            else float(depth.mean()) if depth.size else 0.0

        jit = M.measure_jitter(intervals)
        jit_s, jit_e = jit["jitter_start"], jit["jitter_end"]
        dedup = M.dedup_count(intervals, jit_s, jit_e)

        ids = np.array([c.best_identity for c in cs])
        idsum = M.identity_summary(ids, floor)

        cons = None
        if refs is not None and dom_ref in refs:
            try:
                cons = CONS.conservation_track(dom_ref, tax, refs,
                                               threads=min(4, args.threads))
            except Exception as e:                       # never fail a run on a plot
                print(f"[warn] conservation {dom_ref}: {e}", file=sys.stderr)

        outpng = pdir / f"{label.replace(' ', '_').replace('[','').replace(']','')}.png"
        plot_species(outpng, label, depth, window, ids, floor, jit, cons)

        rows.append(dict(
            pool=pool, taxon=label, group=group, role=role,
            resolution=resolution,
            n_reads=len(cs), n_on_ref=len(on_ref), dominant_ref=dom_ref,
            ref_len=ref_len, scope=("ORF1ab" if window else "full"),
            mean_depth=round(mean_depth, 3),
            breadth_obs=round(b_obs, 4), breadth_exp=round(b_exp, 4),
            breadth_ratio=round(b_obs / b_exp, 3) if b_exp > 0 else float("nan"),
            evenness=round(even, 3) if even == even else float("nan"),
            dedup_fragments=dedup,
            median_identity=round(idsum["median"], 4),
            error_floor=round(floor, 4) if floor == floor else float("nan"),
            frac_below_floor=round(idsum["frac_below_floor"], 3)
            if idsum["frac_below_floor"] == idsum["frac_below_floor"] else float("nan"),
            bimodality=round(idsum["bimodality"], 3)
            if idsum["bimodality"] == idsum["bimodality"] else float("nan"),
            jitter_start=round(jit_s, 2), jitter_end=round(jit_e, 2),
            dup_frac=round(jit["dup_frac"], 3), median_softclip=med_softclip,
        ))

    # pool-level LCA resolution breakdown
    res = Counter(c.resolution for c in calls)
    n_ambig = res.get("ambiguous", 0) + res.get("group", 0)
    print(f"[{pool}] reads={total} mapped={mapped} "
          f"species-resolved={res.get('species',0)} group/ambig={n_ambig} "
          f"detected_species={len(rows)} floor={floor:.3f}", file=sys.stderr)

    # write per-pool table
    _write_tsv(pdir / "detection.tsv", rows)
    for r in rows:
        r["_total_reads"] = total
        r["_mapped_reads"] = mapped
    return rows


COLS = ["pool", "taxon", "group", "role", "resolution", "n_reads", "n_on_ref",
        "dominant_ref", "ref_len", "scope", "mean_depth", "breadth_obs", "breadth_exp",
        "breadth_ratio", "evenness", "dedup_fragments", "median_identity",
        "error_floor", "frac_below_floor", "bimodality", "jitter_start",
        "jitter_end", "dup_frac", "median_softclip"]


def _write_tsv(path: Path, rows: list[dict]):
    with path.open("w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in COLS) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pools", default=str(ROOT / "pools"))
    ap.add_argument("--refdb", default=str(ROOT / "refdb" / "refdb.fasta"))
    ap.add_argument("--taxonomy", default=str(ROOT / "refdb" / "taxonomy.tsv"))
    ap.add_argument("--outdir", default=str(ROOT / "results"))
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--margin", type=float, default=0.02,
                    help="LCA co-optimal AS-score margin (fraction)")
    ap.add_argument("--n-secondary", type=int, default=50)
    ap.add_argument("--p-ratio", type=float, default=0.6)
    ap.add_argument("--min-reads", type=int, default=3)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--glob", default="*.fasta.gz")
    args = ap.parse_args()

    tax = lca_mod.Taxonomy(args.taxonomy)
    index = mapping.build_index(args.refdb, ROOT / "work" / "refdb.mmi")
    refs = load_refs(Path(args.refdb))   # for conserved/variable labeling
    outroot = Path(args.outdir)
    outroot.mkdir(parents=True, exist_ok=True)

    all_rows = []
    for pool_path in sorted(Path(args.pools).glob(args.glob)):
        all_rows.extend(process_pool(pool_path, index, tax, outroot, args, refs))

    _write_tsv(outroot / "detection_summary.tsv", all_rows)
    print(f"\nWrote {outroot/'detection_summary.tsv'} "
          f"({len(all_rows)} pool x species rows)", file=sys.stderr)


if __name__ == "__main__":
    main()
