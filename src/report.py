#!/usr/bin/env python3
"""Turn detection_summary.tsv into an interpreted, per-pool Markdown report.

Confidence tiers combine presence evidence (read count, breadth vs the
Lander-Waterman expectation) with identification evidence (LCA resolution,
identity vs the pool error floor).
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def f(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def presence_tier(n_reads: int, breadth_obs: float, breadth_ratio: float) -> str:
    if n_reads >= 50 and breadth_obs >= 0.5 and breadth_ratio >= 0.7:
        return "CONFIDENT"
    if (n_reads >= 10 and breadth_ratio >= 0.5) or n_reads >= 200:
        # many reads alone is strong evidence even when breadth is deflated
        # (e.g. coronavirus 3' sgRNA piling up outside ORF1ab)
        return "LIKELY"
    return "TRACE"


def id_note(resolution: str, median_id: float, floor: float,
            frac_below: float, bimod: float) -> str:
    """Interpret the identity distribution vs the pool error floor.

    The floor is the sequencing-error limit (set by the best-matched species).
    Reads landing at it are matched to a close reference; reads below it are
    biologically diverged from the nearest reference we have.
      - most mass below floor  -> diverged reference (distant/novel strain)
      - split above & below     -> bimodal: a mixture (a relative is present)
      - mass at floor           -> clean
    """
    if resolution != "species":
        return f"{resolution}-level only"
    if frac_below != frac_below:          # NaN
        return "clean"
    genuinely_bimodal = (bimod == bimod and bimod > 0.555 and 0.2 < frac_below < 0.85)
    if genuinely_bimodal:
        return f"bimodal — mixture ({frac_below:.0%} below floor; relative present?)"
    if frac_below > 0.85:
        return f"reads below floor — reference diverged (distant/novel strain, {frac_below:.0%})"
    return "clean"


def main():
    summ = ROOT / "results" / "detection_summary.tsv"
    rows = list(csv.DictReader(summ.open(), delimiter="\t"))
    by_pool = defaultdict(list)
    for r in rows:
        by_pool[r["pool"]].append(r)

    out = ["# Respiratory virus detection — report\n",
           "Presence tiers: **CONFIDENT** (>=50 reads, breadth>=0.5, breadth "
           "ratio>=0.7) · **LIKELY** (>=10 reads, ratio>=0.5, or >=200 reads) · "
           "**TRACE** (low read / low breadth — treat as possible carry-over / "
           "index hopping until corroborated).\n",
           "Breadth ratio = observed / expected(1-e^-depth). Coronavirus metrics "
           "are scoped to ORF1ab to avoid 3' sgRNA skew (low ORF1ab breadth with "
           "high read count = sgRNA-dominated, not absent).\n"]

    # headline: one line per pool with its confident/likely calls
    out.append("## Summary\n")
    out.append("| pool | calls (tier) |")
    out.append("|---|---|")
    for pool in sorted(by_pool):
        calls = []
        for r in sorted(by_pool[pool], key=lambda r: -int(r["n_reads"])):
            t = presence_tier(int(r["n_reads"]), f(r["breadth_obs"]),
                              f(r["breadth_ratio"]))
            if t in ("CONFIDENT", "LIKELY"):
                calls.append(f"{r['taxon']} ({t[0]}, {r['n_reads']}r)")
        out.append(f"| {pool} | {', '.join(calls) if calls else '—'} |")

    for pool in sorted(by_pool):
        prs = by_pool[pool]
        floor = f(prs[0].get("error_floor"), float("nan"))
        out.append(f"\n## {pool}\n")
        out.append(f"_error floor ≈ {floor:.3f}_\n")
        out.append("| virus | tier | reads | dedup | breadth (obs/exp) | scope "
                   "| median id | identification |")
        out.append("|---|---|--:|--:|--:|--|--:|---|")
        # sort by tier then reads
        order = {"CONFIDENT": 0, "LIKELY": 1, "TRACE": 2}
        def key(r):
            t = presence_tier(int(r["n_reads"]), f(r["breadth_obs"]),
                              f(r["breadth_ratio"]))
            return (order[t], -int(r["n_reads"]))
        for r in sorted(prs, key=key):
            n = int(r["n_reads"])
            tier = presence_tier(n, f(r["breadth_obs"]), f(r["breadth_ratio"]))
            idn = id_note(r["resolution"], f(r["median_identity"]), floor,
                          f(r["frac_below_floor"], float("nan")),
                          f(r["bimodality"], float("nan")))
            out.append(
                f"| {r['taxon']} | {tier} | {n} | {r['dedup_fragments']} | "
                f"{f(r['breadth_obs']):.2f} / {f(r['breadth_exp']):.2f} "
                f"({f(r['breadth_ratio']):.2f}) | {r['scope']} | "
                f"{f(r['median_identity']):.3f} | {idn} |")

    # between-pool contamination (if the analysis has been run)
    contam = ROOT / "results" / "contamination" / "summary.tsv"
    if contam.exists():
        crows = list(csv.DictReader(contam.open(), delimiter="\t"))
        out.append("\n## Between-pool contamination\n")
        out.append("Per-pool consensus compared across pools (ONT error smoothed by "
                   "majority-calling). High between-pool identity = candidate "
                   "cross-talk; low = independent infections.\n")
        flagged = [r for r in crows if r["contam_candidate"] == "YES"]
        if flagged:
            out.append(f"**{len(flagged)} contamination candidate pair(s):**")
            out.append("| species | pool A | pool B | identity | snps |")
            out.append("|---|---|---|--:|--:|")
            for r in flagged:
                out.append(f"| {r['species']} | {r['pool_a']} | {r['pool_b']} | "
                           f"{f(r['identity']):.4f} | {r['snps']} |")
        else:
            # summarise the max identity seen per species
            by_sp = defaultdict(list)
            for r in crows:
                by_sp[r["species"]].append(f(r["identity"]))
            out.append("No candidates (no pair reached the identity threshold). "
                       "Max between-pool identity per virus:")
            out.append("| species | pool pairs | min id | max id |")
            out.append("|---|--:|--:|--:|")
            for sp in sorted(by_sp):
                v = by_sp[sp]
                out.append(f"| {sp} | {len(v)} | {min(v):.3f} | {max(v):.3f} |")
            out.append("\n_Interpretation: same-species consensus differs "
                       "substantially between pools → distinct strains → "
                       "independent infections, not contamination._")

    report = ROOT / "results" / "REPORT.md"
    report.write_text("\n".join(out) + "\n")
    print(f"wrote {report}")


if __name__ == "__main__":
    main()
