"""Per-position conservation track for a reference, from its species' panel.

We align the other DB references of the same species onto a chosen reference and,
at each position, score how well the panel agrees (majority-base fraction). High
= conserved, low = variable. Used to label conserved/variable regions on coverage
plots so uneven coverage can be read against where the genome is expected to vary.

No MSA tool needed: reference-to-reference alignment via minimap2 asm20 +
pysam pileup. Tracks are cached per reference accession.
"""
from __future__ import annotations

import subprocess
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import pysam

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "refdb" / "conservation"


def conservation_track(dom_acc: str, tax, refs: dict[str, str],
                       *, min_panel: int = 2, threads: int = 4) -> np.ndarray | None:
    """Return a conservation array over dom_acc (values in [0,1]), or None.

    NaN at positions no panel reference covers.
    """
    CACHE.mkdir(parents=True, exist_ok=True)
    cache_f = CACHE / f"{dom_acc}.npy"
    if cache_f.exists():
        return np.load(cache_f)
    if dom_acc not in refs:
        return None
    species = tax.species.get(dom_acc)
    panel = [a for a, sp in tax.species.items()
             if sp == species and a != dom_acc and a in refs]
    ref_len = len(refs[dom_acc])
    if len(panel) < min_panel:
        # nothing to compare against; flat "unknown" track
        track = np.full(ref_len, np.nan)
        np.save(cache_f, track)
        return track

    with tempfile.TemporaryDirectory() as td:
        ref_fa = Path(td) / "dom.fa"
        ref_fa.write_text(f">{dom_acc}\n{refs[dom_acc]}\n")
        panel_fa = Path(td) / "panel.fa"
        with panel_fa.open("w") as fh:
            for a in panel:
                fh.write(f">{a}\n{refs[a]}\n")
        sam = Path(td) / "a.sam"; bam = Path(td) / "a.bam"
        with sam.open("w") as fh:
            subprocess.run(["minimap2", "-a", "-x", "asm20", "-t", str(threads),
                            str(ref_fa), str(panel_fa)],
                           check=True, stdout=fh, stderr=subprocess.DEVNULL)
        pysam.sort("-o", str(bam), str(sam))
        pysam.index(str(bam))
        track = np.full(ref_len, np.nan)
        af = pysam.AlignmentFile(str(bam), "rb")
        dom_seq = refs[dom_acc]
        for col in af.pileup(dom_acc, min_base_quality=0, truncate=True):
            counts = Counter()
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.query_position is None:
                    continue
                counts[pr.alignment.query_sequence[pr.query_position].upper()] += 1
            pos = col.reference_pos
            counts[dom_seq[pos].upper()] += 1   # include the reference itself
            total = sum(counts.values())
            if total >= min_panel:
                track[pos] = counts.most_common(1)[0][1] / total
        af.close()
    np.save(cache_f, track)
    return track
