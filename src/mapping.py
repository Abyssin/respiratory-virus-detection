"""minimap2 mapping + PAF parsing for ONT respiratory reads.

We keep secondary alignments (via -N/-p) so downstream LCA can see when a read
is co-optimal against several references. Base-level alignment (-c) gives an
accurate gap-compressed divergence (`de` tag) and true target coordinates.
"""
from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path


@dataclass
class Aln:
    qname: str
    qlen: int
    qstart: int
    qend: int
    strand: str
    tname: str
    tlen: int
    tstart: int
    tend: int
    nmatch: int
    blocklen: int
    mapq: int
    tp: str          # 'P' primary, 'S' secondary, 'i' inversion
    score: int       # AS:i alignment score (Smith-Waterman)
    divergence: float  # de:f gap-compressed per-base divergence

    @property
    def identity(self) -> float:
        return 1.0 - self.divergence

    @property
    def qcov(self) -> float:
        return (self.qend - self.qstart) / self.qlen if self.qlen else 0.0

    @property
    def softclip(self) -> int:
        """Total query bases soft-clipped off the two ends of the alignment."""
        return self.qstart + (self.qlen - self.qend)

    def frag_bounds(self, clip_cap: int = 20) -> tuple[int, int]:
        """Reference coords of the read's extent (5'->3'), projecting *small*
        soft-clips back onto the reference so PCR copies clipped by different
        amounts still collapse to one fragment in dedup.

        The projection is CAPPED at `clip_cap`: only ragged alignment ends
        (a handful of bp) are unclipped. Large soft-clips are non-genomic
        (chimeras, untrimmed adapter/primer, over-long reads) — projecting them
        in full would fling the read to a spurious coordinate and *split*
        duplicates, which is empirically what happens on this data (soft-clip p90
        ~50-100 bp, max in the kb). Strand-aware; may fall outside [0,tlen)."""
        cs = min(self.qstart, clip_cap)
        ce = min(self.qlen - self.qend, clip_cap)
        if self.strand == "+":
            return self.tstart - cs, self.tend + ce
        return self.tstart - ce, self.tend + cs   # reverse-complemented


def build_index(ref_fasta: str | Path, index_out: str | Path) -> Path:
    index_out = Path(index_out)
    if not index_out.exists():
        subprocess.run(["minimap2", "-x", "map-ont", "-d", str(index_out),
                        str(ref_fasta)], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return index_out


def run_minimap2(index: str | Path, reads: str | Path, paf_out: str | Path,
                 *, threads: int = 8, n_secondary: int = 50,
                 p_ratio: float = 0.6) -> Path:
    """Map reads, retaining secondaries. Writes PAF (with -c tags) to paf_out."""
    paf_out = Path(paf_out)
    with paf_out.open("w") as fh:
        subprocess.run(
            ["minimap2", "-x", "map-ont", "-c", "-t", str(threads),
             "--secondary=yes", "-N", str(n_secondary), "-p", str(p_ratio),
             str(index), str(reads)],
            check=True, stdout=fh, stderr=subprocess.DEVNULL)
    return paf_out


def _tag(tags: list[str], key: str):
    for t in tags:
        if t.startswith(key):
            return t.split(":", 2)[2]
    return None


def parse_paf(paf_path: str | Path):
    """Yield Aln objects from a PAF file produced with -c."""
    with open(paf_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            tags = f[12:]
            tp = _tag(tags, "tp:A:") or "P"
            score = _tag(tags, "AS:i:")
            de = _tag(tags, "de:f:")
            if de is None:  # without -c minimap2 emits dv:f instead
                de = _tag(tags, "dv:f:")
            yield Aln(
                qname=f[0], qlen=int(f[1]), qstart=int(f[2]), qend=int(f[3]),
                strand=f[4], tname=f[5], tlen=int(f[6]), tstart=int(f[7]),
                tend=int(f[8]), nmatch=int(f[9]), blocklen=int(f[10]),
                mapq=int(f[11]), tp=tp,
                score=int(score) if score is not None else int(f[9]),
                divergence=float(de) if de is not None else 0.0,
            )


def group_by_read(alns):
    """Group an iterable of Aln by qname, preserving discovery order."""
    reads: dict[str, list[Aln]] = {}
    for a in alns:
        reads.setdefault(a.qname, []).append(a)
    return reads
