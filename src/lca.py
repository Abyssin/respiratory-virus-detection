"""Per-read LCA over co-optimal alignments.

Taxonomy here is a 2-level proxy: seqid -> species -> group (a curated coarse
clade standing in for genus/family). Species is the resolution floor. When a
read's co-optimal alignments span several species of one group we report the
group; across groups we report 'ambiguous'. Structure leaves room to swap in a
full NCBI lineage later without touching callers.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

# Plausible genome length per group (bp). Firm on the high side: a reference far
# longer than its group's genome is almost always a mislabeled / chimeric NCBI
# record (e.g. a 30 kb "Human respirovirus 3" that is really a coronavirus).
# Lenient on the low side so genuine partial records survive. flu is per-segment.
GROUP_LEN = {
    "influenza":     (700, 2600),
    "coronavirus":   (25000, 32000),
    "pneumovirus":   (12500, 16000),
    "respirovirus":  (14500, 17000),
    "rubulavirus":   (14500, 17800),   # HPIV-4 genome is ~17.4 kb (vs HPIV-2 ~15.6)
    "morbillivirus": (14500, 16500),
    "enterovirus":   (6000, 7800),
    "adenovirus":    (25000, 40000),
    "parvovirus":    (4500, 5800),
}


def length_suspect(group: str, length: int) -> bool:
    """True if `length` is implausible for `group` (fails reference QC)."""
    bounds = GROUP_LEN.get(group)
    if not bounds:
        return False
    low, high = bounds
    return length > high or length < 0.25 * low


class Taxonomy:
    def __init__(self, tsv_path: str | Path):
        self.species: dict[str, str] = {}   # seqid -> species
        self.group: dict[str, str] = {}     # seqid -> group
        self.role: dict[str, str] = {}      # seqid -> target/control
        self.segment: dict[str, str] = {}   # seqid -> flu segment label
        self.length: dict[str, int] = {}
        self.is_refseq: dict[str, bool] = {}
        self.species_group: dict[str, str] = {}  # species -> group
        self.bad: set[str] = set()   # refs failing length QC; ignored by LCA
        with open(tsv_path) as fh:
            header = fh.readline()
            for line in fh:
                seqid, role, group, species, taxid, is_rs, seg, length = \
                    line.rstrip("\n").split("\t")
                length = int(length)
                self.species[seqid] = species
                self.group[seqid] = group
                self.role[seqid] = role
                self.segment[seqid] = seg
                self.length[seqid] = length
                self.is_refseq[seqid] = is_rs == "1"
                self.species_group[species] = group
                if length_suspect(group, length):
                    self.bad.add(seqid)


@dataclass
class ReadCall:
    qname: str
    taxon: str            # resolved label (species / group / 'ambiguous' / 'unmapped')
    resolution: str       # 'species' | 'group' | 'ambiguous' | 'unmapped'
    role: str             # target/control/mixed/NA
    best_identity: float
    best_ref: str         # reference accession of the best alignment
    best_tstart: int      # best alignment target start (aligned block, for coverage)
    best_tend: int
    best_fstart: int      # soft-clip-corrected fragment bounds (for dedup)
    best_fend: int
    best_softclip: int
    best_qcov: float
    species_hit: tuple    # sorted tuple of species touched by co-optimal alns
    n_cooptimal: int


def call_read(alns, tax: Taxonomy, *, margin: float = 0.02) -> ReadCall:
    """Resolve one read from its alignment list.

    margin: keep alignments whose AS score is within `margin` (fraction) of the
    best AS. Those co-optimal hits define the LCA.
    """
    if not alns:
        raise ValueError("empty alignment list")
    # drop alignments to references that failed length QC (mislabeled NCBI records)
    good = [a for a in alns if a.tname not in tax.bad]
    if good:
        alns = good
    best = max(alns, key=lambda a: a.score)
    thresh = best.score * (1.0 - margin)
    coopt = [a for a in alns if a.score >= thresh]

    species = sorted({tax.species.get(a.tname, a.tname) for a in coopt})
    groups = sorted({tax.group.get(a.tname, "?") for a in coopt})
    roles = sorted({tax.role.get(a.tname, "NA") for a in coopt})
    role = roles[0] if len(roles) == 1 else "mixed"

    if len(species) == 1:
        taxon, resolution = species[0], "species"
    elif len(groups) == 1:
        taxon, resolution = groups[0], "group"
    else:
        taxon, resolution = "ambiguous", "ambiguous"

    fs, fe = best.frag_bounds()
    return ReadCall(
        qname=best.qname, taxon=taxon, resolution=resolution, role=role,
        best_identity=best.identity, best_ref=best.tname,
        best_tstart=best.tstart, best_tend=best.tend,
        best_fstart=fs, best_fend=fe, best_softclip=best.softclip,
        best_qcov=best.qcov,
        species_hit=tuple(species), n_cooptimal=len(coopt),
    )


def call_all(reads_by_name, tax: Taxonomy, *, margin: float = 0.02):
    """reads_by_name: dict qname -> [Aln]. Returns list[ReadCall]."""
    return [call_read(alns, tax, margin=margin)
            for alns in reads_by_name.values()]
