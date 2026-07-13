# Methods & decisions

This pipeline implements the respiratory-virus detection spec. Below, each open
question from the spec is paired with the concrete choice made here and why.
Choices flagged **[MVP]** are deliberately simple first passes with a documented
upgrade path; **[deferred]** means scaffolded but not yet wired into the run.

## Pipeline spine

```
pools/*.fasta.gz
   └─ minimap2 map-ont -c -N50 -p0.6   (keep secondaries for LCA)
        └─ per-read margin LCA          (co-optimal AS within `--margin`)
             └─ per (pool,species) confidence metrics
                  └─ detection.tsv + coverage/identity plots
```

Tooling is pinned static binaries + a project venv (`env/versions.txt`), no root
required. Reference is a curated ~30-taxon panel (`refdb/panel.tsv`) resolved to
NCBI taxids at build time, RefSeq backbone + capped GenBank pulls, MMseqs2-
clustered to centroids with RefSeq anchors always retained.

## Identification

**Minimap2 secondary mappings for LCA with a margin.**
We map with `-N 50 -p 0.6` to emit co-optimal secondaries, then per read keep all
alignments whose Smith-Waterman `AS` score is within `--margin` (default 2%) of
the best. The LCA over the species those alignments hit is the call. One species
→ `species`; several species of one curated group → `group`; across groups →
`ambiguous`. **Resolution level is a direct read-out of this.**

**Error floor — "no clue how to calculate this right now".**
Resolved empirically. These are FASTA (no per-base Q), so the floor can't come
from quality strings. Instead: ONT alignment identity is capped by *sequencing*
error, so reads from a genome that is genuinely present and correctly matched
pile up at a characteristic identity — that modal identity *is* the error floor.
We estimate it as the dominant KDE peak of identities from cleanly, uniquely
species-resolved reads (`qcov ≥ 0.5`) in the pool. Then per species:
- peak **at** the floor → present and correctly identified;
- peak **below** the floor → diverged: a relative is present or mis-ID;
- **bimodal** (bimodality coeff > ~0.555) → a mixture of the above.
Reported as `median_identity`, `error_floor`, `frac_below_floor`, `bimodality`.

**Sub-species typing (flu / RSV) — done** (`src/build_typing.py`,
`src/subtyping.py`). Where identity matters below the species floor we type
instead of pushing LCA lower: map the virus's reads against a curated panel of
typed references (`refdb/typing_panel.tsv`) and assign each read to a type by
best hit with a co-optimal margin. **Flu is per-segment** — HA reads set the H
type, NA reads the N type, and the call is H<x>N<y> (partial input degrades to
e.g. `H3N?`); RSV and flu-B use a single lineage axis. Panels: flu A H1/H3/H5 ×
N1/N2, flu B Victoria/Yamagata, RSV A/B. **Validated** by a self-test
(`--selftest`): every reference types to its own subtype and the HA/NA axes
combine correctly (H3+N2 → H3N2). Not exercised on this dataset — no flu/RSV
present — so `subtyping.py` reports "nothing to type" here, as expected.

## Presence

**Expected vs observed breadth.** Lander–Waterman: `E[breadth] = 1 − e^(−c)` with
`c` = mean depth over the scored window. `breadth_ratio = observed/expected`; ≈1
means coverage is as spread-out as the read count allows (consistent with real
presence), ≪1 means reads pile in a few spots (amplicon artefact / spurious).
More discriminating for larger genomes, as the spec notes.

**Coverage + evenness.** Depth profile per dominant reference; `evenness = 1 −
Gini(depth)` over covered positions (1.0 = perfectly flat). Plotted per species.
**Conserved-vs-variable labelling is done** (`src/conservation.py`): no MSA tool
needed — the species' other DB references are aligned to the dominant reference
(minimap2 asm20 + pysam pileup) and per position we score panel agreement
(majority-base fraction). The smoothed track is overlaid on the coverage plot and
wide low-agreement stretches are shaded as variable regions (cached per ref). So
uneven coverage can be read against where the genome is expected to vary (e.g.
rhinovirus ~13-17% variable vs coronavirus ORF1ab ~5%).

**Read bounds.** `n_reads` (total assigned) and `dedup_fragments` (endpoint-
jitter-collapsed floor for saturated loci) bracket the molecule count.

## The awkward genomes

**Coronavirus 3′ duplication.** sgRNAs duplicate the 3′ end, skewing breadth/
evenness. We scope those metrics to **ORF1ab** (only present on full genomic RNA)
— true coordinates for known RefSeqs (`metrics.ORF1AB_KNOWN`), else the 5′ 67%.
Shown as the shaded window on coverage plots; `scope` column = `ORF1ab`.

**Influenza per-segment.** Each flu GenBank record *is* a segment, so the
per-reference coverage table is already per-segment; segment labels are parsed
from deflines into `taxonomy.tsv`. Species-level detection aggregates segments.
Full per-segment roll-up + typing is Phase 5.

## Deduplication / jitter

Naive start+end dedup fails because of long-read jitter (asymmetric per end) and
soft-clipping. We:
- estimate start- and end-jitter **separately** from the endpoint-offset
  distribution the spec describes — hold one end ~fixed (within `win` bp), take
  the **all-pairs** Δ of the other end. Duplicate copies form a bell of width
  σ·√2 at 0; unrelated reads that merely share a start form a flat background at
  large offsets. σ = **MAD**(central bell)/(0.6745·√2). Two things matter here
  and both were found the hard way:
  - **all-pairs, not nearest-neighbour.** NN offset shrinks as copy number grows
    (nearest-of-N is tighter than σ), so it *under*-estimates jitter on saturated
    loci — exactly the failure the spec flags. All-pairs is copy-number-invariant.
    (Validated: on synthetic asymmetric jitter σ=(2,6), NN gave (2.6,3.1); all-
    pairs recovers (2.0,5.8) and the correct molecule count.)
  - **MAD, not std.** Real ONT endpoint distributions are a sharp spike of
    near-exact duplicates plus a few coincidental-pair outliers; std is inflated
    by the outliers and makes dedup over-collapse. MAD tracks the spike.
- collapse fragments whose start AND end match within `k·σ` (k≈4.5 > 3√2).
- report `dup_frac` (share of same-start pairs in the bell) as a duplication
  level indicator, and plot the Δend bell per detection.

**Empirical finding on this data:** measured jitter is ~0 bp for the saturated
detections (e.g. OC43: σ≈0, dup_frac 0.93) — reference-aligned duplicates share
near-exact coordinates, so dedup collapses to ~exact-match (25,130 reads → ~1,351
fragments).

**Soft-clip correction — built, evaluated, and deliberately NOT used here.**
`Aln.frag_bounds` projects the read's true 5'/3' ends onto the reference
(`tstart−qstart`, `tend+(qlen−qend)`), capped so only ragged ends are unclipped.
Testing it against block-coordinate dedup showed it *increases* the fragment
count (OC43 1,351→2,323 uncapped, still higher capped; big rhinovirus pool
14,898→17,624): minimap2 reports **consistent aligned-block coordinates** across
duplicates, while the soft-clips are dominated by non-genomic material (chimeras /
untrimmed adapter — median ~10 bp, p90 50–100 bp, max in the kb, exactly the
"primers not properly removed" case the spec flags). Projecting that variation in
splits duplicates. So **dedup keys on the aligned block**; the capped correction
stays available for preps where it helps, and `median_softclip` is reported as a
QC signal (high values ⇒ untrimmed adapter / chimeras).

**Perf:** `dedup_count` uses a spatial-grid index (bucket by start/end cell of
side = tolerance, compare only the 3×3 neighbourhood) — O(n), ~1% of the naive
greedy's answer. The 395k-read pool dedups in ~20 s (the greedy stalled past
5 min).

## Controls / contamination

**Control distractors** (non-respiratory near relatives) are in the panel now so
LCA has something to grab. The adaptive loop — adding distractors specifically
for targets whose identity distribution is bimodal/long-tailed — is [deferred];
the bimodality metric that would trigger it is already computed.

**Between-pool contamination** via per-pool consensus diversity is **done**
(`src/contam.py`). For each virus in >=2 pools we map that pool's reads to a
single shared reference, majority-call a consensus per position (pysam pileup,
smoothing ONT error), and compare consensus across pools by identity / SNPs.
Near-identical between pools (>= `--flag-identity`, default 0.999) = contamination
candidate; divergent = independent infections. **On this data: 0 candidates** —
same-species between-pool identity is 0.72-0.95 (distinct rhinovirus genotypes),
i.e. independent infections across place/time, not cross-talk.
