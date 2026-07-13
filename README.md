# Respiratory virus detection

Identify which respiratory viruses are present in each pool of ONT reads
(nasal swab, SMART-9N, pre-filtered to vertebrate viruses) and quantify
confidence in both the **identification** and the **presence** of each virus.

See `METHODS.md` for the design rationale and how each open question from the
spec was resolved. This is a **vertical MVP**: the full detection spine runs
end-to-end; some spec items (typing panels, contamination, soft-clip-corrected
dedup) are scaffolded with documented methods and flagged below.

## Quick start

```bash
source env/activate.sh     # puts ./bin (minimap2, mmseqs) + venv on PATH
make refdb                 # build curated reference DB from refdb/panel.tsv  (NCBI; cached)
make detect                # map pools -> LCA -> confidence tables + plots
make report                # interpreted, tiered Markdown report
```

`make all` runs all three. Re-running `detect` reuses cached alignments in
`work/*.paf` (add `--force` via `python src/detect.py --force` to remap).

## Layout

```
pools/                  input reads (*.respiratory.fasta.gz)
refdb/
  panel.tsv             curated species panel (targets + control near-relatives)
  refdb.fasta           clustered reference sequences (minimap2 target)
  taxonomy.tsv          seqid -> role/group/species/taxid/is_refseq/segment/length
  build_report.tsv      per-taxon pulled/kept counts
  cache/                cached NCBI fetches (reruns are offline)
src/
  ncbi.py               polite E-utilities client (stdlib)
  build_refdb.py        DB builder (pull -> QC -> MMseqs2 cluster)
  mapping.py            minimap2 + PAF parsing
  lca.py                taxonomy + margin LCA + reference length-QC
  metrics.py            breadth / error-floor / evenness / jitter+dedup
  detect.py             end-to-end driver
  report.py             interpreted report
results/
  detection_summary.tsv one row per (pool, taxon)
  REPORT.md             tiered, human-readable report  <-- start here
  <pool>/               per-pool table + coverage/identity plots
env/                    activate.sh, versions.txt
```

## What each confidence field means

| field | meaning |
|---|---|
| `n_reads` / `dedup_fragments` | reads assigned / endpoint-jitter-collapsed molecule floor |
| `breadth_obs` / `breadth_exp` | observed coverage breadth vs Lander-Waterman `1-e^-depth` |
| `breadth_ratio` | obs/exp; ≈1 = coverage as spread as read count allows; ≪1 = piled up |
| `scope` | `ORF1ab` for coronaviruses (dodges 3' sgRNA skew), else `full` |
| `median_identity` vs `error_floor` | reads at floor = matched; below = diverged reference / mixture |
| `resolution` | LCA level: `species` / `group` / `ambiguous` |

## Results at a glance

Rhinovirus A/B/C dominate most pools (expected for nasal swabs); pool
`260623-MBTA_Ha-NAS-P2` is a confident **Betacoronavirus 1 (OC43)** detection
(29k reads, ORF1ab breadth 0.95). One mislabeled NCBI reference (a 30 kb record
filed under *Human respirovirus 3* that is actually a coronavirus) was caught by
the reference length-QC — without it, 27k genuine OC43 reads mis-resolved to
"ambiguous". See `results/REPORT.md`.

- **Flu/RSV subtyping** (`make typing-panels && make subtype` / `src/subtyping.py`):
  per-segment flu HxNy + RSV A/B typing against curated panels. Self-test passes
  (`--selftest`); reports "nothing to type" on this data (no flu/RSV present).
- **Soft-clip-corrected dedup** (`Aln.frag_bounds`): built and evaluated; found
  to *hurt* on this data (minimap2 block coords already consistent, clips are
  non-genomic), so dedup keys on the aligned block and `median_softclip` is a QC
  column. Available for preps where it helps.

## Deferred (scaffolded, not yet wired)

- **Adaptive control distractors** for targets with bimodal/long-tailed identity
  (the triggering metric is already computed). LCA resolves cleanly here after
  reference QC, so low marginal value on this data.

## Done beyond the MVP spine

- **Between-pool contamination** (`make contam` / `src/contam.py`): per-pool
  consensus compared across pools. On this data, 0 candidates — distinct
  rhinovirus genotypes per pool (0.72-0.95 identity) = independent infections.
- **Conserved/variable region labeling** (`src/conservation.py`): panel-derived
  conservation track overlaid on every coverage plot; variable regions shaded.
