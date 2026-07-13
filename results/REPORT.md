# Respiratory virus detection — report

Presence tiers: **CONFIDENT** (>=50 reads, breadth>=0.5, breadth ratio>=0.7) · **LIKELY** (>=10 reads, ratio>=0.5, or >=200 reads) · **TRACE** (low read / low breadth — treat as possible carry-over / index hopping until corroborated).

Breadth ratio = observed / expected(1-e^-depth). Coronavirus metrics are scoped to ORF1ab to avoid 3' sgRNA skew (low ORF1ab breadth with high read count = sgRNA-dominated, not absent).

## Summary

| pool | calls (tier) |
|---|---|
| 260610-MBTA_Da-NAS-P1 | Rhinovirus A (C, 53452r), Rhinovirus C (C, 24960r), Rhinovirus B (L, 592r) |
| 260610-MBTA_Da-NAS-P2 | Rhinovirus C (L, 202r) |
| 260611-BC-NAS-P1 | Rhinovirus C (C, 1199r), Rhinovirus A (C, 1060r) |
| 260611-BC-NAS-P2 | Rhinovirus B (C, 38308r), Rhinovirus A (C, 33213r) |
| 260611-BC-NAS-P3 | Rhinovirus A (C, 24097r) |
| 260613-MBTA_Ha-NAS-P1 | Rhinovirus B (C, 21854r), Rhinovirus A (C, 1973r) |
| 260623-MBTA_Ha-NAS-P1 | Rhinovirus A (C, 394592r) |
| 260623-MBTA_Ha-NAS-P2 | Betacoronavirus 1 (C, 29320r), Rhinovirus A (L, 799r) |
| 260624-Copl-NAS-P1 | Rhinovirus A (L, 34r) |
| 260624-Copl-NAS-P2 | Rhinovirus A (C, 3773r), Rhinovirus C (C, 643r), Human coronavirus 229E (L, 508r) |

## 260610-MBTA_Da-NAS-P1

_error floor ≈ 0.949_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus A | CONFIDENT | 53452 | 3518 | 1.00 / 1.00 (1.00) | full | 0.949 | clean |
| Rhinovirus C | CONFIDENT | 24960 | 2036 | 1.00 / 1.00 (1.00) | full | 0.948 | clean |
| Rhinovirus B | LIKELY | 592 | 25 | 0.64 / 1.00 (0.64) | full | 0.792 | reads below floor — reference diverged (distant/novel strain, 99%) |

## 260610-MBTA_Da-NAS-P2

_error floor ≈ 0.944_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus C | LIKELY | 202 | 18 | 0.60 / 1.00 (0.60) | full | 0.943 | clean |
| Rhinovirus A | TRACE | 121 | 12 | 0.34 / 1.00 (0.34) | full | 0.944 | clean |

## 260611-BC-NAS-P1

_error floor ≈ 0.974_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus C | CONFIDENT | 1199 | 74 | 0.98 / 1.00 (0.98) | full | 0.937 | reads below floor — reference diverged (distant/novel strain, 100%) |
| Rhinovirus A | CONFIDENT | 1060 | 118 | 0.98 / 1.00 (0.97) | full | 0.975 | clean |
| Betacoronavirus 1 | TRACE | 3 | 2 | 0.00 / 0.00 (nan) | ORF1ab | 0.970 | clean |

## 260611-BC-NAS-P2

_error floor ≈ 0.967_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus B | CONFIDENT | 38308 | 2854 | 1.00 / 1.00 (1.00) | full | 0.965 | clean |
| Rhinovirus A | CONFIDENT | 33213 | 1907 | 0.99 / 1.00 (0.99) | full | 0.969 | clean |
| Rhinovirus C | TRACE | 5 | 5 | 0.62 / 0.81 (0.77) | full | 0.948 | reads below floor — reference diverged (distant/novel strain, 100%) |

## 260611-BC-NAS-P3

_error floor ≈ 0.965_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus A | CONFIDENT | 24097 | 1309 | 0.97 / 1.00 (0.97) | full | 0.963 | bimodal — mixture (26% below floor; relative present?) |
| Rhinovirus B | TRACE | 3 | 2 | 0.47 / 0.47 (1.00) | full | 0.965 | clean |
| Rhinovirus C | TRACE | 3 | 3 | 0.59 / 0.63 (0.94) | full | 0.952 | clean |

## 260613-MBTA_Ha-NAS-P1

_error floor ≈ 0.981_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus B | CONFIDENT | 21854 | 1543 | 0.96 / 1.00 (0.96) | full | 0.980 | clean |
| Rhinovirus A | CONFIDENT | 1973 | 148 | 0.88 / 1.00 (0.88) | full | 0.965 | reads below floor — reference diverged (distant/novel strain, 89%) |

## 260623-MBTA_Ha-NAS-P1

_error floor ≈ 0.831_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus A | CONFIDENT | 394592 | 14898 | 1.00 / 1.00 (1.00) | full | 0.833 | clean |
| Rhinovirus B | TRACE | 66 | 6 | 0.23 / 1.00 (0.23) | full | 0.980 | clean |
| Betacoronavirus 1 | TRACE | 4 | 3 | 0.00 / 0.00 (nan) | ORF1ab | 0.977 | clean |
| Rhinovirus C | TRACE | 3 | 3 | 0.73 / 0.77 (0.95) | full | 0.827 | clean |

## 260623-MBTA_Ha-NAS-P2

_error floor ≈ 0.990_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Betacoronavirus 1 | CONFIDENT | 29320 | 1327 | 0.95 / 1.00 (0.95) | ORF1ab | 0.989 | clean |
| Rhinovirus A | LIKELY | 799 | 33 | 0.44 / 1.00 (0.44) | full | 0.848 | reads below floor — reference diverged (distant/novel strain, 100%) |

## 260624-Copl-NAS-P1

_error floor ≈ 0.834_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus A | LIKELY | 34 | 11 | 0.90 / 0.99 (0.91) | full | 0.846 | clean |
| Betacoronavirus 1 | TRACE | 5 | 3 | 0.31 / 0.35 (0.88) | ORF1ab | 0.990 | clean |
| Rhinovirus C | TRACE | 3 | 2 | 0.95 / 0.68 (1.39) | full | 0.806 | clean |

## 260624-Copl-NAS-P2

_error floor ≈ 0.944_

| virus | tier | reads | dedup | breadth (obs/exp) | scope | median id | identification |
|---|---|--:|--:|--:|--|--:|---|
| Rhinovirus A | CONFIDENT | 3773 | 224 | 0.90 / 1.00 (0.90) | full | 0.943 | clean |
| Rhinovirus C | CONFIDENT | 643 | 55 | 0.80 / 1.00 (0.80) | full | 0.830 | reads below floor — reference diverged (distant/novel strain, 100%) |
| Human coronavirus 229E | LIKELY | 508 | 9 | 0.12 / 1.00 (0.12) | ORF1ab | 0.989 | clean |
| Human coronavirus HKU1 | TRACE | 12 | 2 | 0.11 / 0.69 (0.15) | ORF1ab | 0.992 | clean |

## Between-pool contamination

Per-pool consensus compared across pools (ONT error smoothed by majority-calling). High between-pool identity = candidate cross-talk; low = independent infections.

No candidates (no pair reached the identity threshold). Max between-pool identity per virus:
| species | pool pairs | min id | max id |
|---|--:|--:|--:|
| Rhinovirus A | 36 | 0.725 | 0.953 |
| Rhinovirus B | 6 | 0.740 | 0.816 |
| Rhinovirus C | 3 | 0.741 | 0.914 |

_Interpretation: same-species consensus differs substantially between pools → distinct strains → independent infections, not contamination._
