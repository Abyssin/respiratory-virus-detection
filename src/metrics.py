"""Confidence math for presence + identification.

Presence:
  - observed vs expected breadth (Lander-Waterman: E[breadth]=1-e^-c)
  - coverage depth profile + evenness
  - deduped fragment floor via endpoint-jitter-aware collapsing

Identification:
  - empirical error floor (modal identity of clean, species-resolved reads):
    ONT identity is capped by sequencing error, so correctly-matched reads pile
    at the floor. A species peaking below it is diverged (relative / mis-ID);
    a bimodal identity distribution signals a mixture.
"""
from __future__ import annotations

import numpy as np

# Coronavirus ORF1ab windows (0-based, [start,end)). ORF1ab is only on the full
# genomic RNA, so scoping breadth/evenness here dodges the 3' sgRNA pile-up.
# Fallback for unknown CoV refs: 5' 67% of the genome.
ORF1AB_KNOWN = {
    "NC_045512": (265, 21555),   # SARS-CoV-2
    "NC_002645": (293, 20571),   # HCoV-229E (approx)
    "NC_006577": (205, 21753),   # HCoV-HKU1 (approx)
    "NC_005831": (287, 20568),   # HCoV-NL63 (approx)
    "NC_006213": (210, 21744),   # HCoV-OC43 (approx)
}


def orf1ab_window(accession: str, ref_len: int) -> tuple[int, int]:
    key = accession.split(".")[0]
    if key in ORF1AB_KNOWN:
        s, e = ORF1AB_KNOWN[key]
        return s, min(e, ref_len)
    return 0, int(0.67 * ref_len)


def depth_array(intervals, ref_len: int) -> np.ndarray:
    """intervals: iterable of (start, end) half-open on the reference."""
    d = np.zeros(ref_len + 1, dtype=np.int32)
    for s, e in intervals:
        s = max(0, min(s, ref_len))
        e = max(0, min(e, ref_len))
        if e > s:
            d[s] += 1
            d[e] -= 1
    return np.cumsum(d)[:ref_len]


def breadth_observed(depth: np.ndarray, window=None) -> float:
    d = depth if window is None else depth[window[0]:window[1]]
    return float((d > 0).mean()) if d.size else 0.0


def breadth_expected(intervals, ref_len: int, window=None) -> float:
    """1 - e^-c, c = mean depth over the window (Lander-Waterman)."""
    if window is None:
        wlen = ref_len
        covered_bases = sum(min(e, ref_len) - max(s, 0)
                            for s, e in intervals if e > s)
    else:
        w0, w1 = window
        wlen = w1 - w0
        covered_bases = sum(min(e, w1) - max(s, w0)
                            for s, e in intervals if min(e, w1) > max(s, w0))
    if wlen <= 0:
        return 0.0
    c = covered_bases / wlen
    return float(1.0 - np.exp(-c))


def evenness(depth: np.ndarray, window=None) -> float:
    """1 - Gini of depth over covered positions (1.0 = perfectly even)."""
    d = depth if window is None else depth[window[0]:window[1]]
    d = d[d > 0].astype(float)
    if d.size < 2:
        return float("nan")
    d.sort()
    n = d.size
    cum = np.cumsum(d)
    gini = (n + 1 - 2 * (cum.sum() / cum[-1])) / n
    return float(1.0 - gini)


def estimate_error_floor(identities: np.ndarray) -> float:
    """Modal identity of clean reads ~ the sequencing error floor.

    KDE over [0.6,1.0]; return the location of the dominant peak.
    """
    x = np.asarray(identities, float)
    x = x[(x >= 0.6) & (x <= 1.0)]
    if x.size < 5:
        return float(np.median(x)) if x.size else float("nan")
    from scipy.stats import gaussian_kde
    grid = np.linspace(x.min(), 1.0, 400)
    try:
        kde = gaussian_kde(x, bw_method=0.15)
        return float(grid[np.argmax(kde(grid))])
    except np.linalg.LinAlgError:
        return float(np.median(x))


def identity_summary(identities: np.ndarray, floor: float) -> dict:
    x = np.asarray(identities, float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return dict(n=0, median=float("nan"), frac_below_floor=float("nan"),
                    bimodality=float("nan"))
    # bimodality coefficient: (skew^2 + 1) / kurtosis ; > ~0.555 hints bimodal
    from scipy.stats import skew, kurtosis
    if x.size >= 8:
        g = skew(x); k = kurtosis(x, fisher=False)
        bc = (g * g + 1.0) / k if k > 0 else float("nan")
    else:
        bc = float("nan")
    below = float((x < floor - 0.01).mean()) if np.isfinite(floor) else float("nan")
    return dict(n=int(x.size), median=float(np.median(x)),
                frac_below_floor=below, bimodality=float(bc))


# ---- deduplication / jitter -------------------------------------------------

def _pairwise_offsets(fixed: np.ndarray, vary: np.ndarray, win: int,
                      max_per_win: int = 80) -> np.ndarray:
    """Signed Δvary for pairs of reads whose `fixed` endpoint is within `win`.

    The spec's construction: hold one end ~fixed, look at the spread of the
    other end. For a pair of copies of one molecule, vary = e0 + N(0,sigma)
    each, so Δvary ~ N(0, 2*sigma^2): a bell of width sigma*sqrt(2) centred on
    0. Unrelated reads that merely share a start give large Δvary (flat wings).
    Uses ALL pairs (not nearest-neighbour), so the bell width does not shrink as
    copy number grows. Pairs per read are capped for saturated piles.
    """
    order = np.argsort(fixed, kind="mergesort")
    fs = fixed[order]
    vs = vary[order]
    n = fs.size
    deltas = []
    lo = 0
    for i in range(n):
        while fs[i] - fs[lo] > win:
            lo += 1
        a = max(lo, i - max_per_win)   # pair i with recent in-window reads
        vi = vs[i]
        for j in range(a, i):
            deltas.append(vs[j] - vi)
    return np.asarray(deltas, float)


def measure_jitter(intervals, win: int = 6, central: int = 40) -> dict:
    """Estimate start- and end-jitter from endpoint-offset distributions.

    Returns jitter_start, jitter_end (bell sigma in bp), dup_frac (share of
    same-fixed pairs falling in the bell = a duplication proxy), and the raw
    signed-offset arrays for plotting. Sigma is taken from the central bell
    (|Δ| <= central) as std/sqrt(2); the flat background outside the bell is
    excluded. ~0 if there is no resolvable duplication bell.
    """
    if len(intervals) < 8:
        return dict(jitter_start=0.0, jitter_end=0.0, dup_frac=0.0,
                    d_start=np.array([]), d_end=np.array([]))
    iv = np.asarray(intervals, float)
    starts, ends = iv[:, 0], iv[:, 1]

    def sigma(deltas):
        if deltas.size < 8:
            return 0.0, 0.0
        bell = deltas[np.abs(deltas) <= central]
        if bell.size < 8:
            return 0.0, 0.0
        dup_frac = bell.size / deltas.size
        # Robust (MAD) width, not std: real ONT endpoint distributions are a
        # sharp spike of near-exact duplicates plus a few coincidental-pair
        # outliers in the tail. std is inflated by those outliers (-> dedup
        # over-collapses); MAD tracks the true spike. For pairwise Δ~N(0,σ√2),
        # σ = MAD / (0.6745·√2).
        mad = float(np.median(np.abs(bell - np.median(bell))))
        return mad / (0.6745 * np.sqrt(2.0)), dup_frac

    d_end = _pairwise_offsets(starts, ends, win)     # fix start, vary end
    d_start = _pairwise_offsets(ends, starts, win)   # fix end, vary start
    j_end, f_end = sigma(d_end)
    j_start, f_start = sigma(d_start)
    return dict(jitter_start=j_start, jitter_end=j_end,
                dup_frac=max(f_start, f_end), d_start=d_start, d_end=d_end)


def dedup_count(intervals, jitter_start: float, jitter_end: float,
                k: float = 4.5) -> int:
    """Count unique fragments: collapse intervals whose start AND end match
    within k*jitter (a molecule floor for a saturated locus).

    jitter is the per-end sigma; two copies of a molecule differ by ~sigma*sqrt2
    per end, so k~4.5 (>3*sqrt2) captures ~all duplicate pairs.

    Spatial-grid implementation: bucket each fragment into a (start,end) cell of
    side = tolerance and only compare against kept representatives in the 3x3
    neighbouring cells. O(n) for well-distributed data (vs the naive
    O(n*n_unique) all-pairs greedy, which stalls on 10^5-read pools).
    """
    tol_s = max(2.0, k * jitter_start)
    tol_e = max(2.0, k * jitter_end)
    grid: dict[tuple[int, int], list[tuple[float, float]]] = {}
    kept = 0
    for s, e in intervals:
        cs, ce = int(s // tol_s), int(e // tol_e)
        dup = False
        for dcs in (-1, 0, 1):
            for dce in (-1, 0, 1):
                for rs, re in grid.get((cs + dcs, ce + dce), ()):
                    if abs(s - rs) <= tol_s and abs(e - re) <= tol_e:
                        dup = True
                        break
                if dup:
                    break
            if dup:
                break
        if not dup:
            grid.setdefault((cs, ce), []).append((s, e))
            kept += 1
    return kept
