"""Multi-sample GC-MS statistics: are two or more samples different?

app/comparison.py compares only the first two runs and gives no p-values. This module adds,
for every run of a job (up to MAX_SAMPLES):

1. All-pairs similarity (TIC Pearson r, Total Ion Spectrum cosine, peak overlap, matched-peak
   spectral cosine, feature-profile similarity) and a hierarchical clustering of the runs.
2. A cross-sample feature table: peaks aligned across all runs by retention time (after the
   existing alignment shift) and mass spectrum, with each feature's area % in every run.
3. Group statistics when runs carry group labels (same label = replicates):
   - PERMANOVA (Anderson 2001) on Bray-Curtis distances between the feature profiles, with
     an exact permutation test when the number of distinct regroupings is small;
   - per-feature Welch t-test (2 groups) or one-way ANOVA (3+ groups) on log2 area %, with
     Benjamini-Hochberg false discovery rate;
   - PCA of the runs, volcano data and a plain-language verdict.

app/gcms.py and app/comparison.py stay byte-identical to Invoka's; this module only imports
their helpers. The Total Ion Spectra that gcms.py computes but does not return are captured by
`analyze_gcms_files_with_tis` (see there).
"""

from __future__ import annotations

import itertools
import math
import threading
import warnings
from pathlib import Path
from typing import Any, Callable

import numpy as np
from scipy import stats as sps
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

import app.gcms as gcms_module
from app.comparison import (
    _compute_tic_comparison,
    _cosine_similarity,
    _match_peaks_between_samples,
    _spectrum_cosine,
)

MAX_SAMPLES = 10
FEATURE_RT_TOLERANCE_MIN = 0.1  # after the cross-correlation alignment shift
FEATURE_MIN_SPECTRAL_COSINE = 0.7  # two peaks with spectra must look alike to be one feature
ALPHA = 0.05
EXACT_PERMUTATION_LIMIT = 10000  # enumerate every regrouping up to this many
RANDOM_PERMUTATIONS = 999
PERMUTATION_SEED = 20240531
TOP_FEATURES_IN_VERDICT = 3


# --------------------------------------------------------------------------------------------
# Capturing the Total Ion Spectra
# --------------------------------------------------------------------------------------------

_capture = threading.local()
_original_compare = gcms_module.compute_sample_comparison


def _compare_and_keep_tis(samples: list[dict[str, Any]], sample_tis_arrays: list[np.ndarray]) -> Any:
    if getattr(_capture, "active", False):
        _capture.tis = list(sample_tis_arrays)
    return _original_compare(samples, sample_tis_arrays)


# gcms.analyze_gcms_files hands every run's 1-Da Total Ion Spectrum to compute_sample_comparison
# and then drops it. Wrapping that call (per thread) keeps them without re-reading the files.
gcms_module.compute_sample_comparison = _compare_and_keep_tis


def analyze_gcms_files_with_tis(
    file_paths: list[Path], noise_threshold_percent: float, display_names: list[str] | None
) -> tuple[dict[str, Any], list[np.ndarray]]:
    """gcms.analyze_gcms_files plus the per-run Total Ion Spectra (empty list for one file)."""
    _capture.active = True
    _capture.tis = []
    try:
        output = gcms_module.analyze_gcms_files(file_paths, noise_threshold_percent, display_names)
        return output, list(_capture.tis)
    finally:
        _capture.active = False
        _capture.tis = []


# --------------------------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------------------------


def _r(x: float | None, digits: int = 4) -> float | None:
    if x is None or not math.isfinite(float(x)):
        return None
    return round(float(x), digits)


def _fmt_p(p: float | None, name: str = "p") -> str:
    """'p = 0.012', 'p < 0.001' or 'p = 0.41'."""
    if p is None:
        return f"{name} = n/a"
    if p < 0.001:
        return f"{name} < 0.001"
    return f"{name} = {p:.3f}" if p < 0.1 else f"{name} = {p:.2f}"


def bh_fdr(p_values: list[float]) -> list[float]:
    """Benjamini-Hochberg adjusted p-values (q-values), in the input order."""
    p = np.asarray(p_values, dtype=np.float64)
    m = p.size
    if m == 0:
        return []
    order = np.argsort(p)
    ranked = p[order] * m / np.arange(1, m + 1)
    q_sorted = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(m)
    q[order] = np.clip(q_sorted, 0.0, 1.0)
    return [float(v) for v in q]


def bray_curtis_matrix(profiles: np.ndarray) -> np.ndarray:
    """Pairwise Bray-Curtis dissimilarity between rows (non-negative abundances)."""
    n = profiles.shape[0]
    out = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            denom = float(np.sum(profiles[i]) + np.sum(profiles[j]))
            d = float(np.sum(np.abs(profiles[i] - profiles[j])) / denom) if denom > 0 else 0.0
            out[i, j] = out[j, i] = d
    return out


def _peak_label(feature: dict[str, Any]) -> str:
    return feature.get("name") or f"peak at {feature['rt_min']:.2f} min"


# --------------------------------------------------------------------------------------------
# Feature table (cross-sample peak alignment)
# --------------------------------------------------------------------------------------------


def build_feature_table(samples: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Align the integrated peaks of all runs into features.

    Peaks are taken largest first; each joins the feature with the closest aligned retention
    time (within FEATURE_RT_TOLERANCE_MIN) that has no peak from its run yet and, when both
    have spectra, a spectral cosine of at least FEATURE_MIN_SPECTRAL_COSINE. Otherwise it starts
    a new feature. A run without the feature gets area 0.
    """
    n = len(samples)
    peaks: list[dict[str, Any]] = []
    for s_idx, sample in enumerate(samples):
        shift_min = float(sample.get("shift_seconds", 0.0)) / 60.0
        spectra = {sp["peak_number"]: sp.get("spectrum_data") or [] for sp in (sample.get("top_spectra_data") or [])}
        for q in sample.get("quantitative_report") or []:
            peaks.append(
                {
                    "sample": s_idx,
                    "peak_number": q["peak_number"],
                    "rt": float(q["rt_minutes"]) + shift_min,
                    "area": float(q.get("area_percent") or 0.0),
                    "spectrum": spectra.get(q["peak_number"]) or None,
                }
            )
    peaks.sort(key=lambda p: -p["area"])

    features: list[dict[str, Any]] = []
    for pk in peaks:
        best: tuple[float, int, float | None] | None = None
        for f_idx, feat in enumerate(features):
            if pk["sample"] in feat["members"]:
                continue
            rt_diff = abs(feat["rt"] - pk["rt"])
            if rt_diff > FEATURE_RT_TOLERANCE_MIN:
                continue
            cos = None
            if pk["spectrum"] and feat["spectrum"]:
                cos = _spectrum_cosine(pk["spectrum"], feat["spectrum"])
                if cos is not None and cos < FEATURE_MIN_SPECTRAL_COSINE:
                    continue
            score = rt_diff / FEATURE_RT_TOLERANCE_MIN + (1.0 - cos if cos is not None else 0.5)
            if best is None or score < best[0]:
                best = (score, f_idx, cos)
        if best is None:
            features.append(
                {
                    "members": {pk["sample"]: pk},
                    "rt": pk["rt"],
                    "spectrum": pk["spectrum"],
                    "rep_sample": pk["sample"],
                    "rep_peak": pk["peak_number"],
                    "cosines": [],
                }
            )
            continue
        feat = features[best[1]]
        feat["members"][pk["sample"]] = pk
        feat["rt"] = float(np.mean([m["rt"] for m in feat["members"].values()]))
        if best[2] is not None:
            feat["cosines"].append(best[2])
        if not feat["spectrum"] and pk["spectrum"]:
            feat["spectrum"], feat["rep_sample"], feat["rep_peak"] = pk["spectrum"], pk["sample"], pk["peak_number"]

    features.sort(key=lambda f: f["rt"])
    table: list[dict[str, Any]] = []
    for k, feat in enumerate(features, start=1):
        rts = [m["rt"] for m in feat["members"].values()]
        spectrum = feat["spectrum"] or []
        base = max(spectrum, key=lambda p: p.get("relative_intensity", 0.0)) if spectrum else None
        table.append(
            {
                "id": f"F{k}",
                "rt_min": round(feat["rt"], 3),
                "rt_spread_min": round(max(rts) - min(rts), 3),
                "areas": [round(feat["members"][i]["area"], 3) if i in feat["members"] else 0.0 for i in range(n)],
                "detected": [i in feat["members"] for i in range(n)],
                "n_detected": len(feat["members"]),
                "peak_numbers": [feat["members"][i]["peak_number"] if i in feat["members"] else None for i in range(n)],
                "base_peak_mz": round(float(base["mz"]), 1) if base else None,
                "spectral_consistency": _r(float(np.mean(feat["cosines"])), 3) if feat["cosines"] else None,
                "name": None,
                "match_score": None,
                "name_source": None,
                "_spectrum": spectrum,
                "_rep": (feat["rep_sample"], feat["rep_peak"]),
            }
        )
    return table


def name_features(
    features: list[dict[str, Any]],
    library_matches: list[dict[str, Any]] | None,
    match_spectra: Callable[[list[dict[str, Any]]], list[dict[str, Any]]] | None,
) -> None:
    """Names from the first run's library matches; other features by matching their spectrum."""
    by_peak = {m.get("peak_number"): m for m in (library_matches or []) if m.get("match_name")}
    unnamed: list[dict[str, Any]] = []
    for f in features:
        first_peak = f["peak_numbers"][0] if f["peak_numbers"] else None
        m = by_peak.get(first_peak) if first_peak is not None else None
        if m:
            f["name"], f["match_score"], f["name_source"] = m["match_name"], m.get("match_score"), "library (sample 1)"
        elif f["_spectrum"]:
            unnamed.append(f)
    if match_spectra is None or not unnamed:
        return
    queries = [{"peak_number": i, "spectrum_data": f["_spectrum"]} for i, f in enumerate(unnamed)]
    try:
        hits = match_spectra(queries)
    except Exception:  # identification is a bonus: never fail the statistics over it
        return
    for hit in hits:
        f = unnamed[hit["peak_number"]]
        f["name"], f["match_score"], f["name_source"] = hit.get("match_name"), hit.get("match_score"), "library"


# --------------------------------------------------------------------------------------------
# Pairwise similarity and clustering
# --------------------------------------------------------------------------------------------


def _pairwise(samples: list[dict[str, Any]], tis: list[np.ndarray], profiles: np.ndarray) -> dict[str, Any]:
    n = len(samples)
    tic = np.eye(n)
    tis_cos: list[list[float | None]] = [[1.0 if i == j else None for j in range(n)] for i in range(n)]
    jac = np.eye(n)
    spec: list[list[float | None]] = [[1.0 if i == j else None for j in range(n)] for i in range(n)]
    have_tis = len(tis) == n and all(t is not None and t.size > 0 for t in tis)
    for i in range(n):
        for j in range(i + 1, n):
            tic[i, j] = tic[j, i] = _compute_tic_comparison(samples[i], samples[j])["pearson_r"]
            if have_tis:
                size = max(tis[i].size, tis[j].size)
                a, b = np.zeros(size), np.zeros(size)
                a[: tis[i].size], b[: tis[j].size] = tis[i], tis[j]
                tis_cos[i][j] = tis_cos[j][i] = round(_cosine_similarity(a, b), 4)
            pm = _match_peaks_between_samples(samples[i], samples[j])
            jac[i, j] = jac[j, i] = pm["jaccard_overlap"]
            spec[i][j] = spec[j][i] = pm["mean_spectral_cosine"]
    profile = 1.0 - bray_curtis_matrix(profiles)

    def mat(m: np.ndarray) -> list[list[float | None]]:
        return [[_r(v) for v in row] for row in m]

    metrics = [
        {
            "key": "profile_similarity",
            "label": "Peak profile similarity",
            "description": "1 - Bray-Curtis distance between the runs' peak area % (aligned features). "
            "The same distance the group test uses.",
            "matrix": mat(profile),
        },
        {
            "key": "tic_pearson",
            "label": "TIC correlation (Pearson r)",
            "description": "Correlation of the aligned total ion chromatograms.",
            "matrix": mat(tic),
        },
    ]
    if have_tis:
        metrics.append(
            {
                "key": "tis_cosine",
                "label": "Total Ion Spectrum cosine",
                "description": "Cosine similarity of the mass spectra summed over the whole run.",
                "matrix": tis_cos,
            }
        )
    metrics += [
        {
            "key": "peak_jaccard",
            "label": "Shared peaks (Jaccard)",
            "description": "Peaks matched by retention time / all peaks of the two runs.",
            "matrix": mat(jac),
        },
        {
            "key": "spectral_cosine",
            "label": "Matched-peak spectral cosine",
            "description": "Mean cosine similarity of the mass spectra of retention-time matched peaks.",
            "matrix": spec,
        },
    ]
    return {"metrics": metrics, "profile_distance": 1.0 - profile}


def _clustering(distance: np.ndarray) -> dict[str, Any]:
    n = distance.shape[0]
    if n < 2:
        return {"order": list(range(n)), "merges": [], "dendrogram": None}
    if n == 2:
        return {
            "method": "average linkage (UPGMA)",
            "distance": "Bray-Curtis on peak area %",
            "order": [0, 1],
            "merges": [{"a": 0, "b": 1, "height": _r(distance[0, 1])}],
            "dendrogram": None,
        }
    condensed = squareform(np.clip((distance + distance.T) / 2.0, 0.0, None), checks=False)
    z = linkage(condensed, method="average")
    d = dendrogram(z, no_plot=True)
    return {
        "method": "average linkage (UPGMA)",
        "distance": "Bray-Curtis on peak area %",
        "order": [int(i) for i in d["leaves"]],
        "merges": [{"a": int(r[0]), "b": int(r[1]), "height": _r(r[2]), "size": int(r[3])} for r in z],
        # Plot coordinates: leaf k sits at x = 5 + 10k (scipy's convention), y = merge height.
        "dendrogram": {
            "icoord": [[round(v, 3) for v in row] for row in d["icoord"]],
            "dcoord": [[round(v, 5) for v in row] for row in d["dcoord"]],
        },
    }


def _pca(matrix: np.ndarray) -> tuple[np.ndarray, list[float]]:
    centered = matrix - matrix.mean(axis=0)
    if centered.shape[0] < 2 or centered.shape[1] < 1 or not np.any(centered):
        return np.zeros((matrix.shape[0], 2)), [0.0, 0.0]
    u, s, _ = np.linalg.svd(centered, full_matrices=False)
    scores = u * s
    var = s**2
    ratio = var / var.sum() if var.sum() > 0 else np.zeros_like(var)
    out = np.zeros((matrix.shape[0], 2))
    k = min(2, scores.shape[1])
    out[:, :k] = scores[:, :k]
    return out, [float(ratio[0]) if ratio.size > 0 else 0.0, float(ratio[1]) if ratio.size > 1 else 0.0]


# --------------------------------------------------------------------------------------------
# PERMANOVA
# --------------------------------------------------------------------------------------------


def _pseudo_f(d2: np.ndarray, onehot: np.ndarray, sizes: np.ndarray, sst: float) -> tuple[np.ndarray, np.ndarray]:
    """Pseudo-F and R² for a batch of groupings. onehot: (K, N, G)."""
    n, g = d2.shape[0], sizes.size
    within = np.einsum("kng,nm,kmg->kg", onehot, d2, onehot) / 2.0  # sum of d² inside each group
    ssw = np.sum(within / sizes, axis=1)
    ssa = sst - ssw
    with np.errstate(divide="ignore", invalid="ignore"):
        f = (ssa / (g - 1)) / (ssw / (n - g))
    f = np.where(ssw <= 1e-15 * max(sst, 1e-300), np.where(ssa > 1e-15 * max(sst, 1e-300), np.inf, np.nan), f)
    r2 = ssa / sst if sst > 0 else np.zeros_like(ssa)
    return f, r2


def _all_groupings(labels: np.ndarray, sizes: list[int]) -> list[np.ndarray]:
    """Every assignment of N runs to groups of the given sizes (labelled groups)."""
    n = labels.size
    out: list[np.ndarray] = []

    def rec(remaining: list[int], g: int, current: np.ndarray) -> None:
        if g == len(sizes) - 1:
            done = current.copy()
            done[remaining] = g
            out.append(done)
            return
        for combo in itertools.combinations(remaining, sizes[g]):
            nxt = current.copy()
            nxt[list(combo)] = g
            rec([r for r in remaining if r not in combo], g + 1, nxt)

    rec(list(range(n)), 0, np.full(n, -1))
    return out


def distinct_partitions(sizes: list[int]) -> int:
    """Number of distinct ways to split the runs into groups of these sizes (unlabelled groups:
    swapping two equal-size groups gives the same split and the same test statistic)."""
    total = math.factorial(sum(sizes))
    for s in sizes:
        total //= math.factorial(s)
    for count in {s: sizes.count(s) for s in sizes}.values():
        total //= math.factorial(count)
    return total


def permanova(distance: np.ndarray, labels: np.ndarray) -> dict[str, Any]:
    """One-way PERMANOVA (Anderson 2001): pseudo-F, R² and permutation p-value."""
    n = labels.size
    g = int(labels.max()) + 1
    sizes = np.bincount(labels, minlength=g).astype(np.float64)
    d2 = distance**2
    sst = float(np.sum(np.triu(d2, 1))) / n

    def onehot(batch: np.ndarray) -> np.ndarray:
        return (batch[:, :, None] == np.arange(g)[None, None, :]).astype(np.float64)

    f_obs_arr, r2_arr = _pseudo_f(d2, onehot(labels[None, :]), sizes, sst)
    f_obs, r2 = float(f_obs_arr[0]), float(r2_arr[0])

    size_list = [int(s) for s in sizes]
    assignments = math.factorial(n)
    for s in size_list:
        assignments //= math.factorial(s)
    partitions = distinct_partitions(size_list)

    if sst <= 0 or math.isnan(f_obs):
        return {
            "pseudo_f": None,
            "r_squared": 0.0,
            "p_value": 1.0,
            "permutations": 0,
            "exact": True,
            "distinct_partitions": partitions,
            "min_possible_p": _r(1.0 / partitions, 4),
            "note": "All runs have the same peak profile: there is no variation to test.",
        }

    if assignments <= EXACT_PERMUTATION_LIMIT:
        batch = np.stack(_all_groupings(labels, size_list))
        f_perm, _ = _pseudo_f(d2, onehot(batch), sizes, sst)
        hits = int(np.sum(_ge(f_perm, f_obs)))
        p = hits / batch.shape[0]
        exact, n_perm = True, int(batch.shape[0])
        min_p = 1.0 / partitions
    else:
        rng = np.random.default_rng(PERMUTATION_SEED)
        batch = np.stack([rng.permutation(labels) for _ in range(RANDOM_PERMUTATIONS)])
        f_perm, _ = _pseudo_f(d2, onehot(batch), sizes, sst)
        hits = int(np.sum(_ge(f_perm, f_obs)))
        p = (hits + 1) / (RANDOM_PERMUTATIONS + 1)
        exact, n_perm = False, RANDOM_PERMUTATIONS
        min_p = max(1.0 / (RANDOM_PERMUTATIONS + 1), 1.0 / partitions)

    return {
        "pseudo_f": _r(f_obs, 3) if math.isfinite(f_obs) else None,
        "pseudo_f_infinite": bool(math.isinf(f_obs)),
        "r_squared": _r(r2, 4),
        "p_value": _r(p, 4),
        "permutations": n_perm,
        "exact": exact,
        "distinct_partitions": partitions,
        "min_possible_p": _r(min_p, 4),
        "note": None,
    }


def _ge(values: np.ndarray, ref: float) -> np.ndarray:
    if math.isinf(ref):
        return np.isinf(values)
    return np.nan_to_num(values, nan=-np.inf) >= ref * (1.0 - 1e-9)


def min_p_explanation(sizes: list[int], min_p: float) -> str:
    split = " vs ".join(str(s) for s in sizes)
    k = distinct_partitions(sizes)
    text = (
        f"With {split} runs there are only {k} distinct ways to split the runs into these groups, "
        f"so the smallest p-value a permutation test can give is 1/{k} = {min_p:.3g}."
    )
    if min_p > ALPHA:
        need = _replicates_needed(len(sizes))
        text += (
            f" It can never reach p < {ALPHA}, whatever the data. "
            f"Run at least {need} replicates per group for a test that can show a difference."
        )
    return text


def _replicates_needed(n_groups: int) -> int:
    for r in range(2, 20):
        if 1.0 / distinct_partitions([r] * n_groups) < ALPHA:
            return r
    return 20


# --------------------------------------------------------------------------------------------
# Per-feature tests
# --------------------------------------------------------------------------------------------


def _feature_tests(
    features: list[dict[str, Any]], labels: np.ndarray, group_names: list[str], offset: float
) -> list[dict[str, Any]]:
    g = len(group_names)
    sizes = np.bincount(labels, minlength=g)
    design_ok = bool(np.all(sizes >= 2))
    results: list[dict[str, Any]] = []
    for f in features:
        areas = np.asarray(f["areas"], dtype=np.float64)
        detected = np.asarray(f["detected"], dtype=bool)
        logs = np.log2(areas + offset)
        means = [float(np.mean(areas[labels == k])) for k in range(g)]
        sds = [float(np.std(areas[labels == k], ddof=1)) if sizes[k] > 1 else None for k in range(g)]
        det = [int(np.sum(detected[labels == k])) for k in range(g)]
        if g == 2:
            lfc = math.log2((means[1] + offset) / (means[0] + offset))
            between = [group_names[0], group_names[1]]
        else:
            hi, lo = int(np.argmax(means)), int(np.argmin(means))
            lfc = math.log2((means[hi] + offset) / (means[lo] + offset))
            between = [group_names[lo], group_names[hi]]
        row: dict[str, Any] = {
            "feature_id": f["id"],
            "group_means": [_r(m, 3) for m in means],
            "group_sds": [_r(s, 3) for s in sds],
            "group_detected": det,
            "log2_fold_change": _r(lfc, 3),
            "fold_change_between": between,
            "statistic": None,
            "p_value": None,
            "q_value": None,
            "neg_log10_p": None,
            "testable": False,
            "reason": None,
            "significant": False,
        }
        if not design_ok:
            row["reason"] = "A group has a single run: no replicate variation to test against."
        elif f["n_detected"] < 2:
            row["reason"] = "Seen in only one run."
        else:
            groups = [logs[labels == k] for k in range(g)]
            variances = [float(np.var(x, ddof=1)) for x in groups]
            if all(v <= 1e-12 for v in variances):
                same = all(abs(float(np.mean(x)) - float(np.mean(groups[0]))) < 1e-9 for x in groups)
                if same:
                    row.update(testable=True, statistic=0.0, p_value=1.0)
                else:
                    row["reason"] = "Identical values inside every group: the test needs replicate variation."
            else:
                with warnings.catch_warnings():  # near-identical replicates: scipy warns, the result stands
                    warnings.simplefilter("ignore", RuntimeWarning)
                    if g == 2:
                        stat, p = sps.ttest_ind(groups[1], groups[0], equal_var=False)
                    else:
                        stat, p = sps.f_oneway(*groups)
                if np.isfinite(p):
                    row.update(testable=True, statistic=_r(float(stat), 3), p_value=float(p))
                else:
                    row["reason"] = "The test could not be computed for this peak."
        results.append(row)

    tested = [r for r in results if r["testable"]]
    for r, q in zip(tested, bh_fdr([r["p_value"] for r in tested])):
        r["q_value"] = _r(q, 5)
        r["significant"] = bool(q < ALPHA)
        r["neg_log10_p"] = _r(-math.log10(max(r["p_value"], 1e-300)), 3)
        r["p_value"] = _r(r["p_value"], 6)
    return results


# --------------------------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------------------------


def _group_labels(groups: list[str] | None, n: int) -> tuple[list[str] | None, np.ndarray | None]:
    if not groups or len(groups) != n:
        return None, None
    names: list[str] = []
    for g in groups:
        if g not in names:
            names.append(g)
    return names, np.asarray([names.index(g) for g in groups], dtype=np.int64)


def groups_for_samples(
    samples: list[dict[str, Any]], display_names: list[str], groups: list[str] | None
) -> list[str] | None:
    """Group label of each analysed run. Runs that failed are missing from `samples`, so the
    labels (given per uploaded file) are matched by file name, in order."""
    if not groups or len(groups) != len(display_names):
        return None
    used: set[int] = set()
    out: list[str] = []
    for s in samples:
        for i, name in enumerate(display_names):
            if i not in used and name == s.get("filename"):
                used.add(i)
                out.append(groups[i])
                break
        else:
            return None
    return out


def compute_gcms_statistics(
    samples: list[dict[str, Any]],
    tis_arrays: list[np.ndarray],
    groups: list[str] | None = None,
    library_matches: list[dict[str, Any]] | None = None,
    match_spectra: Callable[[list[dict[str, Any]]], list[dict[str, Any]]] | None = None,
) -> dict[str, Any]:
    """{"multi_comparison": ..., "group_statistics": ...} for 2+ runs; both None for one run."""
    if len(samples) < 2:
        return {"multi_comparison": None, "group_statistics": None}

    note = None
    if len(samples) > MAX_SAMPLES:
        note = f"Only the first {MAX_SAMPLES} runs are compared."
        samples = samples[:MAX_SAMPLES]
        tis_arrays = tis_arrays[:MAX_SAMPLES]
        groups = groups[:MAX_SAMPLES] if groups else None

    n = len(samples)
    names = [s["filename"] for s in samples]
    group_names, labels = _group_labels(groups, n)

    features = build_feature_table(samples)
    name_features(features, library_matches, match_spectra)
    profiles = np.asarray([[f["areas"][i] for f in features] for i in range(n)], dtype=np.float64)
    if profiles.size == 0:
        profiles = np.zeros((n, 1))

    nonzero = profiles[profiles > 0]
    offset = max(float(nonzero.min()) / 2.0, 1e-3) if nonzero.size else 1e-3
    log_profiles = np.log2(profiles + offset)

    pair = _pairwise(samples, tis_arrays, profiles)
    distance = pair["profile_distance"]
    clustering = _clustering(distance)
    scores, var_ratio = _pca(log_profiles)

    pca = {
        "method": "PCA of log2(area % + offset) of the aligned features, mean-centred",
        "explained_variance_ratio": [_r(v) for v in var_ratio],
        "scores": [
            {
                "sample_index": i,
                "sample_name": names[i],
                "group": groups[i] if group_names else None,
                "pc1": _r(scores[i, 0]),
                "pc2": _r(scores[i, 1]),
            }
            for i in range(n)
        ],
    }

    sims = [(1.0 - distance[i, j], i, j) for i in range(n) for j in range(i + 1, n)]
    most, least = max(sims), min(sims)
    similarity_summary = (
        f"Most alike: {names[most[1]]} and {names[most[2]]} (profile similarity {most[0]:.2f}). "
        f"Least alike: {names[least[1]]} and {names[least[2]]} ({least[0]:.2f})."
        if n > 2
        else f"Profile similarity of the two runs: {most[0]:.2f} (1 = identical peak areas)."
    )

    public_features = [{k: v for k, v in f.items() if not k.startswith("_")} for f in features]
    multi = {
        "sample_names": names,
        "groups": groups if group_names else None,
        "n_samples": n,
        "note": note,
        "feature_alignment": {
            "rt_tolerance_min": FEATURE_RT_TOLERANCE_MIN,
            "min_spectral_cosine": FEATURE_MIN_SPECTRAL_COSINE,
            "area_measure": "area % (each peak's share of its run's total peak area)",
            "log_offset": _r(offset, 5),
        },
        "features": public_features,
        "pairwise": pair["metrics"],
        "clustering": clustering,
        "pca": pca,
        "similarity_summary": similarity_summary,
    }

    stats_out = _group_statistics(public_features, names, groups, group_names, labels, distance, offset)
    return {"multi_comparison": multi, "group_statistics": stats_out}


def _not_tested(reason: str, advice: str, groups_info: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    return {
        "status": "not_tested",
        "groups": groups_info or [],
        "permanova": None,
        "feature_tests": None,
        "feature_results": [],
        "verdict": {
            "level": "not_tested",
            "headline": "No statistical test: " + reason,
            "details": [advice],
            "caveats": [],
        },
    }


def _group_statistics(
    features: list[dict[str, Any]],
    names: list[str],
    groups: list[str] | None,
    group_names: list[str] | None,
    labels: np.ndarray | None,
    distance: np.ndarray,
    offset: float,
) -> dict[str, Any]:
    advice = (
        "Single runs can only be compared by similarity. To test whether samples differ, run each "
        "sample several times (replicate injections or extractions) and give the replicates the same "
        "group name; 4 or more per group are needed for p < 0.05 with two groups."
    )
    if group_names is None or labels is None:
        return _not_tested("no groups were given.", advice)

    n = labels.size
    sizes = [int(s) for s in np.bincount(labels, minlength=len(group_names))]
    groups_info = []
    for k, gname in enumerate(group_names):
        idx = [i for i in range(n) if labels[i] == k]
        within = [distance[i, j] for a, i in enumerate(idx) for j in idx[a + 1 :]]
        groups_info.append(
            {
                "name": gname,
                "n": sizes[k],
                "sample_indices": idx,
                "samples": [names[i] for i in idx],
                "mean_within_distance": _r(float(np.mean(within))) if within else None,
            }
        )
    if len(group_names) < 2:
        return _not_tested("all runs are in one group.", "Give the runs of each sample type their own group name.", groups_info)
    if n <= len(group_names):
        return _not_tested("every group has a single run.", advice, groups_info)

    perm = permanova(distance, labels)
    min_p = perm["min_possible_p"] or 1.0
    design = {
        "group_sizes": sizes,
        "distinct_partitions": perm["distinct_partitions"],
        "min_possible_p": perm["min_possible_p"],
        "can_reach_alpha": bool(min_p < ALPHA),
        "explanation": min_p_explanation(sizes, min_p),
    }

    feature_results = _feature_tests(features, labels, group_names, offset)
    tested = [r for r in feature_results if r["testable"]]
    significant = sorted((r for r in tested if r["significant"]), key=lambda r: r["q_value"])
    design_ok = all(s >= 2 for s in sizes)
    feature_tests = {
        "test": "Welch t-test" if len(group_names) == 2 else "one-way ANOVA",
        "transform": "log2(area % + offset)",
        "offset": _r(offset, 5),
        "fold_change": (
            f"{group_names[1]} / {group_names[0]} (mean area %)"
            if len(group_names) == 2
            else "highest / lowest group mean area %"
        ),
        "fdr_method": "Benjamini-Hochberg",
        "alpha": ALPHA,
        "n_features": len(features),
        "n_tested": len(tested),
        "n_not_testable": len(features) - len(tested),
        "n_significant": len(significant),
        "enabled": design_ok,
    }

    by_id = {f["id"]: f for f in features}

    def describe(r: dict[str, Any]) -> str:
        f = by_id[r["feature_id"]]
        fc = 2 ** (r["log2_fold_change"] or 0.0)
        low, high = r["fold_change_between"]
        if len(group_names) == 2 and fc < 1:
            return f"{_peak_label(f)} ({1 / fc:.1f}x lower in {high}, {_fmt_p(r['q_value'], 'q')})"
        if len(group_names) == 2:
            return f"{_peak_label(f)} ({fc:.1f}x higher in {high}, {_fmt_p(r['q_value'], 'q')})"
        return f"{_peak_label(f)} ({fc:.1f}x higher in {high} than {low}, {_fmt_p(r['q_value'], 'q')})"

    p = perm["p_value"]
    r2 = perm["r_squared"]
    perm_text = f"PERMANOVA {_fmt_p(p)}" + (f", R² = {r2:.2f}" if r2 is not None else "")
    top = [describe(r) for r in significant[:TOP_FEATURES_IN_VERDICT]]
    peaks_text = (
        f"{len(significant)} of {len(tested)} tested peaks differ at FDR 5%"
        + (f"; top: {'; '.join(top)}" if top else "")
        if design_ok
        else "per-peak tests need at least 2 runs in every group"
    )
    details: list[str] = []
    caveats: list[str] = []
    split = " vs ".join(str(s) for s in sizes)

    if p is not None and p < ALPHA:
        level = "different"
        headline = f"The groups differ ({perm_text}); {peaks_text}."
        details.append(
            f"R² = {r2:.2f}: group membership explains {r2 * 100:.0f}% of the variation between the runs' peak profiles."
        )
    elif not design["can_reach_alpha"]:
        level = "underpowered" if not significant else "some_differences"
        headline = (
            f"Too few replicates for an overall test ({split} runs: the smallest possible PERMANOVA p is "
            f"{min_p:.2f}); {peaks_text}."
        )
    elif significant:
        level = "some_differences"
        headline = (
            f"No clear overall difference ({perm_text}), but {peaks_text}."
        )
    else:
        level = "no_evidence"
        headline = f"No evidence the groups differ ({perm_text}); {peaks_text}."
        caveats.append(
            "No evidence of a difference is not proof that the samples are the same: small differences "
            "need more replicates to show."
        )

    details.append(design["explanation"])
    details.append(
        "PERMANOVA: Bray-Curtis distances between the runs' peak area % profiles; "
        + (
            f"p from all {perm['permutations']} regroupings of the runs (exact)."
            if perm["exact"]
            else f"p from {perm['permutations']} random regroupings (seed {PERMUTATION_SEED})."
        )
    )
    if design_ok:
        details.append(
            f"Per-peak tests: {feature_tests['test']} on log2 area %, Benjamini-Hochberg FDR. "
            f"{feature_tests['n_not_testable']} peak(s) not testable (seen in one run only, or no replicate variation)."
        )
    if min(sizes) == 2:
        caveats.append(
            "With 2 runs in a group the spread is estimated from 2 values: p-values are rough, "
            "and peaks with large fold changes can still miss significance."
        )
    caveats.append(
        "Areas are relative (area % of each run): when one compound rises, the share of the others "
        "falls a little, so small fold changes of large peaks can come from that."
    )
    caveats.append(
        "Differences in spread between groups can also make PERMANOVA significant; compare the "
        "within-group distances and the PCA."
    )
    if perm.get("pseudo_f_infinite"):
        caveats.append("The replicates inside each group are identical, so pseudo-F is infinite.")

    return {
        "status": "tested",
        "groups": groups_info,
        "design": design,
        "permanova": {**perm, "distance": "Bray-Curtis on peak area %"},
        "feature_tests": feature_tests,
        "feature_results": feature_results,
        "verdict": {"level": level, "headline": headline, "details": details, "caveats": caveats},
    }
