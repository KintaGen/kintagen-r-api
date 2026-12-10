"""Statistical comparison, PCA, Bland-Altman, and similarity metrics for GC-MS samples."""

from __future__ import annotations

from typing import Any

import numpy as np


def _average_ranks(values: np.ndarray) -> np.ndarray:
    """Compute average ranks (1-based) with tie handling in pure NumPy."""
    n = values.size
    if n == 0:
        return np.empty(0, dtype=np.float64)
    order = np.argsort(values, kind="mergesort")
    sorted_vals = values[order]
    ranks = np.empty(n, dtype=np.float64)

    i = 0
    while i < n:
        j = i + 1
        while j < n and sorted_vals[j] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def _pearson_and_regression(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float, float]:
    """Return (pearson_r, r_squared, slope, intercept)."""
    if x.size < 2:
        return 0.0, 0.0, 1.0, 0.0
    xm = x - np.mean(x)
    ym = y - np.mean(y)
    ss_x = float(np.sum(xm * xm))
    ss_y = float(np.sum(ym * ym))
    if ss_x == 0.0 or ss_y == 0.0:
        return 0.0, 0.0, 0.0, float(np.mean(y))
    cov = float(np.sum(xm * ym))
    r = float(np.clip(cov / np.sqrt(ss_x * ss_y), -1.0, 1.0))
    slope = cov / ss_x
    intercept = float(np.mean(y) - slope * np.mean(x))
    return r, r * r, slope, intercept


def _spearman_rho(x: np.ndarray, y: np.ndarray) -> float:
    if x.size < 2:
        return 0.0
    r, _, _, _ = _pearson_and_regression(_average_ranks(x), _average_ranks(y))
    return r


def _cosine_similarity(a: np.ndarray, b: np.ndarray) -> float:
    denom = float(np.linalg.norm(a) * np.linalg.norm(b))
    if denom == 0.0:
        return 0.0
    return float(np.clip(np.dot(a, b) / denom, -1.0, 1.0))


def _spectrum_cosine(
    spec_a: list[dict[str, float]],
    spec_b: list[dict[str, float]],
    tolerance_da: float = 0.5,
) -> float | None:
    """Compute greedy nearest-m/z cosine similarity between two peak spectra."""
    if not spec_a or not spec_b:
        return None

    mz_a = np.asarray([p["mz"] for p in spec_a], dtype=np.float64)
    int_a = np.asarray([p.get("relative_intensity", 0.0) for p in spec_a], dtype=np.float64)
    mz_b = np.asarray([p["mz"] for p in spec_b], dtype=np.float64)
    int_b = np.asarray([p.get("relative_intensity", 0.0) for p in spec_b], dtype=np.float64)

    norm_a = float(np.linalg.norm(int_a))
    norm_b = float(np.linalg.norm(int_b))
    if norm_a == 0.0 or norm_b == 0.0:
        return None

    used_b: set[int] = set()
    dot = 0.0
    for idx_a in np.argsort(-int_a):
        diffs = np.abs(mz_b - mz_a[idx_a])
        best_j = -1
        best_diff = tolerance_da + 1e-9
        for j in range(mz_b.size):
            if j in used_b:
                continue
            if diffs[j] <= tolerance_da and diffs[j] < best_diff:
                best_diff = float(diffs[j])
                best_j = j
        if best_j >= 0:
            used_b.add(best_j)
            dot += float(int_a[idx_a] * int_b[best_j])

    return float(np.clip(dot / (norm_a * norm_b), 0.0, 1.0))


def _compute_tic_comparison(
    s1: dict[str, Any], s2: dict[str, Any]
) -> dict[str, Any]:
    """Compare aligned TIC chromatograms on an interpolated common RT grid."""
    pts1 = s1.get("aligned_chromatogram_data") or []
    pts2 = s2.get("aligned_chromatogram_data") or []
    if len(pts1) < 2 or len(pts2) < 2:
        return {
            "pearson_r": 0.0,
            "r_squared": 0.0,
            "spearman_rho": 0.0,
            "cosine_similarity": 0.0,
            "bray_curtis_dissimilarity": 1.0,
            "regression": {"slope": 1.0, "intercept": 0.0},
            "scatter_points": [],
        }

    rt1 = np.asarray([p["rt_min"] for p in pts1], dtype=np.float64)
    y1 = np.asarray([p["intensity"] for p in pts1], dtype=np.float64)
    rt2 = np.asarray([p["rt_min"] for p in pts2], dtype=np.float64)
    y2 = np.asarray([p["intensity"] for p in pts2], dtype=np.float64)

    rt_start = max(float(rt1.min()), float(rt2.min()))
    rt_end = min(float(rt1.max()), float(rt2.max()))
    if rt_end <= rt_start:
        rt_start = min(float(rt1.min()), float(rt2.min()))
        rt_end = max(float(rt1.max()), float(rt2.max()))

    grid = np.linspace(rt_start, rt_end, 500)
    v1 = np.interp(grid, rt1, y1)
    v2 = np.interp(grid, rt2, y2)

    pearson_r, r_sq, slope, intercept = _pearson_and_regression(v1, v2)
    spearman = _spearman_rho(v1, v2)
    cos_sim = _cosine_similarity(v1, v2)

    denom_bc = float(np.sum(np.abs(v1)) + np.sum(np.abs(v2)))
    bray_curtis = (
        float(np.sum(np.abs(v1 - v2)) / denom_bc) if denom_bc > 0.0 else 0.0
    )

    # Subsample ~300 scatter points for fast interactive plotting
    step = max(1, grid.size // 300)
    scatter_points = [
        {
            "rt_min": round(float(grid[k]), 3),
            "sample1_intensity": round(float(v1[k]), 2),
            "sample2_intensity": round(float(v2[k]), 2),
        }
        for k in range(0, grid.size, step)
    ]

    return {
        "pearson_r": round(pearson_r, 4),
        "r_squared": round(r_sq, 4),
        "spearman_rho": round(spearman, 4),
        "cosine_similarity": round(cos_sim, 4),
        "bray_curtis_dissimilarity": round(bray_curtis, 4),
        "regression": {
            "slope": round(slope, 4),
            "intercept": round(intercept, 2),
        },
        "scatter_points": scatter_points,
    }


def _compute_tis_comparison(
    tis1: np.ndarray | None, tis2: np.ndarray | None
) -> dict[str, Any]:
    """Compare 1-Da binned Total Ion Spectra summed over the entire run."""
    if tis1 is None or tis2 is None or tis1.size == 0 or tis2.size == 0:
        return {"cosine_similarity": 0.0, "sample1_tis": [], "sample2_tis": []}

    max_len = max(tis1.size, tis2.size)
    a = np.zeros(max_len, dtype=np.float64)
    b = np.zeros(max_len, dtype=np.float64)
    a[: tis1.size] = tis1
    b[: tis2.size] = tis2

    cos_sim = _cosine_similarity(a, b)

    max_a = float(np.max(a)) if np.max(a) > 0 else 1.0
    max_b = float(np.max(b)) if np.max(b) > 0 else 1.0
    rel_a = (a / max_a) * 100.0
    rel_b = (b / max_b) * 100.0

    # Keep ions >= 0.5% relative intensity in either sample for compact mirror plot
    keep = np.where((rel_a >= 0.5) | (rel_b >= 0.5))[0]
    s1_pts = [{"mz": int(mz), "relative_intensity": round(float(rel_a[mz]), 2)} for mz in keep if rel_a[mz] > 0]
    s2_pts = [{"mz": int(mz), "relative_intensity": round(float(rel_b[mz]), 2)} for mz in keep if rel_b[mz] > 0]

    return {
        "cosine_similarity": round(cos_sim, 4),
        "sample1_tis": s1_pts,
        "sample2_tis": s2_pts,
    }


def _match_peaks_between_samples(
    s1: dict[str, Any],
    s2: dict[str, Any],
    rt_tolerance_min: float = 0.15,
) -> dict[str, Any]:
    """Match integrated peaks between Sample 1 and Sample 2 by aligned RT."""
    shift1_min = float(s1.get("shift_seconds", 0.0)) / 60.0
    shift2_min = float(s2.get("shift_seconds", 0.0)) / 60.0

    q1 = s1.get("quantitative_report") or []
    q2 = s2.get("quantitative_report") or []
    spec1_map = {sp["peak_number"]: sp["spectrum_data"] for sp in (s1.get("top_spectra_data") or [])}
    spec2_map = {sp["peak_number"]: sp["spectrum_data"] for sp in (s2.get("top_spectra_data") or [])}

    p1_list = [{**p, "aligned_rt_min": p["rt_minutes"] + shift1_min} for p in q1]
    p2_list = [{**p, "aligned_rt_min": p["rt_minutes"] + shift2_min} for p in q2]

    # Greedy matching sorted by closeness in RT
    candidate_pairs: list[tuple[float, int, int]] = []
    for i, a in enumerate(p1_list):
        for j, b in enumerate(p2_list):
            diff = abs(a["aligned_rt_min"] - b["aligned_rt_min"])
            if diff <= rt_tolerance_min:
                candidate_pairs.append((diff, i, j))
    candidate_pairs.sort(key=lambda t: t[0])

    used1: set[int] = set()
    used2: set[int] = set()
    matched_rows: list[dict[str, Any]] = []

    for _, i, j in candidate_pairs:
        if i in used1 or j in used2:
            continue
        used1.add(i)
        used2.add(j)
        a = p1_list[i]
        b = p2_list[j]

        area1 = float(a["area_percent"])
        area2 = float(b["area_percent"])
        eps = 1e-4
        log2_fc = float(np.log2((area2 + eps) / (area1 + eps)))
        spec_cos = _spectrum_cosine(
            spec1_map.get(a["peak_number"], []),
            spec2_map.get(b["peak_number"], []),
        )

        matched_rows.append(
            {
                "pair_id": f"P1#{a['peak_number']}-P2#{b['peak_number']}",
                "sample1_peak": a["peak_number"],
                "sample2_peak": b["peak_number"],
                "rt_min": round(a["aligned_rt_min"], 3),
                "rt_diff_min": round(b["aligned_rt_min"] - a["aligned_rt_min"], 4),
                "area1_percent": round(area1, 2),
                "area2_percent": round(area2, 2),
                "log2_fold_change": round(log2_fc, 3),
                "spectral_cosine": round(spec_cos, 4) if spec_cos is not None else None,
            }
        )

    matched_rows.sort(key=lambda r: r["rt_min"])

    unmatched_s1 = [
        {"peak_number": p1_list[i]["peak_number"], "rt_min": round(p1_list[i]["aligned_rt_min"], 3), "area_percent": p1_list[i]["area_percent"]}
        for i in range(len(p1_list))
        if i not in used1
    ]
    unmatched_s2 = [
        {"peak_number": p2_list[j]["peak_number"], "rt_min": round(p2_list[j]["aligned_rt_min"], 3), "area_percent": p2_list[j]["area_percent"]}
        for j in range(len(p2_list))
        if j not in used2
    ]

    total_union = len(p1_list) + len(p2_list) - len(matched_rows)
    jaccard = float(len(matched_rows) / total_union) if total_union > 0 else 1.0

    spectral_cosines = [r["spectral_cosine"] for r in matched_rows if r["spectral_cosine"] is not None]
    mean_spec_cos = float(np.mean(spectral_cosines)) if spectral_cosines else None

    if matched_rows:
        a1 = np.asarray([r["area1_percent"] for r in matched_rows], dtype=np.float64)
        a2 = np.asarray([r["area2_percent"] for r in matched_rows], dtype=np.float64)
        _, area_r2, _, _ = _pearson_and_regression(a1, a2)
        diffs = a2 - a1
        means = 0.5 * (a1 + a2)
        mean_bias = float(np.mean(diffs))
        sd_diff = float(np.std(diffs, ddof=1)) if diffs.size > 1 else 0.0
        ba_points = [
            {
                "label": r["pair_id"],
                "rt_min": r["rt_min"],
                "mean_area_pct": round(float(means[idx]), 3),
                "diff_area_pct": round(float(diffs[idx]), 3),
            }
            for idx, r in enumerate(matched_rows)
        ]
    else:
        area_r2 = 0.0
        mean_bias = 0.0
        sd_diff = 0.0
        ba_points = []

    return {
        "rt_tolerance_min": rt_tolerance_min,
        "matched_count": len(matched_rows),
        "sample1_total_peaks": len(p1_list),
        "sample2_total_peaks": len(p2_list),
        "jaccard_overlap": round(jaccard, 4),
        "mean_spectral_cosine": round(mean_spec_cos, 4) if mean_spec_cos is not None else None,
        "peak_area_r_squared": round(area_r2, 4),
        "matched_peaks": matched_rows,
        "unmatched_sample1": unmatched_s1,
        "unmatched_sample2": unmatched_s2,
        "bland_altman": {
            "mean_bias": round(mean_bias, 3),
            "sd_diff": round(sd_diff, 3),
            "upper_loa": round(mean_bias + 1.96 * sd_diff, 3),
            "lower_loa": round(mean_bias - 1.96 * sd_diff, 3),
            "points": ba_points,
        },
    }


def _compute_peak_spectral_pca(
    samples: list[dict[str, Any]],
    matched_peaks: list[dict[str, Any]],
    max_peaks_per_sample: int = 30,
) -> dict[str, Any]:
    """Run SVD PCA on L2-normalized 1-Da m/z spectra of peaks from all samples."""
    pair_lookup_1 = {r["sample1_peak"]: r["pair_id"] for r in matched_peaks}
    pair_lookup_2 = {r["sample2_peak"]: r["pair_id"] for r in matched_peaks}

    entries: list[tuple[int, str, dict[str, Any], str | None]] = []
    for s_idx, sample in enumerate(samples):
        for spec in (sample.get("top_spectra_data") or [])[:max_peaks_per_sample]:
            if not spec.get("spectrum_data"):
                continue
            pair_id = None
            if s_idx == 0:
                pair_id = pair_lookup_1.get(spec["peak_number"])
            elif s_idx == 1:
                pair_id = pair_lookup_2.get(spec["peak_number"])
            entries.append((s_idx, sample["filename"], spec, pair_id))

    if len(entries) < 3:
        return {
            "explained_variance_ratio": [0.0, 0.0],
            "scores": [],
            "loadings": [],
        }

    # Collect active 1-Da m/z bins
    mz_set: set[int] = set()
    for _, _, spec, _ in entries:
        for pt in spec["spectrum_data"]:
            mz_bin = int(round(pt["mz"]))
            if mz_bin >= 0:
                mz_set.add(mz_bin)

    mz_cols = sorted(mz_set)
    if len(mz_cols) < 2:
        return {
            "explained_variance_ratio": [0.0, 0.0],
            "scores": [],
            "loadings": [],
        }

    col_index = {mz: idx for idx, mz in enumerate(mz_cols)}
    matrix = np.zeros((len(entries), len(mz_cols)), dtype=np.float64)

    for row_idx, (_, _, spec, _) in enumerate(entries):
        for pt in spec["spectrum_data"]:
            mz_bin = int(round(pt["mz"]))
            c_idx = col_index.get(mz_bin)
            if c_idx is not None:
                matrix[row_idx, c_idx] += float(pt.get("relative_intensity", 0.0))
        row_norm = float(np.linalg.norm(matrix[row_idx]))
        if row_norm > 0.0:
            matrix[row_idx] /= row_norm

    centered = matrix - np.mean(matrix, axis=0)
    _, singular_vals, vt = np.linalg.svd(centered, full_matrices=False)

    total_var = float(np.sum(singular_vals ** 2))
    if total_var > 0.0:
        var_ratio = (singular_vals ** 2) / total_var
    else:
        var_ratio = np.zeros_like(singular_vals)

    n_comp = min(2, vt.shape[0])
    proj = centered @ vt[:n_comp].T

    scores = []
    for row_idx, (s_idx, fname, spec, pair_id) in enumerate(entries):
        pc1 = float(proj[row_idx, 0]) if n_comp >= 1 else 0.0
        pc2 = float(proj[row_idx, 1]) if n_comp >= 2 else 0.0
        scores.append(
            {
                "sample_index": s_idx,
                "sample_name": fname,
                "peak_number": spec["peak_number"],
                "rt_min": spec.get("aligned_rt_minutes") or spec.get("rt_minutes") or 0.0,
                "area_percent": spec.get("area_percent", 0.0),
                "pair_id": pair_id,
                "pc1": round(pc1, 4),
                "pc2": round(pc2, 4),
            }
        )

    loadings = []
    for c_idx, mz_val in enumerate(mz_cols):
        l1 = float(vt[0, c_idx]) if n_comp >= 1 else 0.0
        l2 = float(vt[1, c_idx]) if n_comp >= 2 else 0.0
        mag = float(np.hypot(l1, l2))
        loadings.append(
            {
                "mz": mz_val,
                "pc1": round(l1, 4),
                "pc2": round(l2, 4),
                "magnitude": round(mag, 4),
            }
        )
    loadings.sort(key=lambda item: item["magnitude"], reverse=True)

    return {
        "explained_variance_ratio": [
            round(float(var_ratio[0]), 4) if var_ratio.size >= 1 else 0.0,
            round(float(var_ratio[1]), 4) if var_ratio.size >= 2 else 0.0,
        ],
        "scores": scores,
        "loadings": loadings[:20],
    }


def _compute_whole_sample_pca(samples: list[dict[str, Any]]) -> dict[str, Any]:
    """Run SVD PCA across whole samples using aligned TIC bins (plus RT loadings)."""
    if len(samples) < 2:
        return {"explained_variance_ratio": [0.0, 0.0], "scores": [], "rt_loadings": []}

    rt_mins = [
        min((p["rt_min"] for p in s.get("aligned_chromatogram_data", [])), default=0.0)
        for s in samples
    ]
    rt_maxs = [
        max((p["rt_min"] for p in s.get("aligned_chromatogram_data", [])), default=0.0)
        for s in samples
    ]
    rt_start = max(rt_mins)
    rt_end = min(rt_maxs)
    if rt_end <= rt_start:
        rt_start = min(rt_mins)
        rt_end = max(rt_maxs)
    if rt_end <= rt_start:
        return {"explained_variance_ratio": [0.0, 0.0], "scores": [], "rt_loadings": []}

    n_bins = 60
    grid = np.linspace(rt_start, rt_end, n_bins)
    mat = np.zeros((len(samples), n_bins), dtype=np.float64)
    for idx, sample in enumerate(samples):
        pts = sample.get("aligned_chromatogram_data") or []
        if len(pts) < 2:
            continue
        rx = np.asarray([p["rt_min"] for p in pts], dtype=np.float64)
        ry = np.asarray([p["intensity"] for p in pts], dtype=np.float64)
        vec = np.interp(grid, rx, ry)
        norm = float(np.linalg.norm(vec))
        if norm > 0.0:
            vec /= norm
        mat[idx] = vec

    centered = mat - np.mean(mat, axis=0)
    _, singular_vals, vt = np.linalg.svd(centered, full_matrices=False)
    total_var = float(np.sum(singular_vals ** 2))
    var_ratio = (singular_vals ** 2) / total_var if total_var > 0 else np.zeros_like(singular_vals)

    n_comp = min(2, vt.shape[0])
    proj = centered @ vt[:n_comp].T

    scores = [
        {
            "sample_index": idx,
            "sample_name": sample["filename"],
            "pc1": round(float(proj[idx, 0]) if n_comp >= 1 else 0.0, 4),
            "pc2": round(float(proj[idx, 1]) if n_comp >= 2 else 0.0, 4),
        }
        for idx, sample in enumerate(samples)
    ]

    rt_loadings = [
        {
            "rt_min": round(float(grid[b]), 3),
            "pc1_loading": round(float(vt[0, b]) if n_comp >= 1 else 0.0, 4),
        }
        for b in range(n_bins)
    ]

    return {
        "explained_variance_ratio": [
            round(float(var_ratio[0]), 4) if var_ratio.size >= 1 else 0.0,
            round(float(var_ratio[1]), 4) if var_ratio.size >= 2 else 0.0,
        ],
        "scores": scores,
        "rt_loadings": rt_loadings,
    }


def _classify_similarity(
    tic_pearson: float,
    tis_cosine: float,
    jaccard_overlap: float,
    mean_spec_cosine: float | None,
) -> dict[str, str]:
    """Provide a transparent statistical summary label based on measured thresholds."""
    spec_score = mean_spec_cosine if mean_spec_cosine is not None else tis_cosine
    if tic_pearson >= 0.95 and tis_cosine >= 0.95 and jaccard_overlap >= 0.8 and spec_score >= 0.9:
        return {
            "level": "high",
            "label": "Statistically Very Similar",
            "summary": "High TIC correlation, strong Total Ion Spectrum overlap, and consistent RT-matched peak spectra.",
        }
    if tic_pearson >= 0.75 and tis_cosine >= 0.80 and jaccard_overlap >= 0.5:
        return {
            "level": "moderate",
            "label": "Partially Similar (Notable Differences)",
            "summary": "Core profile overlaps, but peak intensities, minor peaks, or fragmentation ratios diverge.",
        }
    return {
        "level": "low",
        "label": "Statistically Distinct",
        "summary": "Low chromatogram correlation and/or divergent mass spectral profiles.",
    }


def compute_sample_comparison(
    samples: list[dict[str, Any]],
    sample_tis_arrays: list[np.ndarray],
) -> dict[str, Any] | None:
    """Compute multi-dimensional statistical comparison for 2+ analyzed GC-MS samples."""
    if len(samples) < 2:
        return None

    s1 = samples[0]
    s2 = samples[1]
    tis1 = sample_tis_arrays[0] if len(sample_tis_arrays) > 0 else None
    tis2 = sample_tis_arrays[1] if len(sample_tis_arrays) > 1 else None

    tic_metrics = _compute_tic_comparison(s1, s2)
    tis_metrics = _compute_tis_comparison(tis1, tis2)
    peak_matching = _match_peaks_between_samples(s1, s2)
    spectral_pca = _compute_peak_spectral_pca(samples, peak_matching["matched_peaks"])
    whole_sample_pca = _compute_whole_sample_pca(samples)

    verdict = _classify_similarity(
        tic_pearson=tic_metrics["pearson_r"],
        tis_cosine=tis_metrics["cosine_similarity"],
        jaccard_overlap=peak_matching["jaccard_overlap"],
        mean_spec_cosine=peak_matching["mean_spectral_cosine"],
    )

    return {
        "sample1_name": s1["filename"],
        "sample2_name": s2["filename"],
        "verdict": verdict,
        "tic_metrics": tic_metrics,
        "tis_comparison": tis_metrics,
        "peak_matching": peak_matching,
        "spectral_pca": spectral_pca,
        "whole_sample_pca": whole_sample_pca,
    }
