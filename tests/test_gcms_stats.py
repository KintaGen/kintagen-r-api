"""Multi-sample GC-MS statistics: similarity of all runs, feature table, group tests."""

from __future__ import annotations

import copy
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from fastapi.testclient import TestClient

from app import comparison, gcms
from app.gcms_stats import (
    analyze_gcms_files_with_tis,
    bh_fdr,
    compute_gcms_statistics,
    distinct_partitions,
    groups_for_samples,
    permanova,
)
from app.main import app
from tests.synthetic_gcms import RunDesign, make_compounds, write_run

client = TestClient(app)
INVOKA_API = Path("/home/henrique/projects/kintagen/invoka/api/app")
COMPOUNDS = make_compounds(6, run_seconds=300)


def _runs(tmp: Path, n_a: int, n_b: int, scale_b: dict[int, float] | None, jitter: float = 0.05) -> list[Path]:
    paths = []
    for r in range(n_a):
        paths.append(write_run(tmp / f"a{r + 1}.mzML", RunDesign(COMPOUNDS, run_seconds=300, shift_seconds=0.3 * r), jitter=jitter, seed=100 + r))
    for r in range(n_b):
        paths.append(
            write_run(tmp / f"b{r + 1}.mzML", RunDesign(COMPOUNDS, run_seconds=300, shift_seconds=0.3 * r), scale=scale_b, jitter=jitter, seed=200 + r)
        )
    return paths


def _stats(paths: list[Path], groups: list[str] | None) -> dict:
    output, tis = analyze_gcms_files_with_tis(paths, 2.5, [p.name for p in paths])
    assert output["status"] == "success"
    return output["results"], compute_gcms_statistics(output["results"]["samples"], tis, groups)


def test_invoka_modules_unchanged() -> None:
    """gcms.py and comparison.py stay byte-identical to Invoka's (new code lives in gcms_stats)."""
    here = Path(gcms.__file__).parent
    for name in ("gcms.py", "comparison.py"):
        theirs = INVOKA_API / name
        if not theirs.exists():
            pytest.skip("Invoka checkout not available")
        assert (here / name).read_bytes() == theirs.read_bytes(), name
    assert comparison.compute_sample_comparison is not None


def test_clearly_different_groups_are_significant(tmp_path: Path) -> None:
    paths = _runs(tmp_path, 4, 4, scale_b={2: 4.0, 4: 0.3})
    results, stats = _stats(paths, ["control"] * 4 + ["treated"] * 4)

    multi = stats["multi_comparison"]
    assert multi["n_samples"] == 8
    assert len(multi["features"]) == len(COMPOUNDS)
    assert all(f["n_detected"] == 8 for f in multi["features"])
    # 5 pairwise similarity metrics (TIS included), 8 x 8 each
    keys = [m["key"] for m in multi["pairwise"]]
    assert keys == ["profile_similarity", "tic_pearson", "tis_cosine", "peak_jaccard", "spectral_cosine"]
    assert all(len(m["matrix"]) == 8 and len(m["matrix"][0]) == 8 for m in multi["pairwise"])
    assert sorted(multi["clustering"]["order"]) == list(range(8))
    # Replicates cluster together: the first 4 leaves are one group
    first = set(multi["clustering"]["order"][:4])
    assert first in ({0, 1, 2, 3}, {4, 5, 6, 7})

    gs = stats["group_statistics"]
    assert gs["status"] == "tested"
    perm = gs["permanova"]
    assert perm["exact"] is True
    assert perm["distinct_partitions"] == 35
    assert perm["p_value"] == pytest.approx(1 / 35, abs=1e-3)
    assert perm["p_value"] < 0.05
    assert perm["r_squared"] > 0.5
    assert gs["verdict"]["level"] == "different"
    assert gs["verdict"]["headline"].startswith("The groups differ")

    by_rt = sorted(zip(multi["features"], gs["feature_results"]), key=lambda t: t[0]["rt_min"])
    changed_up, changed_down = by_rt[2][1], by_rt[4][1]
    assert changed_up["significant"] and changed_up["log2_fold_change"] > 1.0  # 4x, smaller in area % (closure)
    assert changed_down["significant"] and changed_down["log2_fold_change"] < -1.0
    assert changed_up["q_value"] < 0.05 and changed_up["neg_log10_p"] > 1.3
    # The existing two-run comparison is untouched
    assert results["comparison"]["sample1_name"] == "a1.mzML"


def test_identical_replicates_no_difference(tmp_path: Path) -> None:
    """Two groups of replicates of the same sample: no evidence of a difference."""
    paths = _runs(tmp_path, 4, 4, scale_b=None, jitter=0.08)
    _, stats = _stats(paths, ["A"] * 4 + ["B"] * 4)
    gs = stats["group_statistics"]
    assert gs["permanova"]["p_value"] > 0.05
    assert gs["feature_tests"]["n_significant"] == 0
    assert gs["verdict"]["level"] == "no_evidence"
    assert "not proof" in " ".join(gs["verdict"]["caveats"])


def test_no_groups_gives_similarity_only(tmp_path: Path) -> None:
    paths = _runs(tmp_path, 2, 1, scale_b={2: 4.0})
    _, stats = _stats(paths, None)
    multi = stats["multi_comparison"]
    assert multi["groups"] is None
    assert len(multi["pairwise"][0]["matrix"]) == 3
    gs = stats["group_statistics"]
    assert gs["status"] == "not_tested"
    assert gs["permanova"] is None
    assert gs["feature_results"] == []
    assert "replicate" in gs["verdict"]["details"][0].lower()
    # No p-values anywhere in the output
    assert "p_value" not in str(stats)


def test_one_run_per_group_is_not_tested(tmp_path: Path) -> None:
    paths = _runs(tmp_path, 1, 1, scale_b={2: 4.0})
    _, stats = _stats(paths, ["A", "B"])
    gs = stats["group_statistics"]
    assert gs["status"] == "not_tested"
    assert "single run" in gs["verdict"]["headline"]


def test_two_vs_two_explains_minimum_p(tmp_path: Path) -> None:
    paths = _runs(tmp_path, 2, 2, scale_b={2: 4.0, 4: 0.3})
    _, stats = _stats(paths, ["A", "A", "B", "B"])
    gs = stats["group_statistics"]
    assert gs["design"]["distinct_partitions"] == 3
    assert gs["design"]["min_possible_p"] == pytest.approx(1 / 3, abs=1e-3)
    assert gs["design"]["can_reach_alpha"] is False
    assert gs["permanova"]["p_value"] >= 0.333
    text = gs["design"]["explanation"]
    assert "2 vs 2" in text and "never reach p < 0.05" in text and "4 replicates" in text
    assert gs["verdict"]["level"] in ("underpowered", "some_differences")
    assert "Too few replicates" in gs["verdict"]["headline"]


def test_single_file_has_no_multi_statistics(tmp_path: Path) -> None:
    paths = _runs(tmp_path, 1, 0, None)
    _, stats = _stats(paths, None)
    assert stats == {"multi_comparison": None, "group_statistics": None}


def test_permanova_exact_and_random() -> None:
    rng = np.random.default_rng(0)
    pts = np.vstack([rng.normal(0, 0.1, (5, 3)), rng.normal(3, 0.1, (5, 3))])
    d = np.sqrt(((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1))
    labels = np.array([0] * 5 + [1] * 5)
    res = permanova(d, labels)
    assert res["exact"] and res["permutations"] == 252
    assert res["p_value"] == pytest.approx(2 / 252, abs=1e-4)  # observed split and its label swap
    assert res["r_squared"] > 0.9
    # 3 groups of 4: 34650 assignments -> 999 random permutations with a fixed seed
    pts3 = np.vstack([rng.normal(c, 0.1, (4, 2)) for c in (0, 3, 6)])
    d3 = np.sqrt(((pts3[:, None, :] - pts3[None, :, :]) ** 2).sum(-1))
    res3 = permanova(d3, np.repeat([0, 1, 2], 4))
    assert not res3["exact"] and res3["permutations"] == 999
    assert res3["p_value"] == pytest.approx(0.001)
    assert permanova(d3, np.repeat([0, 1, 2], 4)) == res3  # reproducible


def test_distinct_partitions_and_fdr() -> None:
    assert distinct_partitions([2, 2]) == 3
    assert distinct_partitions([3, 3]) == 10
    assert distinct_partitions([4, 4]) == 35
    assert distinct_partitions([2, 3]) == 10
    assert distinct_partitions([2, 2, 2]) == 15
    q = bh_fdr([0.01, 0.04, 0.03, 0.5])
    assert q == pytest.approx([0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.5])


def test_groups_follow_samples_when_a_file_fails() -> None:
    samples = [{"filename": "a.mzML"}, {"filename": "c.mzML"}]
    assert groups_for_samples(samples, ["a.mzML", "b.mzML", "c.mzML"], ["x", "x", "y"]) == ["x", "y"]
    assert groups_for_samples(samples, ["a.mzML", "b.mzML", "c.mzML"], None) is None


def test_three_groups_use_anova(tmp_path: Path) -> None:
    paths = []
    for g, scale in enumerate([None, {2: 3.0}, {2: 9.0}]):
        for r in range(3):
            paths.append(
                write_run(tmp_path / f"g{g}_{r}.mzML", RunDesign(COMPOUNDS, run_seconds=300), scale=scale, jitter=0.05, seed=10 * g + r)
            )
    _, stats = _stats(paths, ["low"] * 3 + ["mid"] * 3 + ["high"] * 3)
    gs = stats["group_statistics"]
    assert gs["feature_tests"]["test"] == "one-way ANOVA"
    assert gs["permanova"]["p_value"] < 0.05
    feat = sorted(zip(stats["multi_comparison"]["features"], gs["feature_results"]), key=lambda t: t[0]["rt_min"])[2][1]
    assert feat["significant"]
    assert feat["fold_change_between"] == ["low", "high"]


def test_direct_endpoint_returns_new_keys(tmp_path: Path) -> None:
    paths = _runs(tmp_path, 2, 2, scale_b={2: 4.0})
    with patch.dict(os.environ, {"PUBCHEM_LOOKUPS": "0"}):
        res = client.post(
            "/analyze/gcms",
            files=[("files", (p.name, p.read_bytes(), "application/octet-stream")) for p in paths],
            data={"noise_threshold_percent": "2.5", "identify": "true", "groups": "ctrl,ctrl,treated,treated"},
        )
    assert res.status_code == 200
    results = res.json()["results"]
    assert results["comparison"] is not None  # existing key kept
    assert results["multi_comparison"]["groups"] == ["ctrl", "ctrl", "treated", "treated"]
    assert results["group_statistics"]["status"] == "tested"
    # The first compound is toluene: the feature table carries the library name
    names = [f["name"] for f in results["multi_comparison"]["features"] if f["name"]]
    assert any(n.lower() == "toluene" for n in names)


def test_statistics_failure_is_a_warning(tmp_path: Path) -> None:
    paths = _runs(tmp_path, 2, 0, None)
    with patch.dict(os.environ, {"PUBCHEM_LOOKUPS": "0"}), patch(
        "app.main.compute_gcms_statistics", side_effect=RuntimeError("boom")
    ):
        res = client.post(
            "/analyze/gcms",
            files=[("files", (p.name, p.read_bytes(), "application/octet-stream")) for p in paths],
            data={"identify": "false"},
        )
    assert res.status_code == 200
    results = res.json()["results"]
    assert results["multi_comparison"] is None
    assert any("boom" in w for w in results["warnings"])


def test_samples_not_mutated(tmp_path: Path) -> None:
    paths = _runs(tmp_path, 2, 1, None)
    output, tis = analyze_gcms_files_with_tis(paths, 2.5, None)
    before = copy.deepcopy(output["results"]["samples"])
    compute_gcms_statistics(output["results"]["samples"], tis, ["a", "a", "b"])
    assert output["results"]["samples"] == before
