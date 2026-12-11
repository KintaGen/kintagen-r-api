"""Tests for the LD10/LD50/LD90 statistics and the comparison of dose-response curves."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient
from scipy import optimize, stats

from app.doseresponse import analyze_dose_response_files
from app.doseresponse_stats import _link_inverse, add_statistics, fit_glm, holm, treated_data
from app.main import app

DOSES = (1, 2, 4, 8, 16, 32, 64)


def _write(
    folder: Path,
    name: str,
    ld50: float,
    slope: float,
    n: int = 50,
    doses: tuple[float, ...] = DOSES,
    noise: list[int] | None = None,
    control: int | None = None,
) -> Path:
    """A file whose counts follow a probit curve exactly (rounded), plus optional noise."""
    rows = ["dose (mg/kg),dead,total"]
    if control is not None:
        rows.append(f"0,{control},{n}")
    for i, dose in enumerate(doses):
        p = stats.norm.cdf(slope * (math.log10(dose) - math.log10(ld50)))
        count = round(n * p) + (noise[i] if noise else 0)
        rows.append(f"{dose},{min(max(count, 0), n)},{n}")
    path = folder / name
    path.write_text("\n".join(rows) + "\n")
    return path


def _run(paths: list[Path], labels: list[str] | None = None) -> dict:
    output = add_statistics(analyze_dose_response_files(paths, [p.name for p in paths]), labels)
    assert output["status"] == "success"
    # Everything must be valid JSON for the job callback (no NaN or infinity).
    json.dumps(output, allow_nan=False)
    return output["results"]


def test_single_file_gets_ld10_ld50_ld90(tmp_path: Path) -> None:
    results = _run([_write(tmp_path, "a.csv", 6, 2.5)])
    sample = results["samples"][0]
    names = [ed["name"] for ed in sample["effective_doses"]]
    assert names == ["LD10", "LD50", "LD90"]
    ld10, ld50, ld90 = (ed["dose"] for ed in sample["effective_doses"])
    assert ld10 < ld50 < ld90
    assert 5 < ld50 < 7.5
    for ed in sample["effective_doses"]:
        assert ed["lower"] < ed["dose"] < ed["upper"]
    fit = sample["fit"]
    assert fit["model"] in ("probit", "logit")
    assert fit["slope"] > 0 and fit["chi_square"] is not None and fit["aic"] is not None
    assert results["statistics"]["per_file"][0]["effective_doses"] == sample["effective_doses"]
    assert results["comparison"] is None


def test_identical_curves_are_not_different(tmp_path: Path) -> None:
    a = _write(tmp_path, "a.csv", 6, 2.5)
    b = _write(tmp_path, "b.csv", 6, 2.5)
    comparison = _run([a, b])["comparison"]
    assert comparison["available"]
    assert comparison["tests"]["equality"]["p_value"] > 0.5
    assert comparison["tests"]["parallelism"]["p_value"] > 0.5
    assert comparison["verdict"]["different"] is False
    assert comparison["verdict"]["headline"].startswith("No evidence the curves differ")
    # Honest wording: no difference found is not the same as identical.
    assert "not proof" in comparison["verdict"]["text"]
    for row in comparison["pairwise"]:
        assert row["ratio"] == pytest.approx(1.0, abs=1e-6)
        assert row["lower"] < 1 < row["upper"]
        assert not row["significant"]


def test_shifted_curves_differ_with_the_right_direction(tmp_path: Path) -> None:
    a = _write(tmp_path, "a.csv", 9, 2.5, control=1)
    b = _write(tmp_path, "b.csv", 3, 2.5)
    results = _run([a, b], ["Compound A", "Compound B"])
    comparison = results["comparison"]
    # Old keys are still there and use the new labels.
    assert comparison["reference"] == "Compound A"
    assert [s["label"] for s in comparison["samples"]] == ["Compound A", "Compound B"]
    assert comparison["samples"][1]["ratio_to_reference"]["ratio"] < 1
    assert results["summary"].startswith("Compound A:")

    assert comparison["tests"]["equality"]["significant"]
    assert comparison["tests"]["equal_position"]["significant"]
    assert not comparison["tests"]["parallelism"]["significant"]
    assert comparison["verdict"]["different"] is True

    # ED_A / ED_B is about 3 at every level, and B is the more potent one.
    for row in comparison["pairwise"]:
        assert (row["a"], row["b"]) == ("Compound A", "Compound B")
        assert row["ratio"] == pytest.approx(3.0, rel=0.25)
        assert row["lower"] > 1 and row["significant"]
    potency = comparison["relative_potency"]
    assert potency["available"]
    pair = potency["pairs"][0]
    assert pair["ratio"] == pytest.approx(3.0, rel=0.2)
    assert pair["lower"] > 1 and pair["p_value"] < 0.001
    assert "Compound B is about" in comparison["verdict"]["text"]
    assert "more potent than Compound A" in comparison["verdict"]["text"]


def test_non_parallel_slopes_are_detected(tmp_path: Path) -> None:
    shallow = _write(tmp_path, "shallow.csv", 8, 1.0, n=100)
    steep = _write(tmp_path, "steep.csv", 8, 5.0, n=100)
    comparison = _run([shallow, steep])["comparison"]
    assert comparison["tests"]["parallelism"]["significant"]
    assert comparison["tests"]["parallelism"]["df"] == 1
    assert comparison["tests"]["equality"]["df"] == 2
    assert not comparison["relative_potency"]["available"]
    by_level = {row["name"]: row for row in comparison["pairwise"]}
    # Same LD50, but the shallow curve reaches 10% at a lower dose and 90% at a higher one.
    assert not by_level["LD50"]["significant"]
    assert by_level["LD10"]["ratio"] < 1 and by_level["LD10"]["significant"]
    assert by_level["LD90"]["ratio"] > 1 and by_level["LD90"]["significant"]
    assert "slopes differ" in comparison["verdict"]["text"]


def test_overdispersion_switches_to_f_tests(tmp_path: Path) -> None:
    noise = [8, -8, 9, -9, 8, -8, 6]
    a = _write(tmp_path, "a.csv", 6, 2.0, noise=noise)
    b = _write(tmp_path, "b.csv", 6, 2.0, noise=[-x for x in noise])
    comparison = _run([a, b])["comparison"]
    het = comparison["heterogeneity"]
    assert het["applied"] and het["factor"] > 1 and het["p_value"] < 0.05
    for test in comparison["tests"].values():
        assert test["method"] == "F"
        assert test["df2"] == het["df"] == 2 * len(DOSES) - 4
    assert any("scatter more than binomial" in note for note in comparison["notes"])
    # Scatter, not a real shift: the curves should not be called different.
    assert not comparison["tests"]["equality"]["significant"]


def test_three_curves_get_every_pair_with_holm(tmp_path: Path) -> None:
    paths = [
        _write(tmp_path, "a.csv", 6, 2.5),
        _write(tmp_path, "b.csv", 2, 2.5),
        _write(tmp_path, "c.csv", 6.2, 2.5),
    ]
    comparison = _run(paths, ["A", "B", "C"])["comparison"]
    assert comparison["k"] == 3
    assert comparison["tests"]["parallelism"]["df"] == 2
    assert comparison["tests"]["equality"]["df"] == 4
    ld50 = [row for row in comparison["pairwise"] if row["name"] == "LD50"]
    assert {(r["a"], r["b"]) for r in ld50} == {("A", "B"), ("A", "C"), ("B", "C")}
    for row in ld50:
        assert row["p_adjusted"] >= row["p_value"]
    significant = {(r["a"], r["b"]) for r in ld50 if r["significant"]}
    assert significant == {("A", "B"), ("B", "C")}
    assert len(comparison["relative_potency"]["pairs"]) == 3


def test_holm_adjustment() -> None:
    assert holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
    assert holm([0.5, None, 0.01]) == [pytest.approx(0.5), None, pytest.approx(0.02)]
    assert holm([0.45, 0.4]) == pytest.approx([0.8, 0.8])
    assert holm([0.9, 0.8]) == pytest.approx([1.0, 1.0])


def test_parallel_model_matches_direct_likelihood_maximisation(tmp_path: Path) -> None:
    a = _write(tmp_path, "a.csv", 5, 2.0, noise=[1, 0, -2, 1, 0, 2, 0])
    b = _write(tmp_path, "b.csv", 2, 2.6, noise=[0, 1, 0, -1, 2, 0, 0])
    results = analyze_dose_response_files([a, b])["results"]
    parts = [treated_data(s) for s in results["samples"]]
    x = np.concatenate([p[0] for p in parts])
    y = np.concatenate([p[1] for p in parts])
    n = np.concatenate([p[2] for p in parts])
    g = np.concatenate([np.full(len(p[0]), i) for i, p in enumerate(parts)])
    design = np.column_stack([(g == 0).astype(float), (g == 1).astype(float), x])
    fit = fit_glm(design, y, n, "probit")

    def negative_log_likelihood(beta: np.ndarray) -> float:
        p = np.clip(_link_inverse("probit", design @ beta), 1e-12, 1 - 1e-12)
        return -float(np.sum(y * np.log(p) + (n - y) * np.log(1 - p)))

    direct = optimize.minimize(negative_log_likelihood, np.zeros(3), method="Nelder-Mead",
                               options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 20000})
    assert fit["beta"] == pytest.approx(direct.x, abs=1e-4)


def test_abbott_corrected_data_matches_the_fit(tmp_path: Path) -> None:
    path = _write(tmp_path, "a.csv", 6, 2.5, control=4)
    sample = analyze_dose_response_files([path])["results"]["samples"][0]
    assert sample["control"]["abbott_applied"]
    x, y, n = treated_data(sample)
    model = sample["models"][sample["best_model"]]
    fitted = _link_inverse(sample["best_model"], model["intercept"] + model["slope"] * x)
    assert fitted == pytest.approx(model["fitted"], abs=1e-9)
    # The corrected counts reproduce the model's residual deviance.
    from app.doseresponse import binomial_deviance

    assert binomial_deviance(y, n, fitted) == pytest.approx(model["deviance"], abs=1e-6)


def test_ld50_endpoint_accepts_labels(tmp_path: Path) -> None:
    client = TestClient(app)
    a = _write(tmp_path, "a.csv", 9, 2.5).read_bytes()
    b = _write(tmp_path, "b.csv", 3, 2.5).read_bytes()
    res = client.post(
        "/analyze/ld50",
        files=[("files", ("first.csv", a, "text/csv")), ("files", ("second.csv", b, "text/csv"))],
        data={"labels": "Wild type,Mutant"},
    )
    assert res.status_code == 200
    results = res.json()["results"]
    assert [s["label"] for s in results["samples"]] == ["Wild type", "Mutant"]
    assert results["samples"][0]["filename"] == "first.csv"
    assert results["comparison"]["tests"]["equality"]["significant"]
    # Top-level convenience fields for the first file are still there.
    assert results["ld50_estimate"] == pytest.approx(results["samples"][0]["estimate"]["dose"])
    assert results["statistics"]["comparison_available"] is True
