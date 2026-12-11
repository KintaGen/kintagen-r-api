"""Statistics on top of `app.doseresponse`: LD10/LD50/LD90 per file and a comparison of 2+ curves.

`app.doseresponse` is kept identical to Invoka's module, so everything added here works on its
output (the sample dictionaries) instead of changing it:

* every sample gets `effective_doses` (LD10, LD50, LD90 of its best model, with Fieller 95%
  intervals) and `fit` (model, slope, Pearson chi-square, heterogeneity, p-value);
* with two or more samples, `comparison` gets the tests of a classical (Finney-style) probit /
  logit analysis on one common link:
    - parallelism: separate slopes vs one common slope (likelihood ratio, df = k - 1);
    - equality: one pooled curve vs separate curves (likelihood ratio, df = 2(k - 1));
    - equal position given parallel lines (df = k - 1), the classical relative-potency test;
  each as an F test scaled by the heterogeneity factor when the curves scatter more than
  binomial sampling explains;
* pairwise ratios of LD10, LD50 and LD90 for every pair of samples (z test on the log ratio,
  Holm-adjusted across pairs at each level), and the relative potency from the common-slope
  model when the slopes are parallel;
* a plain-language verdict.

Only numpy and scipy are used.
"""

from __future__ import annotations

import math
from itertools import combinations
from typing import Any, Sequence

import numpy as np
from scipy import stats
from scipy.special import gammaln

from app.doseresponse import (
    _irls,
    _link_derivative,
    _link_inverse,
    _link_quantile,
    binomial_deviance,
)

LEVELS = (0.1, 0.5, 0.9)
ALPHA = 0.05
LINKS = ("probit", "logit")

# Below this many individuals per curve a "no difference" result says little.
_SMALL_CURVE = 100


# --------------------------------------------------------------------------- small helpers


def _level_name(level: float, prefix: str = "LD") -> str:
    return f"{prefix}{round(level * 100)}"


def _finite(value: Any) -> float | None:
    """A JSON-safe float (None for NaN, infinity or a missing value)."""
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _fmt(value: float | None, digits: int = 3) -> str:
    if value is None or not math.isfinite(value):
        return "n/a"
    if value != 0 and (abs(value) < 1e-3 or abs(value) >= 1e6):
        return f"{value:.2e}"
    return f"{value:.{digits}g}"


def _p_text(p: float | None) -> str:
    """'p = 0.032', 'p < 0.001' or 'p n/a'."""
    if p is None:
        return "p n/a"
    if p < 0.001:
        return "p < 0.001"
    return f"p = {p:.3f}" if p < 0.1 else f"p = {p:.2f}"


def holm(p_values: Sequence[float | None]) -> list[float | None]:
    """Holm step-down adjusted p-values (None entries are skipped and stay None)."""
    indexed = [(p, i) for i, p in enumerate(p_values) if p is not None]
    m = len(indexed)
    adjusted: list[float | None] = [None] * len(p_values)
    running = 0.0
    for rank, (p, i) in enumerate(sorted(indexed)):
        running = max(running, min(1.0, (m - rank) * p))
        adjusted[i] = running
    return adjusted


def _log_likelihood(y: np.ndarray, n: np.ndarray, p: np.ndarray) -> float:
    """Binomial log-likelihood, with the binomial coefficient (gammaln allows Abbott's fractions)."""
    p = np.clip(p, 1e-12, 1 - 1e-12)
    log_choose = gammaln(n + 1) - gammaln(y + 1) - gammaln(n - y + 1)
    return float(np.sum(log_choose + y * np.log(p) + (n - y) * np.log(1 - p)))


def _pearson(y: np.ndarray, n: np.ndarray, p: np.ndarray) -> float:
    p = np.clip(p, 1e-10, 1 - 1e-10)
    expected = n * p
    return float(np.sum((y - expected) ** 2 / (expected * (1 - p))))


def treated_data(sample: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """log10(dose), affected and group size of the treated groups, exactly as the fit saw them.

    Rebuilt from `observed` and `control`: controls are dropped and, when the control responded,
    Abbott's correction is applied in the same way as `fit_dose_response`.
    """
    observed = [o for o in sample.get("observed") or [] if not o.get("control") and o.get("dose", 0) > 0]
    doses = np.array([o["dose"] for o in observed], dtype=float)
    affected = np.array([o["affected"] for o in observed], dtype=float)
    totals = np.array([o["total"] for o in observed], dtype=float)
    control = sample.get("control") or {}
    if control.get("abbott_applied"):
        c = float(control.get("proportion") or 0.0)
        corrected = (affected / totals - c) / (1 - c)
        affected = np.clip(corrected, 0.0, 1.0) * totals
    return np.log10(doses), affected, totals


# --------------------------------------------------------------------------- GLM with any design


def fit_glm(design: np.ndarray, y: np.ndarray, n: np.ndarray, link: str, max_iter: int = 200) -> dict[str, Any]:
    """Binomial GLM for any design matrix, by IRLS with step halving.

    The same algorithm as `doseresponse._irls` (the working response is never formed by
    dividing by dp/deta, and a step that raises the deviance is halved), generalised from a
    straight line to any number of columns, so curves can share a slope or a whole line.
    """
    start = (y + 0.5) / (n + 1.0)
    beta = np.linalg.lstsq(design, np.array([_link_quantile(link, p) for p in start]), rcond=None)[0]

    def state(candidate: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        eta = np.clip(design @ candidate, -40.0, 40.0)
        p = _link_inverse(link, eta)
        return eta, p, binomial_deviance(y, n, p)

    eta, p, deviance = state(beta)
    covariance = np.eye(design.shape[1])
    for _ in range(max_iter):
        derivative = _link_derivative(link, eta)
        variance = np.maximum(p * (1.0 - p), 1e-12)
        weight = n * derivative**2 / variance
        target = weight * eta + n * derivative * (y / n - p) / variance
        information = design.T @ (design * weight[:, None])
        try:
            covariance = np.linalg.inv(information)
        except np.linalg.LinAlgError as err:
            raise ValueError("The model could not be fitted (singular fit).") from err
        candidate = covariance @ (design.T @ target)
        if not np.all(np.isfinite(candidate)):
            raise ValueError("The model did not converge.")
        new_eta, new_p, new_deviance = state(candidate)
        halvings = 0
        while new_deviance > deviance + 1e-9 and halvings < 40:
            candidate = (candidate + beta) / 2.0
            new_eta, new_p, new_deviance = state(candidate)
            halvings += 1
        change = float(np.max(np.abs(candidate - beta)))
        beta, eta, p, deviance = candidate, new_eta, new_p, new_deviance
        if change < 1e-11:
            break
    # The covariance at the final estimate.
    derivative = _link_derivative(link, eta)
    variance = np.maximum(p * (1.0 - p), 1e-12)
    weight = n * derivative**2 / variance
    try:
        covariance = np.linalg.inv(design.T @ (design * weight[:, None]))
    except np.linalg.LinAlgError as err:  # pragma: no cover - singular only on degenerate data
        raise ValueError("The model could not be fitted (singular fit).") from err
    return {
        "beta": beta,
        "covariance": covariance,
        "fitted": p,
        "deviance": deviance,
        "pearson": _pearson(y, n, p),
        "log_likelihood": _log_likelihood(y, n, p),
        "parameters": int(design.shape[1]),
    }


def _fieller(
    num: float, den: float, v_nn: float, v_dd: float, v_nd: float, critical: float
) -> tuple[float | None, float | None]:
    """Fieller interval for num / den (None, None when the denominator is too uncertain)."""
    if den == 0 or v_dd <= 0:
        return None, None
    ratio = num / den
    g = critical**2 * v_dd / den**2
    if g >= 1.0:
        return None, None
    disc = v_nn - 2 * ratio * v_nd + ratio**2 * v_dd - g * (v_nn - v_nd**2 / v_dd)
    if disc <= 0:
        return None, None
    centre = ratio - g * v_nd / v_dd
    half = (critical / abs(den)) * math.sqrt(disc)
    return (centre - half) / (1 - g), (centre + half) / (1 - g)


# --------------------------------------------------------------------------- per file


def per_file_summary(sample: dict[str, Any], prefix: str = "LD") -> dict[str, Any]:
    """LD10/LD50/LD90 and fit quality of one sample's best model, ready to show."""
    model = (sample.get("models") or {}).get(sample.get("best_model")) or {}
    observed = sample.get("observed") or []
    treated = [o for o in observed if not o.get("control")]
    eds = []
    for ed in model.get("effective_doses") or []:
        eds.append({
            "level": ed.get("level"),
            "name": _level_name(float(ed.get("level") or 0), prefix),
            "dose": ed.get("dose"),
            "lower": ed.get("lower"),
            "upper": ed.get("upper"),
            **({"note": ed["note"]} if ed.get("note") else {}),
        })
    df = model.get("df")
    chi = model.get("chi_square")
    return {
        "label": sample.get("label"),
        "filename": sample.get("filename"),
        "unit": sample.get("unit"),
        "model": sample.get("best_model"),
        "effective_doses": eds,
        "fit": {
            "model": sample.get("best_model"),
            "intercept": model.get("intercept"),
            "slope": model.get("slope"),
            "slope_se": model.get("slope_se"),
            "deviance": model.get("deviance"),
            "chi_square": chi,
            "df": df,
            "chi_square_per_df": _finite(chi / df) if chi is not None and df else None,
            "goodness_of_fit_p": model.get("goodness_of_fit_p"),
            "heterogeneity": model.get("heterogeneity"),
            "heterogeneity_applied": model.get("heterogeneity_applied"),
            "aic": None,
        },
        "n_doses": len(treated),
        "n_individuals": float(sum(o.get("total", 0) for o in observed)),
        "control_present": bool((sample.get("control") or {}).get("present")),
    }


# --------------------------------------------------------------------------- comparison


def _effect_prefix(samples: Sequence[dict[str, Any]]) -> str:
    """LC for concentrations (per volume, ppm, molar), LD for doses."""
    concentration = 0
    for s in samples:
        unit = (s.get("unit") or "").lower()
        if unit and (unit.endswith(("/l", "/ml", "/m3", "/m³")) or unit in ("ppm", "ppb", "m", "mm", "µm", "um", "nm")
                     or "mol/l" in unit):
            concentration += 1
    return "LC" if samples and concentration == len(samples) else "LD"


class _Curve:
    """One sample's treated data and its separate fit under the common link."""

    def __init__(self, sample: dict[str, Any], link: str):
        self.label = str(sample.get("label") or sample.get("filename") or "sample")
        self.unit = sample.get("unit")
        self.x, self.y, self.n = treated_data(sample)
        beta, cov = _irls(self.x, self.y, self.n, link)
        self.beta, self.cov = beta, cov
        p = _link_inverse(link, beta[0] + beta[1] * self.x)
        self.deviance = binomial_deviance(self.y, self.n, p)
        self.pearson = _pearson(self.y, self.n, p)
        self.log_likelihood = _log_likelihood(self.y, self.n, p)
        self.df = len(self.x) - 2
        gof_p = float(stats.chi2.sf(self.pearson, self.df)) if self.df > 0 else None
        self.heterogeneity = (
            self.pearson / self.df
            if self.df > 0 and gof_p is not None and gof_p < ALPHA and self.pearson / self.df > 1
            else 1.0
        )

    def log_ed(self, level: float, link: str) -> tuple[float | None, float | None]:
        """log10 of the effective dose and its delta-method variance (heterogeneity included)."""
        a, b = float(self.beta[0]), float(self.beta[1])
        if b <= 0:
            return None, None
        m = (_link_quantile(link, level) - a) / b
        grad = np.array([-1.0 / b, -m / b])
        var = float(grad @ (self.cov * self.heterogeneity) @ grad)
        return m, var


def _choose_link(samples: Sequence[dict[str, Any]]) -> tuple[str, dict[str, Any]]:
    """The link with the lower summed AIC across files (both links have 2 parameters per file)."""
    totals: dict[str, float | None] = {}
    for link in LINKS:
        total = 0.0
        try:
            for sample in samples:
                x, y, n = treated_data(sample)
                beta, _ = _irls(x, y, n, link)
                p = _link_inverse(link, beta[0] + beta[1] * x)
                total += -2 * _log_likelihood(y, n, p) + 2 * 2
        except (ValueError, np.linalg.LinAlgError):
            totals[link] = None
            continue
        totals[link] = total
    usable = {k: v for k, v in totals.items() if v is not None}
    if not usable:
        raise ValueError("Neither link could be fitted to every file.")
    link = min(usable, key=lambda k: usable[k])
    other = next((k for k in usable if k != link), None)
    if other is not None:
        reason = (f"{link} has the lower total AIC across files ({usable[link]:.1f} vs {usable[other]:.1f} "
                  f"for {other}), so every comparison uses the {link} link.")
    else:
        reason = f"Only the {link} link could be fitted to every file."
    return link, {"link": link, "aic": {k: _finite(v) for k, v in totals.items()}, "reason": reason}


def _lr_test(
    name: str,
    description: str,
    reduced: dict[str, Any],
    full_deviance: float,
    df: int,
    heterogeneity: float,
    overdispersed: bool,
    residual_df: int,
) -> dict[str, Any]:
    delta = max(0.0, reduced["deviance"] - full_deviance)
    result: dict[str, Any] = {
        "name": name,
        "description": description,
        "df": df,
        "deviance_change": _finite(delta),
    }
    if overdispersed and residual_df > 0:
        f_value = (delta / df) / heterogeneity
        p = float(stats.f.sf(f_value, df, residual_df))
        result.update({"method": "F", "statistic": _finite(f_value), "df2": residual_df, "p_value": p})
    else:
        p = float(stats.chi2.sf(delta, df))
        result.update({"method": "chi-square", "statistic": _finite(delta), "df2": None, "p_value": p})
    result["significant"] = p < ALPHA
    return result


def compare_curves(samples: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Statistical comparison of k >= 2 dose-response curves on one common link."""
    notes: list[str] = []
    usable: list[dict[str, Any]] = []
    for s in samples:
        x, _, _ = treated_data(s)
        if len(x) < 2:
            notes.append(f"{s.get('label')}: fewer than two treated doses, left out of the comparison.")
            continue
        usable.append(s)
    if len(usable) < 2:
        return {"available": False, "notes": notes + ["Fewer than two curves could be compared."]}

    link, link_choice = _choose_link(usable)
    curves = [_Curve(s, link) for s in usable]
    labels = [c.label for c in curves]
    k = len(curves)
    prefix = _effect_prefix(usable)

    units = {c.unit for c in curves if c.unit}
    if len(units) > 1:
        notes.append(
            "The files use different dose units (" + ", ".join(sorted(units)) + "): ratios are only "
            "meaningful when every dose is in the same unit."
        )

    # Stacked data, then the three nested models.
    x = np.concatenate([c.x for c in curves])
    y = np.concatenate([c.y for c in curves])
    n = np.concatenate([c.n for c in curves])
    group = np.concatenate([np.full(len(c.x), i) for i, c in enumerate(curves)])
    indicators = np.column_stack([(group == i).astype(float) for i in range(k)])
    total_points = len(x)

    separate_deviance = float(sum(c.deviance for c in curves))
    separate_pearson = float(sum(c.pearson for c in curves))
    separate_df = total_points - 2 * k
    parallel = fit_glm(np.column_stack([indicators, x]), y, n, link)
    pooled = fit_glm(np.column_stack([np.ones_like(x), x]), y, n, link)

    # Heterogeneity of the full (separate-curves) model, Finney's rule.
    het_p = float(stats.chi2.sf(separate_pearson, separate_df)) if separate_df > 0 else None
    heterogeneity = separate_pearson / separate_df if separate_df > 0 else 1.0
    overdispersed = bool(het_p is not None and het_p < ALPHA and heterogeneity > 1)
    h = heterogeneity if overdispersed else 1.0
    if separate_df <= 0:
        notes.append(
            "Every curve has only two doses, so extra-binomial scatter cannot be checked; "
            "the tests assume binomial variation."
        )
    elif overdispersed:
        notes.append(
            f"The groups scatter more than binomial sampling explains (heterogeneity factor "
            f"{heterogeneity:.2f}, {_p_text(het_p)}), so the tests are F tests scaled by that factor."
        )

    tests = {
        "parallelism": _lr_test(
            "Parallelism",
            "Do the curves share one slope? Separate slopes vs a common slope.",
            parallel, separate_deviance, k - 1, h, overdispersed, separate_df,
        ),
        "equality": _lr_test(
            "Equality (coincidence)",
            "Are the curves the same? One pooled curve vs a separate curve for each file.",
            pooled, separate_deviance, 2 * (k - 1), h, overdispersed, separate_df,
        ),
        "equal_position": _lr_test(
            "Equal position, given parallel slopes",
            "With a common slope, do the curves sit at the same dose? Pooled curve vs parallel curves.",
            pooled, parallel["deviance"], k - 1, h, overdispersed, separate_df,
        ),
    }
    parallel_ok = not tests["parallelism"]["significant"]

    # Pairwise ratios of each effective dose (separate curves, delta method on the log ratio).
    critical = float(stats.norm.ppf(1 - ALPHA / 2))
    pairs = list(combinations(range(k), 2))
    pairwise: list[dict[str, Any]] = []
    for level in LEVELS:
        rows = []
        for i, j in pairs:
            mi, vi = curves[i].log_ed(level, link)
            mj, vj = curves[j].log_ed(level, link)
            row: dict[str, Any] = {
                "a": labels[i], "b": labels[j], "level": level, "name": _level_name(level, prefix),
                "dose_a": _finite(10**mi) if mi is not None else None,
                "dose_b": _finite(10**mj) if mj is not None else None,
                "ratio": None, "lower": None, "upper": None, "z": None, "p_value": None,
            }
            if mi is not None and mj is not None and vi is not None and vj is not None:
                diff = mi - mj
                se = math.sqrt(max(vi + vj, 0.0))
                row["ratio"] = _finite(10**diff)
                if se > 0:
                    row["lower"] = _finite(10 ** (diff - critical * se))
                    row["upper"] = _finite(10 ** (diff + critical * se))
                    z = diff / se
                    row["z"] = _finite(z)
                    row["p_value"] = float(2 * stats.norm.sf(abs(z)))
            else:
                row["note"] = "A curve does not increase with dose, so this ratio is not defined."
            rows.append(row)
        for row, adj in zip(rows, holm([r["p_value"] for r in rows])):
            row["p_adjusted"] = adj
            row["significant"] = bool(adj is not None and adj < ALPHA)
        pairwise.extend(rows)

    # Relative potency from the common-slope model (constant across levels when lines are parallel).
    relative_potency = _relative_potency(parallel, labels, pairs, h, overdispersed, separate_df, parallel_ok)

    # The ED values each curve gets under the common link, so the ratios can be read against them.
    common_estimates = []
    for c in curves:
        eds = []
        for level in LEVELS:
            m, v = c.log_ed(level, link)
            eds.append({
                "level": level, "name": _level_name(level, prefix),
                "dose": _finite(10**m) if m is not None else None,
                "lower": _finite(10 ** (m - critical * math.sqrt(v))) if m is not None and v else None,
                "upper": _finite(10 ** (m + critical * math.sqrt(v))) if m is not None and v else None,
            })
        common_estimates.append({
            "label": c.label, "intercept": _finite(c.beta[0]), "slope": _finite(c.beta[1]),
            "effective_doses": eds,
        })

    sizes = [float(c.n.sum()) for c in curves]
    verdict = _verdict(tests, pairwise, relative_potency, labels, prefix, sizes, overdispersed, k)

    return {
        "available": True,
        "link": link,
        "link_choice": link_choice,
        "effect_prefix": prefix,
        "k": k,
        "labels": labels,
        "alpha": ALPHA,
        "models": {
            "separate": {"deviance": _finite(separate_deviance), "parameters": 2 * k, "df": separate_df,
                         "pearson": _finite(separate_pearson),
                         "log_likelihood": _finite(sum(c.log_likelihood for c in curves))},
            "parallel": {"deviance": _finite(parallel["deviance"]), "parameters": parallel["parameters"],
                         "df": total_points - parallel["parameters"],
                         "common_slope": _finite(parallel["beta"][-1]),
                         "common_slope_se": _finite(math.sqrt(parallel["covariance"][-1, -1] * h)),
                         "log_likelihood": _finite(parallel["log_likelihood"])},
            "pooled": {"deviance": _finite(pooled["deviance"]), "parameters": 2,
                       "df": total_points - 2,
                       "intercept": _finite(pooled["beta"][0]), "slope": _finite(pooled["beta"][1]),
                       "log_likelihood": _finite(pooled["log_likelihood"])},
        },
        "heterogeneity": {
            "factor": _finite(heterogeneity), "chi_square": _finite(separate_pearson), "df": separate_df,
            "p_value": het_p, "applied": overdispersed,
        },
        "tests": tests,
        "pairwise": pairwise,
        "relative_potency": relative_potency,
        "common_link_estimates": common_estimates,
        "verdict": verdict,
        "notes": notes,
    }


def _relative_potency(
    parallel: dict[str, Any],
    labels: list[str],
    pairs: list[tuple[int, int]],
    h: float,
    overdispersed: bool,
    residual_df: int,
    parallel_ok: bool,
) -> dict[str, Any]:
    """ED_a / ED_b from the parallel model: 10 ** ((alpha_b - alpha_a) / beta), with Fieller limits."""
    beta = parallel["beta"]
    cov = parallel["covariance"] * h
    slope = float(beta[-1])
    k = len(labels)
    critical = (float(stats.t.ppf(1 - ALPHA / 2, residual_df)) if overdispersed and residual_df > 0
                else float(stats.norm.ppf(1 - ALPHA / 2)))
    rows = []
    for i, j in pairs:
        num = float(beta[j] - beta[i])
        v_nn = float(cov[i, i] + cov[j, j] - 2 * cov[i, j])
        v_dd = float(cov[k, k])
        v_nd = float(cov[j, k] - cov[i, k])
        row: dict[str, Any] = {"a": labels[i], "b": labels[j], "ratio": None, "lower": None, "upper": None,
                               "p_value": None}
        if slope > 0:
            log_ratio = num / slope
            lo, hi = _fieller(num, slope, v_nn, v_dd, v_nd, critical)
            row["ratio"] = _finite(10**log_ratio)
            row["lower"] = _finite(10**lo) if lo is not None else None
            row["upper"] = _finite(10**hi) if hi is not None else None
            if v_nn > 0:
                z = num / math.sqrt(v_nn)
                row["p_value"] = (float(2 * stats.t.sf(abs(z), residual_df)) if overdispersed and residual_df > 0
                                  else float(2 * stats.norm.sf(abs(z))))
        rows.append(row)
    for row, adj in zip(rows, holm([r["p_value"] for r in rows])):
        row["p_adjusted"] = adj
        row["significant"] = bool(adj is not None and adj < ALPHA)
    return {
        "available": parallel_ok and slope > 0,
        "reason": (
            "The slopes are consistent with parallel lines, so one potency ratio holds at every response level."
            if parallel_ok and slope > 0 else
            "The slopes differ, so the potency ratio changes with the response level; read the "
            "ratios at each level instead." if not parallel_ok else
            "The common slope does not increase with dose."
        ),
        "common_slope": _finite(slope),
        "pairs": rows,
    }


def _potency_phrase(a: str, b: str, ratio: float) -> str:
    """'B is about 2.3x more potent than A' from ratio = ED_a / ED_b."""
    if ratio >= 1:
        return f"{b} is about {_fmt(ratio, 2)}× more potent than {a}"
    return f"{a} is about {_fmt(1 / ratio, 2)}× more potent than {b}"


def _ci_text(lower: float | None, upper: float | None, ratio: float) -> str:
    """The CI of the 'more potent' ratio (inverted when the phrase inverts the ratio)."""
    if lower is None or upper is None:
        return "95% CI not bounded"
    if ratio >= 1:
        return f"95% CI {_fmt(lower, 2)}–{_fmt(upper, 2)}"
    return f"95% CI {_fmt(1 / upper, 2)}–{_fmt(1 / lower, 2)}"


def _verdict(
    tests: dict[str, Any],
    pairwise: list[dict[str, Any]],
    relative_potency: dict[str, Any],
    labels: list[str],
    prefix: str,
    sizes: list[float],
    overdispersed: bool,
    k: int,
) -> dict[str, Any]:
    eq = tests["equality"]
    par = tests["parallelism"]
    lines: list[str] = []
    different = bool(eq["significant"])
    ld50_rows = [r for r in pairwise if abs(r["level"] - 0.5) < 1e-9 and r["ratio"] is not None]
    name50 = f"{prefix}50"

    if different:
        headline = f"The curves differ (equality test {_p_text(eq['p_value'])})."
        if relative_potency["available"]:
            lines.append(
                f"The slopes are consistent with parallel lines (parallelism {_p_text(par['p_value'])}), "
                "so the difference is a shift along the dose axis and one relative potency applies at every level."
            )
            rp = sorted((r for r in relative_potency["pairs"] if r["ratio"] and r["significant"]),
                        key=lambda r: (r["p_adjusted"] if r["p_adjusted"] is not None else 2))
            if not rp:
                lines.append("No single pair has a relative potency that differs from 1 after Holm adjustment.")
            for r in rp[:3]:
                lines.append(
                    f"{_potency_phrase(r['a'], r['b'], r['ratio'])} ({_ci_text(r['lower'], r['upper'], r['ratio'])}"
                    + (f", adjusted {_p_text(r['p_adjusted'])}" if k > 2 else f", {_p_text(r['p_value'])}")
                    + ")."
                )
        else:
            lines.append(
                f"The slopes differ (parallelism {_p_text(par['p_value'])}), so how much more potent one "
                "curve is depends on the response level; compare LD10, LD50 and LD90 separately."
                .replace("LD", prefix)
            )
            ordered = sorted((r for r in ld50_rows if r["significant"]),
                             key=lambda r: (r["p_adjusted"] if r["p_adjusted"] is not None else 2))
            if not ordered:
                lines.append(f"No pair differs at {name50} after Holm adjustment; the difference lies elsewhere "
                             "on the curve (the low or high end).")
            for r in ordered[:3]:
                lines.append(
                    f"At {name50}, {_potency_phrase(r['a'], r['b'], r['ratio'])} "
                    f"({_ci_text(r['lower'], r['upper'], r['ratio'])}, "
                    + (f"Holm-adjusted {_p_text(r['p_adjusted'])}" if k > 2 else f"{_p_text(r['p_value'])}")
                    + ")."
                )
        if k > 2:
            sig = [r for r in ld50_rows if r["significant"]]
            lines.append(
                f"{len(sig)} of {len(ld50_rows)} pairs differ at {name50} after Holm adjustment."
            )
    else:
        headline = f"No evidence the curves differ (equality test {_p_text(eq['p_value'])})."
        lines.append(
            "This is not proof that they are the same: it means the data cannot tell them apart at the 5% level."
        )
        widest = None
        for r in ld50_rows:
            if r["lower"] and r["upper"]:
                span = max(r["upper"], 1 / r["lower"])
                if widest is None or span > widest[0]:
                    widest = (span, r)
        if widest is not None:
            r = widest[1]
            lines.append(
                f"The {name50} ratio {r['a']} / {r['b']} is {_fmt(r['ratio'], 2)} (95% CI "
                f"{_fmt(r['lower'], 2)}–{_fmt(r['upper'], 2)}), so differences up to about "
                f"{_fmt(widest[0], 2)}-fold are still compatible with the data."
            )
        if par["significant"]:
            lines.append(
                f"The slopes do differ, though (parallelism {_p_text(par['p_value'])}): the curves cross, "
                "so they may differ at the low or high end even where the 50% points agree."
            )
    small = [labels[i] for i, size in enumerate(sizes) if size < _SMALL_CURVE]
    if small:
        lines.append(
            f"Small groups ({', '.join(small)}: fewer than {_SMALL_CURVE} individuals per curve) give these "
            "tests little power, so modest real differences can go undetected."
        )
    if overdispersed:
        lines.append("The data scatter more than binomial sampling explains; the tests were widened for it.")
    return {"different": different, "headline": headline, "details": lines,
            "text": " ".join([headline] + lines)}


# --------------------------------------------------------------------------- entry point


def add_statistics(output: dict[str, Any], labels: Sequence[str] | None = None) -> dict[str, Any]:
    """Add per-file LD10/50/90, fit quality and (for 2+ files) the curve comparison to the output.

    `labels` (one per file) renames the samples so that comparisons read well. The existing keys
    (samples, comparison.reference, comparison.samples[].ratio_to_reference, summary) are kept.
    """
    from app.doseresponse import _summary  # noqa: PLC0415 - kept next to its only use

    if output.get("status") != "success":
        return output
    results = output.setdefault("results", {})
    samples: list[dict[str, Any]] = results.get("samples") or []
    if labels and len(labels) == len(samples):
        seen: dict[str, int] = {}
        for sample, label in zip(samples, labels):
            text = str(label).strip() or sample.get("label") or "sample"
            seen[text] = seen.get(text, 0) + 1
            sample["label"] = text if seen[text] == 1 else f"{text} ({seen[text]})"
        if results.get("comparison"):
            results["comparison"]["reference"] = samples[0]["label"]
            for entry, sample in zip(results["comparison"].get("samples") or [], samples):
                entry["label"] = sample["label"]
        results["summary"] = _summary(samples)

    prefix = _effect_prefix(samples)
    per_file = []
    for sample in samples:
        summary = per_file_summary(sample, prefix)
        try:
            x, y, n = treated_data(sample)
            model = (sample.get("models") or {}).get(sample.get("best_model")) or {}
            if "intercept" in model:
                p = _link_inverse(sample["best_model"], model["intercept"] + model["slope"] * x)
                summary["fit"]["aic"] = _finite(-2 * _log_likelihood(y, n, p) + 4)
        except (ValueError, KeyError, TypeError):
            pass
        sample["effective_doses"] = summary["effective_doses"]
        sample["fit"] = summary["fit"]
        per_file.append(summary)

    statistics: dict[str, Any] = {
        "levels": list(LEVELS),
        "effect_prefix": prefix,
        "per_file": per_file,
        "method": (
            "Each file: binomial GLM on log10(dose), probit and logit, best by AIC; effective doses with "
            "Fieller 95% intervals, widened by the heterogeneity factor when the fit is poor (Finney). "
            "2+ files: likelihood-ratio tests of parallelism (df k-1) and equality (df 2(k-1)) on one "
            "common link, F tests when overdispersed; pairwise ratios of LD10/LD50/LD90 by a z test on "
            "the log ratio with Holm adjustment across pairs; relative potency from the common-slope "
            "model when slopes are parallel."
        ),
    }
    if len(samples) > 1:
        try:
            comparison_stats = compare_curves(samples)
        except (ValueError, np.linalg.LinAlgError) as err:
            comparison_stats = {"available": False, "notes": [f"The curves could not be compared: {err}"]}
        comparison = results.get("comparison") or {}
        comparison.update(comparison_stats)
        results["comparison"] = comparison
        statistics["comparison_available"] = bool(comparison_stats.get("available"))
        if comparison_stats.get("available"):
            base = str(results.get("summary") or "").rstrip(". ")
            headline = comparison_stats["verdict"]["headline"]
            results["summary"] = f"{base}. {headline}" if base else headline
    results["statistics"] = statistics
    return output
