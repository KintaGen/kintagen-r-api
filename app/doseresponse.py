"""Dose-response analysis: LD50 / LC50 (also written DL50 / CL50) from counted outcomes.

Two separate steps, so each can be checked on its own:

1. `read_dose_response` turns whatever the lab sent (CSV, TSV, Excel) into one canonical
   table: dose, affected, total. It reports the column mapping it chose, so the caller can
   show it to the user before anything is fitted.
2. `fit_dose_response` fits a binomial dose-response model on log10(dose) with both the
   probit and the logit link, and estimates the dose at 50% effect with a confidence
   interval (Fieller), following the usual practice in toxicology:
     - the untreated control is not part of the regression; a non-zero control response is
       removed from the treated groups with Abbott's correction;
     - when the groups scatter more than binomial sampling explains, the confidence
       interval is widened by the heterogeneity factor and uses t instead of z (Finney).

No part of this module is specific to one organism, substance or route: it only sees
counts of affected individuals out of a group size at a series of doses.
"""

from __future__ import annotations

import csv
import io
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np
from scipy import stats

# --------------------------------------------------------------------------- reading files

# Column names seen in real lab files, in English, Portuguese and Spanish.
_DOSE_WORDS = (
    "dose", "doses", "dosis", "dosage", "concentration", "concentrations", "concentracao",
    "concentração", "concentracion", "concentración", "conc", "treatment level", "nivel",
    "nível", "exposure", "exposicao", "exposição", "dose level", "dosagem",
)
_AFFECTED_WORDS = (
    "response", "responses", "responded", "affected", "dead", "deaths", "death", "died",
    "killed", "mortality", "mortalidade", "mortos", "morto", "mortes", "obitos", "óbitos",
    "positives", "positive", "events", "incidence", "muertos", "muertes", "n dead",
    "number dead", "number affected", "r",
)
_TOTAL_WORDS = (
    "total", "n", "n total", "ntotal", "group size", "size", "exposed", "animals", "animais",
    "organisms", "organismos", "subjects", "sujeitos", "individuals", "individuos",
    "indivíduos", "number", "number tested", "tested", "insects", "larvae", "larvas",
    "replicate size", "nobs", "n exposed", "n animals",
)
# A percentage of affected individuals instead of a count.
_PERCENT_WORDS = (
    "percent", "percentage", "percent dead", "percent mortality", "mortality %",
    "mortalidade %", "porcentagem", "porcentaje", "% mortality", "% mortalidade", "%",
)

# Units written in the header, e.g. "Dose (mg/kg)" or "Conc. ug/mL".
_UNIT_PATTERN = re.compile(
    r"(µg|ug|mg|ng|pg|g|kg)\s*/\s*(kg|g|l|ml|m3|m³)|ppm|ppb|%\s*w/w|mmol/l|µmol/l|umol/l|mm|µm|um|nm|mol/l|m",
    re.IGNORECASE,
)
_UNIT_IN_BRACKETS = re.compile(r"[(\[]([^)\]]{1,20})[)\]]")

_TEXT_SUFFIXES = {".csv", ".tsv", ".txt", ".tab", ".dat"}
_EXCEL_SUFFIXES = {".xlsx", ".xlsm"}


def _clean(value: Any) -> str:
    """A cell as trimmed text ('' for empty)."""
    if value is None:
        return ""
    return str(value).strip()


def _norm_header(value: str) -> str:
    """Header text reduced for matching: lowercase, no units, no punctuation."""
    text = value.lower().strip()
    text = _UNIT_IN_BRACKETS.sub(" ", text)
    text = re.sub(r"[_\-./]+", " ", text)
    text = re.sub(r"[^a-z0-9%àáâãéêíóôõúüç ]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def _header_score(text: str, words: Sequence[str]) -> int:
    """How well a header matches a word list: 3 exact, 2 starts with, 1 contains."""
    norm = _norm_header(text)
    if not norm:
        return 0
    best = 0
    for word in words:
        if norm == word:
            return 3
        if norm.startswith(word + " ") or norm.endswith(" " + word):
            best = max(best, 2)
        elif word in norm and len(word) > 2:
            best = max(best, 1)
    return best


def parse_number(value: Any) -> float | None:
    """A number from a lab file: handles '1,5', '1 234.5', '12%', '> 100' and blanks."""
    if value is None:
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value) if math.isfinite(float(value)) else None
    text = str(value).strip()
    if not text:
        return None
    text = text.replace(" ", " ").replace("%", "").strip()
    text = re.sub(r"^[<>~≈=]+\s*", "", text).strip()
    if not text:
        return None
    # 1.234,5 (dot thousands, comma decimal) vs 1,234.5 (the other way round).
    if "," in text and "." in text:
        text = text.replace(".", "").replace(",", ".") if text.rfind(",") > text.rfind(".") \
            else text.replace(",", "")
    elif "," in text:
        # A single comma is a decimal separator unless it groups thousands (1,000).
        text = text.replace(",", "") if re.fullmatch(r"\d{1,3}(,\d{3})+", text) else text.replace(",", ".")
    text = text.replace(" ", "")
    try:
        number = float(text)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def _unit_from_header(text: str) -> str | None:
    """The dose unit written in a header, e.g. 'mg/kg' from 'Dose (mg/kg)'."""
    inside = _UNIT_IN_BRACKETS.search(text)
    candidates = [inside.group(1)] if inside else []
    candidates.append(text)
    for candidate in candidates:
        found = _UNIT_PATTERN.search(candidate)
        if found:
            unit = found.group(0)
            return re.sub(r"\s*/\s*", "/", unit).replace("ug", "µg")
    return None


def read_rows(path: Path, data: bytes | None = None) -> list[list[str]]:
    """Every row of a CSV, TSV or Excel file, as text cells."""
    suffix = path.suffix.lower()
    if suffix in _EXCEL_SUFFIXES:
        return _read_excel(path, data)
    if suffix in _TEXT_SUFFIXES or not suffix:
        return _read_text(path, data)
    raise ValueError(
        f"{path.name}: unsupported file type. Send a CSV, TSV or Excel (.xlsx) file."
    )


def _read_text(path: Path, data: bytes | None) -> list[list[str]]:
    raw = data if data is not None else path.read_bytes()
    for encoding in ("utf-8-sig", "utf-8", "latin-1"):
        try:
            text = raw.decode(encoding)
            break
        except UnicodeDecodeError:
            continue
    else:  # pragma: no cover - latin-1 decodes any byte string
        raise ValueError(f"{path.name}: the file is not readable as text.")
    sample = text[:4096]
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",;\t|")
        delimiter = dialect.delimiter
    except csv.Error:
        counts = {d: sample.count(d) for d in (",", ";", "\t", "|")}
        delimiter = max(counts, key=lambda d: counts[d]) if max(counts.values()) else ","
    return [[_clean(cell) for cell in row] for row in csv.reader(io.StringIO(text), delimiter=delimiter)]


def _read_excel(path: Path, data: bytes | None) -> list[list[str]]:
    from openpyxl import load_workbook

    source: Any = io.BytesIO(data) if data is not None else path
    book = load_workbook(source, read_only=True, data_only=True)
    try:
        sheet = book.active
        if sheet is None:  # pragma: no cover - a workbook always has an active sheet
            raise ValueError(f"{path.name}: the workbook has no sheet.")
        return [[_clean(cell) for cell in row] for row in sheet.iter_rows(values_only=True)]
    finally:
        book.close()


@dataclass
class DoseResponseTable:
    """One group of doses with counted outcomes, ready to fit."""

    doses: list[float]
    affected: list[float]
    total: list[float]
    unit: str | None = None
    label: str = ""
    # Which column each field came from, for the user to check.
    mapping: dict[str, str] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    skipped_rows: int = 0

    def as_dict(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "unit": self.unit,
            "mapping": self.mapping,
            "notes": self.notes,
            "skipped_rows": self.skipped_rows,
            "rows": [
                {
                    "dose": d,
                    "affected": a,
                    "total": t,
                    "proportion": (a / t) if t else None,
                }
                for d, a, t in zip(self.doses, self.affected, self.total)
            ],
        }


def _find_header(rows: Sequence[Sequence[str]]) -> tuple[int, dict[str, int], dict[str, str]]:
    """The header row and which column holds the dose, the count and the group size."""
    best: tuple[int, int, dict[str, int], dict[str, str]] | None = None
    for index, row in enumerate(rows[:25]):
        if not any(_clean(cell) for cell in row):
            continue
        scores = {"dose": (0, -1), "affected": (0, -1), "total": (0, -1), "percent": (0, -1)}
        for column, cell in enumerate(row):
            text = _clean(cell)
            if not text:
                continue
            for key, words in (
                ("dose", _DOSE_WORDS),
                ("affected", _AFFECTED_WORDS),
                ("total", _TOTAL_WORDS),
                ("percent", _PERCENT_WORDS),
            ):
                score = _header_score(text, words)
                if score > scores[key][0]:
                    scores[key] = (score, column)
        # "mortality %" is both a count word and a percent word: prefer percent when it wins.
        if scores["percent"][0] >= scores["affected"][0] and scores["percent"][1] == scores["affected"][1]:
            scores["affected"] = (0, -1)
        total_score = sum(s for s, _ in scores.values())
        if scores["dose"][0] and (scores["affected"][0] or scores["percent"][0]) and (
            best is None or total_score > best[0]
        ):
            columns = {key: column for key, (score, column) in scores.items() if score > 0}
            names = {key: _clean(rows[index][column]) for key, column in columns.items()}
            best = (total_score, index, columns, names)
    if best is None:
        raise ValueError(
            "No dose column and outcome column found. The file needs a header row naming "
            "the dose (or concentration) and the number affected (or a mortality %)."
        )
    return best[1], best[2], best[3]


def read_dose_response(
    path: Path, data: bytes | None = None, label: str | None = None
) -> DoseResponseTable:
    """Read one file into the canonical dose / affected / total table.

    Accepts a summary table: one row per dose, with the number affected (or a percent)
    and the group size. The group size may be a column or a single value repeated in the
    header, e.g. "n = 20".
    """
    rows = read_rows(path, data)
    if not rows:
        raise ValueError(f"{path.name}: the file is empty.")
    header_index, columns, names = _find_header(rows)
    notes: list[str] = []

    fixed_total = _fixed_total(rows[:header_index + 1]) if "total" not in columns else None
    if "total" not in columns and fixed_total is None:
        raise ValueError(
            "No group-size column found. Add a column with the number of individuals per "
            "dose (for example 'total' or 'n'), or write it once as 'n = 20'."
        )
    if fixed_total is not None:
        notes.append(f"Group size {fixed_total:g} read from the file header and used for every dose.")

    unit = _unit_from_header(names.get("dose", "")) if "dose" in columns else None
    use_percent = "affected" not in columns
    doses: list[float] = []
    affected: list[float] = []
    totals: list[float] = []
    skipped = 0

    for row in rows[header_index + 1:]:
        if not any(_clean(cell) for cell in row):
            continue
        dose = parse_number(_cell(row, columns["dose"]))
        value = parse_number(_cell(row, columns["percent" if use_percent else "affected"]))
        total = fixed_total if fixed_total is not None else parse_number(_cell(row, columns["total"]))
        if dose is None or value is None or total is None or total <= 0 or dose < 0:
            skipped += 1
            continue
        count = value / 100.0 * total if use_percent else value
        if count < 0:
            skipped += 1
            continue
        if count > total:
            # A percent column holding a fraction (0-1), or a stray value.
            if use_percent and value <= 1:
                count = value * total
            else:
                raise ValueError(
                    f"Dose {dose:g}: {value:g} affected out of {total:g} is impossible. "
                    "Check the column mapping."
                )
        doses.append(dose)
        affected.append(count)
        totals.append(total)

    if use_percent:
        notes.append("Counts were computed from a percentage column and the group size.")
    if skipped:
        notes.append(f"{skipped} row(s) without a usable dose, count or group size were ignored.")
    if len(doses) < 2:
        raise ValueError(
            "Fewer than two usable dose rows were found. Check that the dose column is numeric."
        )

    mapping = {key: names[key] for key in ("dose", "affected", "percent", "total") if key in names}
    if fixed_total is not None:
        mapping["total"] = f"fixed: {fixed_total:g}"
    return DoseResponseTable(
        doses=doses,
        affected=affected,
        total=totals,
        unit=unit,
        label=label or path.stem,
        mapping=mapping,
        notes=notes,
        skipped_rows=skipped,
    )


def _cell(row: Sequence[str], index: int) -> str:
    return _clean(row[index]) if 0 <= index < len(row) else ""


def _fixed_total(rows: Iterable[Sequence[str]]) -> float | None:
    """A group size written once, e.g. 'n = 20' or 'N per group: 20'."""
    pattern = re.compile(r"\bn\b[^0-9]{0,20}?(\d{1,6})", re.IGNORECASE)
    for row in rows:
        for cell in row:
            text = _clean(cell)
            if not text or len(text) > 60:
                continue
            found = pattern.search(text)
            if found:
                value = float(found.group(1))
                if value > 0:
                    return value
    return None


# --------------------------------------------------------------------------- the fit

_LINKS = ("probit", "logit")


def _link_inverse(link: str, eta: np.ndarray) -> np.ndarray:
    if link == "probit":
        return stats.norm.cdf(eta)
    return 1.0 / (1.0 + np.exp(-np.clip(eta, -500, 500)))


def _link_derivative(link: str, eta: np.ndarray) -> np.ndarray:
    """dp/deta, floored so a saturated group cannot divide by zero."""
    if link == "probit":
        return np.maximum(stats.norm.pdf(eta), 1e-10)
    p = _link_inverse("logit", eta)
    return np.maximum(p * (1.0 - p), 1e-10)


def _link_quantile(link: str, p: float) -> float:
    """The linear predictor that gives probability p."""
    if link == "probit":
        return float(stats.norm.ppf(p))
    return float(math.log(p / (1.0 - p)))


def binomial_deviance(y: np.ndarray, n: np.ndarray, p: np.ndarray) -> float:
    """Residual deviance of a binomial fit, with the 0 log 0 terms taken as zero."""
    p = np.clip(p, 1e-12, 1 - 1e-12)
    observed = y / n
    first = np.where(y > 0, y * np.log(np.clip(observed, 1e-12, None) / p), 0.0)
    rest = n - y
    second = np.where(rest > 0, rest * np.log(np.clip(1 - observed, 1e-12, None) / (1 - p)), 0.0)
    return float(2 * np.sum(first + second))


def _irls(
    x: np.ndarray, y: np.ndarray, n: np.ndarray, link: str, max_iter: int = 200
) -> tuple[np.ndarray, np.ndarray]:
    """Binomial GLM by iteratively reweighted least squares.

    The working response is never formed by dividing by dp/deta: a group at 0% or 100%
    drives that derivative to zero, and the division would throw the fit to infinity even
    though the model is perfectly well behaved there. Multiplying the weight through
    first cancels it exactly. Each step is also halved until the deviance stops rising,
    which is what keeps a near-separated dataset from running away.

    Returns the coefficients (intercept, slope) and their covariance matrix.
    """
    design = np.column_stack([np.ones_like(x), x])
    # Start from the observed proportions nudged off 0 and 1 (Anscombe's adjustment).
    start = (y + 0.5) / (n + 1.0)
    beta = np.linalg.lstsq(
        design, np.array([_link_quantile(link, p) for p in start]), rcond=None
    )[0]

    def state(candidate: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        eta = np.clip(design @ candidate, -40.0, 40.0)
        p = _link_inverse(link, eta)
        return eta, p, binomial_deviance(y, n, p)

    eta, p, deviance = state(beta)
    covariance = np.eye(2)
    for _ in range(max_iter):
        derivative = _link_derivative(link, eta)
        variance = np.maximum(p * (1.0 - p), 1e-12)
        weight = n * derivative**2 / variance
        # weight * working, written so that dp/deta cancels instead of dividing.
        target = weight * eta + n * derivative * (y / n - p) / variance
        weighted = design * weight[:, None]
        information = design.T @ weighted
        try:
            covariance = np.linalg.inv(information)
        except np.linalg.LinAlgError as err:  # pragma: no cover - singular only on degenerate data
            raise ValueError("The dose-response model could not be fitted (singular fit).") from err
        candidate = covariance @ (design.T @ target)
        if not np.all(np.isfinite(candidate)):
            raise ValueError("The dose-response model did not converge.")
        # Step halving: never accept a step that makes the fit worse.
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
    return beta, covariance


def _effective_dose(
    level: float,
    beta: np.ndarray,
    covariance: np.ndarray,
    link: str,
    df: int,
    heterogeneity: float,
) -> dict[str, Any]:
    """The dose at `level` effect (0-1), with a Fieller confidence interval.

    Fieller's theorem is used because the estimate is a ratio of two estimated
    coefficients; when the slope is poorly determined the interval is unbounded, and
    that is reported instead of a falsely narrow range.
    """
    intercept, slope = float(beta[0]), float(beta[1])
    if slope <= 0:
        return {"level": level, "dose": None, "lower": None, "upper": None,
                "note": "The response does not increase with dose."}
    target = _link_quantile(link, level)
    log_dose = (target - intercept) / slope
    cov = covariance * heterogeneity
    # Variance terms for (target - intercept) / slope.
    var_num = cov[0, 0]
    var_den = cov[1, 1]
    cov_nd = -cov[0, 1]
    # Finney: the t-distribution goes with the heterogeneity correction; an adequate fit
    # uses the normal value, so a small but clean design still gets a usable interval.
    critical = (
        float(stats.t.ppf(0.975, df))
        if heterogeneity > 1.0 and df > 0
        else float(stats.norm.ppf(0.975))
    )
    g = critical**2 * var_den / slope**2
    result: dict[str, Any] = {"level": level, "dose": float(10.0**log_dose)}
    if g >= 1.0:
        result.update({"lower": None, "upper": None,
                       "note": "The slope is not precise enough for a bounded interval."})
        return result
    centre = log_dose - g * cov_nd / var_den
    discriminant = var_num - 2 * log_dose * cov_nd + log_dose**2 * var_den \
        - g * (var_num - cov_nd**2 / var_den)
    if discriminant <= 0:  # pragma: no cover - guarded by g < 1 in practice
        result.update({"lower": None, "upper": None, "note": "No bounded interval."})
        return result
    half = (critical / slope) * math.sqrt(discriminant)
    lower, upper = (centre - half) / (1 - g), (centre + half) / (1 - g)
    result.update({"lower": float(10.0**lower), "upper": float(10.0**upper)})
    return result


def _fit_one_link(
    log_doses: np.ndarray, affected: np.ndarray, totals: np.ndarray, link: str, levels: Sequence[float]
) -> dict[str, Any]:
    beta, covariance = _irls(log_doses, affected, totals, link)
    eta = beta[0] + beta[1] * log_doses
    fitted = np.clip(_link_inverse(link, eta), 1e-10, 1 - 1e-10)
    expected = totals * fitted
    pearson = float(np.sum((affected - expected) ** 2 / (expected * (1 - fitted))))
    df = int(len(log_doses) - 2)
    deviance = binomial_deviance(affected, totals, fitted)
    gof_p = float(stats.chi2.sf(pearson, df)) if df > 0 else None
    # Finney's rule: when the groups scatter more than binomial sampling explains,
    # widen the interval by the heterogeneity factor.
    heterogeneity = 1.0
    if df > 0 and gof_p is not None and gof_p < 0.05 and pearson / df > 1:
        heterogeneity = pearson / df
    return {
        "link": link,
        "intercept": float(beta[0]),
        "slope": float(beta[1]),
        "slope_se": float(math.sqrt(covariance[1, 1] * heterogeneity)),
        "deviance": deviance,
        "chi_square": pearson,
        "df": df,
        "goodness_of_fit_p": gof_p,
        "heterogeneity": float(heterogeneity),
        "heterogeneity_applied": heterogeneity > 1.0,
        "effective_doses": [
            _effective_dose(level, beta, covariance, link, df, heterogeneity) for level in levels
        ],
        "fitted": [float(value) for value in fitted],
    }


def fit_dose_response(
    table: DoseResponseTable, levels: Sequence[float] = (0.1, 0.5, 0.9)
) -> dict[str, Any]:
    """Fit probit and logit models and estimate the dose at each effect level."""
    doses = np.asarray(table.doses, dtype=float)
    affected = np.asarray(table.affected, dtype=float)
    totals = np.asarray(table.total, dtype=float)
    warnings: list[str] = []

    control_mask = doses <= 0
    control_proportion = 0.0
    if control_mask.any():
        control_proportion = float(affected[control_mask].sum() / totals[control_mask].sum())
    treated = ~control_mask
    if treated.sum() < 2:
        raise ValueError("At least two treated doses above zero are needed to fit a curve.")

    doses_t, affected_t, totals_t = doses[treated], affected[treated], totals[treated]
    abbott = control_proportion > 0
    if abbott:
        if control_proportion >= 0.5:
            raise ValueError(
                f"The untreated control responded {control_proportion:.0%}. "
                "With a control that high the treated groups carry no usable information."
            )
        corrected = (affected_t / totals_t - control_proportion) / (1 - control_proportion)
        affected_t = np.clip(corrected, 0.0, 1.0) * totals_t
        warnings.append(
            f"The untreated control responded {control_proportion:.1%}; Abbott's correction "
            "was applied to the treated groups."
        )

    proportions = affected_t / totals_t
    if proportions.max() < 0.5:
        warnings.append(
            "No dose reached 50% response, so the estimate is extrapolated beyond the data."
        )
    if proportions.min() > 0.5:
        warnings.append(
            "Every dose exceeded 50% response, so the estimate is extrapolated below the data."
        )
    if np.sum((proportions > 0.0) & (proportions < 1.0)) < 2:
        warnings.append(
            "Fewer than two doses gave a partial response; the slope is poorly determined."
        )
    if len(doses_t) < 3:
        warnings.append("Only two treated doses: the fit has no degrees of freedom to check it.")

    log_doses = np.log10(doses_t)
    models = {}
    for link in _LINKS:
        try:
            models[link] = _fit_one_link(log_doses, affected_t, totals_t, link, levels)
        except (ValueError, np.linalg.LinAlgError) as err:
            models[link] = {"link": link, "error": str(err)}
    usable = {name: m for name, m in models.items() if "error" not in m}
    if not usable:
        raise ValueError("Neither the probit nor the logit model could be fitted to this data.")
    best = min(usable, key=lambda name: usable[name]["deviance"])

    curve = _curve_points(doses_t, usable[best], best)
    primary = next(
        (ed for ed in usable[best]["effective_doses"] if abs(ed["level"] - 0.5) < 1e-9), None
    )
    return {
        "label": table.label,
        "unit": table.unit,
        "mapping": table.mapping,
        "notes": table.notes,
        "observed": [
            {
                "dose": float(d),
                "affected": float(a),
                "total": float(t),
                "proportion": float(a / t),
                "control": bool(d <= 0),
            }
            for d, a, t in zip(doses, affected, totals)
        ],
        "control": {
            "present": bool(control_mask.any()),
            "proportion": control_proportion,
            "abbott_applied": abbott,
        },
        "models": models,
        "best_model": best,
        "estimate": primary,
        "curve": curve,
        "warnings": warnings + _interpretation_warnings(table),
    }


_DEATH_WORDS = ("dead", "death", "deaths", "died", "killed", "mortality", "mortalidade", "mortos",
                "morto", "mortes", "obitos", "óbitos", "muertos", "muertes", "lethal", "letal")


def _interpretation_warnings(table: Any) -> list[str]:
    """What the table does not say: dose units, and whether 'affected' means dead.

    A fitted 50% dose is an LD50/LC50 only when the counted response is death; otherwise it is an
    ED50/EC50 for whatever was counted.
    """
    notes: list[str] = []
    if not table.unit:
        notes.append(
            "No dose unit in the header (e.g. 'Dose (mg/kg)'), so the doses are reported in the table's own units."
        )
    header = str((table.mapping or {}).get("affected", "")).lower()
    if not any(word in header for word in _DEATH_WORDS):
        notes.append(
            f"The response column ('{header or 'response'}') does not say it counts deaths. The 50% dose is an "
            "LD50/LC50 only if the counted endpoint is death in a described study (species, route, exposure "
            "time); otherwise read it as an ED50/EC50 for the counted response."
        )
    return notes


def _curve_points(doses: np.ndarray, model: dict[str, Any], link: str, count: int = 120) -> dict[str, list[float]]:
    """The fitted curve over the dose range, for plotting on a log axis."""
    low, high = float(doses.min()), float(doses.max())
    estimate = next((ed["dose"] for ed in model["effective_doses"] if ed.get("dose")), None)
    if estimate:
        low, high = min(low, estimate), max(high, estimate)
    span = math.log10(high) - math.log10(low) or 1.0
    grid = np.logspace(math.log10(low) - 0.15 * span, math.log10(high) + 0.15 * span, count)
    eta = model["intercept"] + model["slope"] * np.log10(grid)
    return {
        "dose": [float(value) for value in grid],
        "proportion": [float(value) for value in _link_inverse(link, eta)],
    }


def _ratio(a: dict[str, Any], b: dict[str, Any]) -> dict[str, Any] | None:
    """Potency ratio of two independent estimates, with an approximate interval."""
    if not (a.get("dose") and b.get("dose")):
        return None
    ratio = a["dose"] / b["dose"]
    # Log-scale standard errors from each interval (symmetric in log dose).
    def log_se(ed: dict[str, Any]) -> float | None:
        if not ed.get("lower") or not ed.get("upper"):
            return None
        return (math.log10(ed["upper"]) - math.log10(ed["lower"])) / (2 * 1.96)

    se_a, se_b = log_se(a), log_se(b)
    if se_a is None or se_b is None:
        return {"ratio": ratio, "lower": None, "upper": None}
    se = math.sqrt(se_a**2 + se_b**2)
    centre = math.log10(ratio)
    return {
        "ratio": ratio,
        "lower": float(10 ** (centre - 1.96 * se)),
        "upper": float(10 ** (centre + 1.96 * se)),
    }


def analyze_dose_response_files(
    paths: Sequence[Path], display_names: Sequence[str] | None = None
) -> dict[str, Any]:
    """Read and fit every file; compare them when there is more than one."""
    names = list(display_names) if display_names else [p.name for p in paths]
    samples: list[dict[str, Any]] = []
    try:
        for path, name in zip(paths, names):
            table = read_dose_response(path, label=Path(name).stem)
            result = fit_dose_response(table)
            result["filename"] = name
            samples.append(result)
    except ValueError as err:
        return {"status": "error", "error": str(err)}

    comparison = None
    if len(samples) > 1:
        reference = samples[0]
        comparison = {
            "reference": reference["label"],
            "samples": [
                {
                    "label": s["label"],
                    "estimate": s["estimate"],
                    "unit": s["unit"],
                    "ratio_to_reference": _ratio(s["estimate"] or {}, reference["estimate"] or {}),
                }
                for s in samples
            ],
        }
    return {"status": "success", "results": {"samples": samples, "comparison": comparison,
                                             "summary": _summary(samples)}}


def _summary(samples: Sequence[dict[str, Any]]) -> str:
    parts = []
    for sample in samples:
        estimate = sample.get("estimate") or {}
        unit = f" {sample['unit']}" if sample.get("unit") else ""
        if estimate.get("dose") is None:
            parts.append(f"{sample['label']}: no estimate")
            continue
        text = f"{sample['label']}: 50% effect at {estimate['dose']:.4g}{unit}"
        if estimate.get("lower") and estimate.get("upper"):
            text += f" (95% CI {estimate['lower']:.4g}-{estimate['upper']:.4g})"
        parts.append(text)
    return "; ".join(parts)
