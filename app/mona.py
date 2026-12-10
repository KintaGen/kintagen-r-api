"""MoNA online similarity search: optional fallback (MONA_ONLINE=1) for app/library.py."""

from __future__ import annotations

import asyncio
import logging
from typing import Any

import httpx

from app.config import Settings

logger = logging.getLogger(__name__)


def _parse_library_spectrum(raw_spectrum: str | None) -> list[dict[str, float]]:
    if not raw_spectrum:
        return []
    points: list[dict[str, float]] = []
    for token in raw_spectrum.split():
        if ":" not in token:
            continue
        mz_str, int_str = token.split(":", 1)
        try:
            points.append({"mz": float(mz_str), "intensity": float(int_str)})
        except ValueError:
            continue
    return points


def _extract_compound_name(hit: dict[str, Any]) -> str:
    compounds = hit.get("compound") or []
    if not compounds:
        return "Unknown"
    names = compounds[0].get("names") or []
    if not names:
        return "Unknown"
    return str(names[0].get("name") or "Unknown")


def _score(hit: dict[str, Any]) -> float | None:
    try:
        return float(hit.get("score"))
    except (TypeError, ValueError):
        return None


def _compound_fields(hit: dict[str, Any]) -> dict[str, Any]:
    """InChIKey, formula, exact mass and record id of a MoNA hit (None when missing)."""
    compound = (hit.get("compound") or [{}])[0] or {}
    meta = {str(m.get("name") or "").lower(): m.get("value") for m in compound.get("metaData") or []}
    try:
        mass = float(meta.get("total exact mass")) if meta.get("total exact mass") is not None else None
    except (TypeError, ValueError):
        mass = None
    return {
        "inchikey": compound.get("inchiKey") or meta.get("inchikey") or None,
        "formula": meta.get("molecular formula") or None,
        "exact_mass": mass,
        "library_id": hit.get("id") or None,
    }


async def identify_single_peak(
    client: httpx.AsyncClient,
    peak_data: dict[str, Any],
    settings: Settings,
) -> dict[str, Any] | None:
    """Query MoNA similarity search for a single peak spectrum."""
    spectrum_points = peak_data.get("spectrum_data") or []
    if not spectrum_points:
        return None

    spectrum_string = " ".join(
        f"{p['mz']:.4f}:{(p.get('relative_intensity') or 0.0):.0f}"
        for p in spectrum_points
    )
    payload = {
        "spectrum": spectrum_string,
        "minSimilarity": settings.mona_min_similarity,
        "algorithm": "default",
    }

    try:
        response = await client.post(
            settings.mona_api_url,
            json=payload,
            headers={
                "Content-Type": "application/json",
                "User-Agent": "MassSpecWorker/1.0",
            },
            timeout=settings.mona_timeout_seconds,
        )
        if not response.is_success:
            return None

        api_results = response.json()
        if not api_results:
            return None

        best_hit = api_results[0]
        hit_obj = best_hit.get("hit") or {}
        score = _score(best_hit)
        return {
            "peak_number": peak_data["peak_number"],
            "match_name": _extract_compound_name(hit_obj),
            "similarity_score": best_hit.get("score"),
            "match_score": int(round(score * 1000)) if score is not None else 0,
            "reverse_score": None,
            **_compound_fields(hit_obj),
            "library_source": "MoNA online similarity search",
            "library_spectrum": _parse_library_spectrum(hit_obj.get("spectrum")),
            "alternatives": [
                {
                    "match_name": _extract_compound_name(alt.get("hit") or {}),
                    "match_score": int(round((_score(alt) or 0.0) * 1000)),
                    "inchikey": _compound_fields(alt.get("hit") or {})["inchikey"],
                    "formula": _compound_fields(alt.get("hit") or {})["formula"],
                }
                for alt in api_results[1:5]
                if isinstance(alt, dict)
            ],
        }
    except Exception as exc:
        logger.warning(
            "Peak #%s MoNA lookup failed/timed out: %s",
            peak_data.get("peak_number"),
            exc,
        )
        return None


async def identify_top_peaks(
    spectra_data: list[dict[str, Any]],
    settings: Settings,
    client: httpx.AsyncClient | None = None,
) -> list[dict[str, Any]]:
    """Identify up to settings.mona_max_peaks spectra with bounded concurrency."""
    top_spectra = spectra_data[: settings.mona_max_peaks]
    if not top_spectra:
        return []

    semaphore = asyncio.Semaphore(max(1, settings.mona_concurrency))

    async def _bounded_lookup(
        http_client: httpx.AsyncClient, spec: dict[str, Any]
    ) -> dict[str, Any] | None:
        async with semaphore:
            return await identify_single_peak(http_client, spec, settings)

    if client is not None:
        raw_matches = await asyncio.gather(
            *(_bounded_lookup(client, spec) for spec in top_spectra)
        )
    else:
        async with httpx.AsyncClient() as owned_client:
            raw_matches = await asyncio.gather(
                *(_bounded_lookup(owned_client, spec) for spec in top_spectra)
            )

    return [match for match in raw_matches if match is not None]
