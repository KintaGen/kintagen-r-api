"""Local GC-MS (electron ionization) library search, the way NIST MS Search does it.

The library is a local copy of MoNA's public GC-MS spectra (built by scripts/build_library.py
into app/spectral_library/). It is loaded once, on first use, and every peak spectrum of a run
is matched against all of it with a few numpy matrix products, so identification is fast,
repeatable and works without network.

Scoring (Stein & Scott, "Optimization and testing of mass spectral library search algorithms
for compound identification", J. Am. Soc. Mass Spectrom. 1994, 5, 859-866; the scheme used
by NIST MS Search):

- Each ion is weighted W = (m/z)^3 * I^0.6, which favours the heavier, more specific ions.
- Dot product F_D = (sum W_U W_L)^2 / (sum W_U^2 * sum W_L^2), the squared weighted cosine.
- Ratio term F_R = (1 / N_LU) * sum over consecutive shared ions of
  (W_L,i * W_U,i-1 / (W_L,i-1 * W_U,i))^n, with n = +1 or -1 so each ratio is <= 1.
- Match score = (N_U * F_D + N_LU * F_R) / (N_U + N_LU) * 1000, where N_U is the number of
  ions in the unknown and N_LU the number shared with the library spectrum.
- Reverse score: the same dot product using only the ions present in the library spectrum,
  so extra ions from co-eluting compounds in the unknown are not held against the hit.

Like NIST, above 900 is an excellent match, 800-900 good, 700-800 fair, below 600 poor. Hits
below Settings.library_min_score (700 by default) are not reported.
"""

from __future__ import annotations

import asyncio
import hashlib
import json
import logging
import math
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from app.config import Settings

logger = logging.getLogger(__name__)

LIBRARY_DIR = Path(__file__).resolve().parent / "spectral_library"
LIBRARY_FILE = LIBRARY_DIR / "gcms_ei_library.npz"
SIDECAR_FILE = LIBRARY_DIR / "gcms_ei_library.json"

MZ_POWER = 3.0  # Stein & Scott 1994
INTENSITY_POWER = 0.6  # Stein & Scott 1994
MAX_MZ = 700
MIN_QUERY_IONS = 3  # fewer ions than this cannot tell compounds apart
# With m/z^3 weighting one shared heavy ion can give a high dot product on its own; a hit
# must share at least this many ions with the unknown.
MIN_SHARED_IONS = 3
PRESCREEN = 50  # candidates per peak, by dot product, that get the full composite score
TOP_HITS = 5  # best hit plus up to 4 alternatives (distinct compounds)
ALTERNATIVE_MARGIN = 100  # alternatives may score this much below the reporting threshold
MONA_RECORD_URL = "https://mona.fiehnlab.ucdavis.edu/spectra/display/{}"


def _strings(data: Any, field: str) -> list[str]:
    blob = data[f"{field}_utf8"].tobytes()
    offsets = data[f"{field}_offsets"]
    return [blob[offsets[i] : offsets[i + 1]].decode("utf-8") for i in range(offsets.size - 1)]


@dataclass
class SpectralLibrary:
    info: dict[str, Any]
    offsets: np.ndarray
    mz: np.ndarray
    intensity: np.ndarray
    ids: list[str]
    names: list[str]
    inchikeys: list[str]
    formulas: list[str]
    exact_mass: np.ndarray
    collection: list[str]
    license: list[str]
    weighted: np.ndarray  # (records, MAX_MZ + 1), rows of unit length

    @property
    def size(self) -> int:
        return len(self.ids)

    @property
    def source_label(self) -> str:
        return f"MoNA GC-MS (local copy, {self.info.get('downloaded', 'unknown date')})"

    def spectrum(self, i: int) -> list[dict[str, float]]:
        a, b = int(self.offsets[i]), int(self.offsets[i + 1])
        return [
            {"mz": float(m), "intensity": round(float(v) / 9.99, 2)}
            for m, v in zip(self.mz[a:b], self.intensity[a:b])
        ]

    def compound_key(self, i: int) -> str:
        # Stereoisomers share the first InChIKey block and give the same EI spectrum.
        return self.inchikeys[i][:14] if self.inchikeys[i] else self.names[i].lower()


def _verify_and_load() -> SpectralLibrary:
    info = json.loads(SIDECAR_FILE.read_text())
    raw = LIBRARY_FILE.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    if sha != info.get("sha256"):
        raise ValueError(f"{LIBRARY_FILE.name} sha256 {sha} does not match its sidecar ({info.get('sha256')}).")
    with np.load(LIBRARY_FILE, allow_pickle=False) as data:
        offsets = data["peak_offsets"].astype(np.int64)
        mz = data["peak_mz"].astype(np.int64)
        intensity = data["peak_intensity"].astype(np.float64)
        collections = _strings(data, "libraries")
        licenses = _strings(data, "licenses")
        lib = SpectralLibrary(
            info=info,
            offsets=offsets,
            mz=mz,
            intensity=intensity,
            ids=_strings(data, "id"),
            names=_strings(data, "name"),
            inchikeys=_strings(data, "inchikey"),
            formulas=_strings(data, "formula"),
            exact_mass=data["exact_mass"].astype(np.float64),
            collection=[collections[k] for k in data["library_index"]],
            license=[licenses[k] for k in data["license_index"]],
            weighted=np.empty(0, dtype=np.float32),
        )
    rows = np.repeat(np.arange(offsets.size - 1), np.diff(offsets))
    keep = mz <= MAX_MZ
    dense = np.zeros((offsets.size - 1, MAX_MZ + 1), dtype=np.float64)
    dense[rows[keep], mz[keep]] = _weights(mz[keep].astype(np.float64), intensity[keep])
    norms = np.linalg.norm(dense, axis=1, keepdims=True)
    lib.weighted = (dense / np.where(norms > 0, norms, 1.0)).astype(np.float32)
    return lib


def _weights(mz: np.ndarray, intensity: np.ndarray) -> np.ndarray:
    return np.power(mz, MZ_POWER) * np.power(np.clip(intensity, 0.0, None), INTENSITY_POWER)


_lock = threading.Lock()
_library: SpectralLibrary | None = None
_load_error: str | None = None


def load_library() -> SpectralLibrary | None:
    """The library, loaded and checked against its sidecar's sha256 on first use (then cached)."""
    global _library, _load_error
    if _library is not None or _load_error is not None:
        return _library
    with _lock:
        if _library is None and _load_error is None:
            try:
                _library = _verify_and_load()
            except Exception as exc:  # missing or altered file: identification is skipped, not faked
                _load_error = str(exc)
                logger.error("Spectral library unavailable: %s", exc)
    return _library


def library_info() -> dict[str, Any]:
    """Provenance of the library, for reports (small; does not load the spectra)."""
    try:
        info = json.loads(SIDECAR_FILE.read_text())
    except Exception:
        return {"available": False}
    lib = load_library()
    return {
        "available": lib is not None,
        "source": info.get("source"),
        "source_url": info.get("source_url"),
        "downloaded": info.get("downloaded"),
        "records": info.get("records"),
        "file": info.get("file"),
        "sha256": info.get("sha256"),
        "license": info.get("license"),
        "attribution": info.get("attribution"),
        "scoring": "NIST-style composite match factor (Stein & Scott 1994), weights m/z^3 * I^0.6",
        **({"error": _load_error} if _load_error else {}),
    }


def _query_vector(points: list[dict[str, Any]]) -> np.ndarray | None:
    mz = np.array([float(p.get("mz") or 0.0) for p in points], dtype=np.float64)
    it = np.array([float(p.get("relative_intensity", p.get("intensity")) or 0.0) for p in points], dtype=np.float64)
    if mz.size == 0:
        return None
    bins = np.rint(mz).astype(np.int64)
    ok = (bins >= 1) & (bins <= MAX_MZ) & np.isfinite(it) & (it > 0)
    raw = np.bincount(bins[ok], weights=it[ok], minlength=MAX_MZ + 1)
    if np.count_nonzero(raw) < MIN_QUERY_IONS:
        return None
    raw = raw / raw.max() * 999.0
    return _weights(np.arange(MAX_MZ + 1, dtype=np.float64), raw)


def _composite(q: np.ndarray, cand: np.ndarray, forward: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Composite and reverse scores (0-1) for one query against candidate rows."""
    present = cand > 0
    q_present = q > 0
    n_u = int(np.count_nonzero(q_present))
    # Reverse: dot product over the library spectrum's ions only.
    dot = cand @ q
    rev_norm = np.sqrt((present * (q * q)).sum(axis=1))
    reverse = np.where(rev_norm > 0, dot / np.where(rev_norm > 0, rev_norm, 1.0), 0.0) ** 2
    # Ratio of consecutive shared ions.
    common = present & q_present
    n_lu = common.sum(axis=1)
    cols = np.arange(q.size)
    idx = np.where(common, cols, -1)
    prev = np.concatenate([np.full((cand.shape[0], 1), -1), np.maximum.accumulate(idx, axis=1)[:, :-1]], axis=1)
    pair = common & (prev >= 0)
    prev_safe = np.where(prev >= 0, prev, 0)
    l_prev = np.take_along_axis(cand, prev_safe, axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = (cand * q[prev_safe]) / (l_prev * q[None, :])
        ratio = np.where(ratio > 1.0, 1.0 / ratio, ratio)
    ratio = np.where(pair & np.isfinite(ratio), ratio, 0.0)
    f_r = np.where(n_lu > 0, ratio.sum(axis=1) / np.maximum(n_lu, 1), 0.0)
    composite = np.where(n_lu >= 2, (n_u * forward + n_lu * f_r) / (n_u + n_lu), forward)
    return np.clip(composite, 0.0, 1.0), np.clip(reverse, 0.0, 1.0), n_lu


def search(spectra: list[list[dict[str, Any]]], top: int = TOP_HITS) -> list[list[dict[str, Any]]]:
    """Ranked hits (distinct compounds, best first) for each spectrum; [] for unusable spectra."""
    lib = load_library()
    out: list[list[dict[str, Any]]] = [[] for _ in spectra]
    if lib is None or not spectra:
        return out
    vectors = [_query_vector(s or []) for s in spectra]
    usable = [i for i, v in enumerate(vectors) if v is not None]
    if not usable:
        return out
    queries = np.stack([vectors[i] for i in usable])
    unit = queries / np.linalg.norm(queries, axis=1, keepdims=True)
    forward_all = np.clip((unit.astype(np.float32) @ lib.weighted.T).astype(np.float64), 0.0, 1.0) ** 2
    k = min(PRESCREEN, lib.size)
    for row, i in enumerate(usable):
        cands = np.argpartition(-forward_all[row], k - 1)[:k]
        composite, reverse, shared = _composite(
            unit[row], lib.weighted[cands].astype(np.float64), forward_all[row, cands]
        )
        order = np.lexsort((-reverse, -composite))
        seen: set[str] = set()
        for j in order:
            if shared[j] < MIN_SHARED_IONS:
                continue
            c = int(cands[j])
            key = lib.compound_key(c)
            if key in seen:
                continue
            seen.add(key)
            out[i].append(
                {
                    "index": c,
                    "match_score": int(round(composite[j] * 1000)),
                    "reverse_score": int(round(reverse[j] * 1000)),
                    "dot_product": int(round(forward_all[row, c] * 1000)),
                    "matched_ions": int(shared[j]),
                }
            )
            if len(out[i]) >= top:
                break
    return out


def _hit_fields(lib: SpectralLibrary, c: int) -> dict[str, Any]:
    mass = float(lib.exact_mass[c])
    return {
        "match_name": lib.names[c],
        "inchikey": lib.inchikeys[c] or None,
        "formula": lib.formulas[c] or None,
        "exact_mass": round(mass, 5) if math.isfinite(mass) else None,
        "library_id": lib.ids[c] or None,
    }


def match_spectra(spectra_data: list[dict[str, Any]], min_score: int = 700) -> list[dict[str, Any]]:
    """library_matches entries for the peaks whose best hit scores at least min_score (0-1000)."""
    lib = load_library()
    if lib is None:
        return []
    hits = search([s.get("spectrum_data") or [] for s in spectra_data])
    matches: list[dict[str, Any]] = []
    for spec, ranked in zip(spectra_data, hits):
        if not ranked or ranked[0]["match_score"] < min_score:
            continue
        best = ranked[0]
        c = best["index"]
        floor = max(0, min_score - ALTERNATIVE_MARGIN)
        matches.append(
            {
                "peak_number": spec["peak_number"],
                **_hit_fields(lib, c),
                "similarity_score": round(best["match_score"] / 1000.0, 3),
                "match_score": best["match_score"],
                "reverse_score": best["reverse_score"],
                "library_source": lib.source_label,
                "library_spectrum": lib.spectrum(c),
                "alternatives": [
                    {
                        "match_name": lib.names[h["index"]],
                        "match_score": h["match_score"],
                        "inchikey": lib.inchikeys[h["index"]] or None,
                        "formula": lib.formulas[h["index"]] or None,
                        "reverse_score": h["reverse_score"],
                        "library_id": lib.ids[h["index"]] or None,
                    }
                    for h in ranked[1:]
                    if h["match_score"] >= floor
                ],
                # Optional extras.
                "matched_ions": best["matched_ions"],
                "library_collection": lib.collection[c],
                "library_license": lib.license[c],
                "library_url": MONA_RECORD_URL.format(lib.ids[c]) if lib.ids[c] else None,
            }
        )
    return matches


async def identify_peaks(spectra_data: list[dict[str, Any]], settings: Settings) -> list[dict[str, Any]]:
    """Local library first. With MONA_ONLINE=1, peaks it could not identify are also sent to
    MoNA's online similarity search (short timeout; failures are ignored)."""
    spectra = spectra_data[: settings.mona_max_peaks]
    matches = await asyncio.to_thread(match_spectra, spectra, settings.library_min_score)
    if settings.mona_online:
        from app.mona import identify_top_peaks

        found = {m["peak_number"] for m in matches}
        rest = [s for s in spectra if s.get("peak_number") not in found]
        if rest:
            matches.extend(await identify_top_peaks(rest, settings))
            matches.sort(key=lambda m: m["peak_number"])
    return matches
