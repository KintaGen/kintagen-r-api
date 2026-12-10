"""PubChem lookups for gcms-identify.

PubChem has no spectrum search, so it never identifies a peak by itself. It is used twice:

1. ``enrich_matches``: a peak that the spectral library already matched gets its PubChem record
   (CID, IUPAC name, formula, monoisotopic mass, SMILES, page and structure image), looked up by
   InChIKey, or by name when there is no InChIKey.
2. ``mass_candidates``: for unmatched peaks of a high-resolution run, the base-peak ion is taken as
   a molecular ion, converted to a neutral mass and searched in PubChem within +/-5 ppm. These are
   candidates with the right mass, not identifications.

Only compound names, InChIKeys and masses are sent to PubChem: never file names, user data or
wallets. Requests stay under PubChem's limit of 5 per second, time out after a few seconds, and
any failure just leaves the PubChem fields empty: the run never fails because of PubChem.
"""

from __future__ import annotations

import asyncio
import logging
import re
import threading
import time
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Any, AsyncIterator

import httpx

from app.config import Settings
from app.gcms import read_scan_polarity

logger = logging.getLogger(__name__)

PUG_REST = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
COMPOUND_PAGE = "https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"
STRUCTURE_IMAGE = PUG_REST + "/compound/cid/{cid}/PNG?image_size=300x300"
# Generic client name: no personal or project-owner details.
HEADERS = {"User-Agent": "Invoka-GCMS/1.0 (PubChem PUG REST client)", "Accept": "application/json"}
PROPERTIES = (
    "Title,IUPACName,MolecularFormula,MonoisotopicMass,ConnectivitySMILES,SMILES,Charge,CovalentUnitCount"
)

REQUESTS_PER_SECOND = 4.0  # PubChem allows at most 5
CONCURRENCY = 3
PROPERTY_BATCH = 100

ELECTRON_MASS = 0.000548579909
PROTON_MASS = 1.007276466621
MASS_PPM = 5.0
SEARCH_CIDS = 25  # the first CIDs of a mass search whose formula and name are fetched
MAX_CANDIDATES = 5

# neutral mass = ion m/z + shift
ION_ASSUMPTIONS: dict[str, tuple[tuple[str, float], ...]] = {
    "positive": (("M+•", ELECTRON_MASS), ("[M+H]+", -PROTON_MASS)),
    "negative": (("M-•", -ELECTRON_MASS), ("[M-H]-", PROTON_MASS)),
}

HIGH_RES_RULE = (
    "High resolution when at least 3 peak spectra exist, at least 80% of the m/z values carry real "
    "third and fourth decimals (not on a 0.01 grid; read from the raw scans when possible), and at "
    "least 60% of the base-peak m/z values are more than 0.05 from a whole number."
)
MIN_SPECTRA = 3
MIN_FINE_FRACTION = 0.8
MIN_OFF_INTEGER_FRACTION = 0.6
OFF_INTEGER_DA = 0.05

_INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
# Deuterium / tritium in a formula (isotope-labelled standards), not Db/Ds/Dy or Ta/Tb/Tc/...
_LABELLED = re.compile(r"D(?![bsy])|T(?![abcehilms])")
_NOT_FOUND = object()

_cid_cache: dict[str, int | None] = {}
_property_cache: dict[int, dict[str, Any]] = {}
_mass_cache: dict[tuple[str, str], list[int]] = {}
_CACHE_LIMIT = 5000

# Tests replace this with an httpx.MockTransport.
_TRANSPORT: httpx.AsyncBaseTransport | None = None

_slot_lock = threading.Lock()
_next_slot = 0.0


def clear_cache() -> None:
    _cid_cache.clear()
    _property_cache.clear()
    _mass_cache.clear()


def _remember(cache: dict[Any, Any], key: Any, value: Any) -> None:
    if len(cache) >= _CACHE_LIMIT:
        cache.clear()
    cache[key] = value


async def _throttle() -> None:
    """Space request starts by 1/REQUESTS_PER_SECOND across every run in this process."""
    global _next_slot
    with _slot_lock:
        now = time.monotonic()
        slot = max(now, _next_slot)
        _next_slot = slot + 1.0 / REQUESTS_PER_SECOND
    if slot > now:
        await asyncio.sleep(slot - now)


@asynccontextmanager
async def _client_scope(client: httpx.AsyncClient | None) -> AsyncIterator[httpx.AsyncClient]:
    if client is not None:
        yield client
        return
    async with httpx.AsyncClient(transport=_TRANSPORT) as owned:
        yield owned


def _float(value: Any) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _record(props: dict[str, Any]) -> dict[str, Any]:
    cid = int(props["CID"])
    mass = _float(props.get("MonoisotopicMass"))
    return {
        "cid": cid,
        "title": props.get("Title"),
        "iupac_name": props.get("IUPACName"),
        "formula": props.get("MolecularFormula"),
        "monoisotopic_mass": round(mass, 6) if mass is not None else None,
        "smiles": props.get("ConnectivitySMILES") or props.get("SMILES") or props.get("CanonicalSMILES"),
        "url": COMPOUND_PAGE.format(cid=cid),
        "image_url": STRUCTURE_IMAGE.format(cid=cid),
    }


class _PubChem:
    def __init__(self, client: httpx.AsyncClient, settings: Settings) -> None:
        self.client = client
        self.timeout = settings.pubchem_timeout_seconds
        self.deadline = time.monotonic() + settings.pubchem_budget_seconds
        self.semaphore = asyncio.Semaphore(CONCURRENCY)

    async def request(self, path: str, form: dict[str, str] | None = None) -> Any:
        """Parsed JSON, _NOT_FOUND on 404, or None on any other failure (not cached)."""
        if time.monotonic() > self.deadline:
            return None
        async with self.semaphore:
            await _throttle()
            try:
                url = f"{PUG_REST}/{path}"
                if form is not None:
                    response = await self.client.post(url, data=form, headers=HEADERS, timeout=self.timeout)
                else:
                    response = await self.client.get(url, headers=HEADERS, timeout=self.timeout)
            except Exception as exc:
                logger.warning("PubChem request failed: %s", type(exc).__name__)
                return None
        if response.status_code == 404:
            return _NOT_FOUND
        if not response.is_success:
            logger.warning("PubChem answered HTTP %s", response.status_code)
            return None
        try:
            return response.json()
        except ValueError:
            return None

    async def cid(self, kind: str, value: str) -> Any:
        """First CID for an InChIKey or a name; _NOT_FOUND, or None when PubChem did not answer."""
        key = f"{kind}:{value.lower() if kind == 'name' else value}"
        if key in _cid_cache:
            cached = _cid_cache[key]
            return _NOT_FOUND if cached is None else cached
        if kind == "inchikey":
            data = await self.request(f"compound/inchikey/{value}/cids/JSON")
        else:
            data = await self.request("compound/name/cids/JSON", form={"name": value})
        if data is _NOT_FOUND:
            _remember(_cid_cache, key, None)
            return _NOT_FOUND
        if data is None:
            return None
        cids = [c for c in (data.get("IdentifierList") or {}).get("CID") or [] if isinstance(c, int) and c > 0]
        _remember(_cid_cache, key, cids[0] if cids else None)
        return cids[0] if cids else _NOT_FOUND

    async def properties(self, cids: list[int]) -> dict[int, dict[str, Any]]:
        wanted = [c for c in dict.fromkeys(cids) if c not in _property_cache]
        chunks = [wanted[i : i + PROPERTY_BATCH] for i in range(0, len(wanted), PROPERTY_BATCH)]
        answers = await asyncio.gather(
            *(
                self.request(f"compound/cid/property/{PROPERTIES}/JSON", form={"cid": ",".join(map(str, chunk))})
                for chunk in chunks
            )
        )
        for data in answers:
            if not isinstance(data, dict):
                continue
            for props in (data.get("PropertyTable") or {}).get("Properties") or []:
                if isinstance(props, dict) and props.get("CID"):
                    _remember(_property_cache, int(props["CID"]), props)
        return {c: _property_cache[c] for c in cids if c in _property_cache}

    async def cids_by_mass(self, low: float, high: float) -> list[int] | None:
        """CIDs with a monoisotopic mass in [low, high], in PubChem's own order (best-known first)."""
        key = (f"{low:.5f}", f"{high:.5f}")
        if key in _mass_cache:
            return _mass_cache[key]
        data = await self.request(f"compound/monoisotopic_mass/range/{key[0]}/{key[1]}/cids/JSON")
        if data is None:
            return None
        cids = [] if data is _NOT_FOUND else (data.get("IdentifierList") or {}).get("CID") or []
        cids = [c for c in cids if isinstance(c, int) and c > 0][:SEARCH_CIDS]
        _remember(_mass_cache, key, cids)
        return cids


async def enrich_matches(
    library_matches: list[dict[str, Any]],
    settings: Settings,
    client: httpx.AsyncClient | None = None,
) -> list[dict[str, Any]]:
    """Set match["pubchem"] on every library match: a PubChem record, or None."""
    for match in library_matches:
        match["pubchem"] = None
    if not library_matches:
        return library_matches
    try:
        async with _client_scope(client) as http:
            pubchem = _PubChem(http, settings)

            async def resolve(inchikey: str | None, name: str | None) -> int | None:
                if inchikey:
                    found = await pubchem.cid("inchikey", inchikey)
                    if found is None:  # PubChem did not answer: do not insist with the name
                        return None
                    if found is not _NOT_FOUND:
                        return found
                if name:
                    found = await pubchem.cid("name", name)
                    if found is not None and found is not _NOT_FOUND:
                        return found
                return None

            def lookup_key(match: dict[str, Any]) -> tuple[str | None, str | None]:
                inchikey = str(match.get("inchikey") or "").strip().upper()
                name = str(match.get("match_name") or "").strip()
                return (
                    inchikey if _INCHIKEY.match(inchikey) else None,
                    name if name and name.lower() not in {"unknown", "n/a"} else None,
                )

            keys = list(dict.fromkeys(lookup_key(m) for m in library_matches))
            keys = [k for k in keys if k != (None, None)]
            cids = dict(zip(keys, await asyncio.gather(*(resolve(*k) for k in keys))))
            props = await pubchem.properties([c for c in cids.values() if c])
            for match in library_matches:
                cid = cids.get(lookup_key(match))
                if cid and cid in props:
                    match["pubchem"] = _record(props[cid])
    except Exception as exc:  # never fail a run over PubChem
        logger.warning("PubChem enrichment failed: %s", exc)
    return library_matches


def _base_peak(spectrum: dict[str, Any]) -> float | None:
    points = [p for p in spectrum.get("spectrum_data") or [] if p.get("mz") is not None]
    if not points:
        return None
    return float(max(points, key=lambda p: p.get("relative_intensity") or p.get("intensity") or 0.0)["mz"])


def _on_hundredth_grid(mz: float) -> bool:
    return abs(mz * 100.0 - round(mz * 100.0)) < 0.005  # within 0.00005 Da of a 0.01 step


def high_resolution_check(
    spectra: list[dict[str, Any]], fine_mz_fraction: float | None = None
) -> dict[str, Any]:
    """Decide from the peak spectra whether m/z values are accurate enough for an exact-mass search.

    See HIGH_RES_RULE. ``fine_mz_fraction`` comes from the raw scans (gcms.read_scan_polarity); when
    it is missing the base-peak m/z values of the peak spectra are used instead.
    """
    base = [mz for mz in (_base_peak(s) for s in spectra) if mz is not None and mz > 0]
    off = sum(abs(mz - round(mz)) > OFF_INTEGER_DA for mz in base) / len(base) if base else 0.0
    if fine_mz_fraction is None:
        fine = sum(not _on_hundredth_grid(mz) for mz in base) / len(base) if base else 0.0
        fine_source = "peak spectra"
    else:
        fine, fine_source = float(fine_mz_fraction), "raw scans"
    high = len(base) >= MIN_SPECTRA and fine >= MIN_FINE_FRACTION and off >= MIN_OFF_INTEGER_FRACTION
    return {
        "high_resolution": high,
        "rule": HIGH_RES_RULE,
        "base_peaks_checked": len(base),
        "fine_mz_fraction": round(fine, 3),
        "fine_mz_source": fine_source,
        "off_integer_fraction": round(off, 3),
    }


def neutral_masses(ion_mz: float, polarity: str | None) -> list[tuple[str, float]]:
    """(assumption, neutral mass) for an ion. Unknown polarity is treated as positive (EI/CI)."""
    return [(label, ion_mz + shift) for label, shift in ION_ASSUMPTIONS[polarity or "positive"]]


def ppm_error(measured: float, theoretical: float) -> float:
    return (measured - theoretical) / theoretical * 1e6


def mass_window(neutral: float, ppm: float = MASS_PPM) -> tuple[float, float]:
    delta = neutral * ppm * 1e-6
    return neutral - delta, neutral + delta


def _usable_candidate(props: dict[str, Any]) -> bool:
    formula = str(props.get("MolecularFormula") or "")
    if not formula or "." in formula or "+" in formula or "-" in formula or _LABELLED.search(formula):
        return False
    if props.get("Charge") not in (None, 0):
        return False
    return props.get("CovalentUnitCount") in (None, 1)


async def mass_candidates(
    peaks: list[dict[str, Any]],
    polarity: str | None,
    settings: Settings,
    client: httpx.AsyncClient | None = None,
) -> list[dict[str, Any]]:
    """Exact-mass candidates for peak spectra (call it only for unmatched peaks of high-res runs).

    The largest peaks (by area %) come first, up to settings.pubchem_max_mass_peaks. For each peak
    and each ion assumption: one PubChem mass-range search (+/-5 ppm), whose first CIDs are kept in
    PubChem's own order (it lists the best-known compounds first), then filtered to single, neutral,
    unlabelled compounds. One entry per peak and assumption, also when nothing is found.
    """
    chosen = sorted(peaks, key=lambda s: s.get("area_percent") or 0.0, reverse=True)
    plan: list[dict[str, Any]] = []
    for spectrum in chosen[: max(0, settings.pubchem_max_mass_peaks)]:
        ion_mz = _base_peak(spectrum)
        if ion_mz is None:
            continue
        for assumption, neutral in neutral_masses(ion_mz, polarity):
            if neutral <= 0:
                continue
            plan.append(
                {
                    "peak_number": spectrum.get("peak_number"),
                    "rt_minutes": spectrum.get("rt_minutes"),
                    "ion_mz": round(ion_mz, 4),
                    "assumption": assumption,
                    "neutral_mass": round(neutral, 5),
                    "ppm": MASS_PPM,
                    "candidates": [],
                }
            )
    if not plan:
        return []
    try:
        async with _client_scope(client) as http:
            pubchem = _PubChem(http, settings)
            found = await asyncio.gather(
                *(pubchem.cids_by_mass(*mass_window(entry["neutral_mass"])) for entry in plan)
            )
            props = await pubchem.properties([c for cids in found if cids for c in cids])
            for entry, cids in zip(plan, found):
                if cids is None:
                    entry["error"] = "PubChem did not answer"
                    continue
                for cid in cids:
                    p = props.get(cid)
                    mass = _float(p.get("MonoisotopicMass")) if p else None
                    if not p or mass is None or not _usable_candidate(p):
                        continue
                    error = ppm_error(entry["neutral_mass"], mass)
                    if abs(error) > MASS_PPM + 0.05:  # PubChem's range is inclusive and rounded
                        continue
                    record = _record(p)
                    entry["candidates"].append(
                        {
                            "cid": cid,
                            # Some PubChem titles list synonyms separated by "; ": keep the first.
                            "name": (record["title"] or "").split("; ")[0].strip()
                            or record["iupac_name"]
                            or f"CID {cid}",
                            "formula": record["formula"],
                            "monoisotopic_mass": record["monoisotopic_mass"],
                            "ppm_error": round(error, 2),
                            "url": record["url"],
                        }
                    )
                    if len(entry["candidates"]) >= MAX_CANDIDATES:
                        break
    except Exception as exc:  # never fail a run over PubChem
        logger.warning("PubChem mass search failed: %s", exc)
    return plan


async def add_pubchem_results(
    results: dict[str, Any],
    mzml_path: Path,
    settings: Settings,
    client: httpx.AsyncClient | None = None,
) -> None:
    """gcms-identify: enrich library matches and add exact-mass candidates to ``results``."""
    results.setdefault("mass_candidates", [])
    try:
        async with _client_scope(client) as http:
            matches = results.get("library_matches") or []
            await enrich_matches(matches, settings, client=http)

            spectra = results.get("top_spectra_data") or []
            samples = results.get("samples") or [{}]
            group = (samples[0].get("scan_selection") or {}).get("used_group")
            scan = await asyncio.to_thread(read_scan_polarity, mzml_path, group)
            check = high_resolution_check(spectra, scan.get("fine_mz_fraction"))
            polarity = scan.get("polarity")
            matched = {m.get("peak_number") for m in matches}
            unmatched = [s for s in spectra if s.get("peak_number") not in matched]
            results["mass_search"] = {
                **check,
                "polarity": polarity or "positive",
                "polarity_source": "file" if polarity else "assumed (not stated in the file)",
                "assumptions": [label for label, _ in ION_ASSUMPTIONS[polarity or "positive"]],
                "ppm": MASS_PPM,
                "max_peaks": settings.pubchem_max_mass_peaks,
                "note": (
                    "Candidates have the right exact mass if the base-peak ion is the molecular ion. "
                    "They are not identifications."
                ),
            }
            if check["high_resolution"] and unmatched:
                results["mass_candidates"] = await mass_candidates(unmatched, polarity, settings, client=http)
    except Exception as exc:  # never fail a run over PubChem
        logger.warning("PubChem lookups failed: %s", exc)
