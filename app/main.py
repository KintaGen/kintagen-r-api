"""FastAPI worker replacing Node.js + R in kintagen-r-api with Invoka's Python scripts."""

from __future__ import annotations

import asyncio
import hmac
import logging
import tempfile
import uuid
from pathlib import Path
from typing import Annotated, Any

import httpx
from fastapi import (
    FastAPI,
    File,
    Form,
    Header,
    HTTPException,
    UploadFile,
)
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel

from app.config import Settings, get_settings
from app.doseresponse import analyze_dose_response_files
from app.doseresponse_stats import add_statistics
from app.gcms_stats import analyze_gcms_files_with_tis, compute_gcms_statistics, groups_for_samples
from app.library import identify_peaks, library_info, match_spectra
from app.pubchem import add_pubchem_results
from app.storage import (
    delete_from_blob,
    download_file,
    fetch_job_status,
    update_vercel_status,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("kintagen-python-api")

GCMS_ANALYSIS_TYPES = {"xcms", "gcms"}
DRC_ANALYSIS_TYPES = {"drc", "ld50", "doseresponse"}

app = FastAPI(
    title="KintaGen Analysis API (Python)",
    version="2.0.0",
    description="Pure-Python GC-MS and Dose-Response (LD50) worker powered by Invoka's analysis modules.",
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)


class ProcessJobRequest(BaseModel):
    jobId: str
    analysisType: str
    fileUrl: str
    originalFilename: str
    inputDataHash: str | None = None
    noiseThresholdPercent: float | None = None
    identify: bool = True
    # Optional group label per file, in file order (e.g. ["control", "control", "treated"]).
    # GC-MS: files with the same label are replicates of one group.
    # Dose-response: the name of each file's curve in the comparison.
    groups: list[str] | None = None


def clean_groups(groups: list[str] | None, file_count: int) -> list[str] | None:
    """Group labels, one per file, trimmed to 40 characters; None when absent or the wrong length."""
    if not groups or len(groups) != file_count:
        return None
    cleaned = [str(g).strip()[:40] for g in groups]
    return cleaned if all(cleaned) else None


def _safe_filename(name: str, fallback: str) -> str:
    cleaned = Path(name.strip()).name
    return cleaned or fallback


async def _run_gcms(
    paths: list[Path],
    display_names: list[str],
    noise_pct: float,
    identify: bool,
    settings: Settings,
    client: httpx.AsyncClient | None = None,
    groups: list[str] | None = None,
) -> dict[str, Any]:
    output, tis_arrays = await asyncio.to_thread(
        analyze_gcms_files_with_tis, paths, noise_pct, display_names
    )
    groups = clean_groups(groups, len(paths))
    if output.get("status") != "success":
        raise RuntimeError(output.get("error") or "GC-MS analysis failed.")

    results = output["results"]
    if identify:
        results["library_matches"] = await identify_peaks(
            results.get("top_spectra_data") or [], settings
        )
        results["spectral_library"] = library_info()
    else:
        results["library_matches"] = []

    await _add_multi_sample_statistics(results, tis_arrays, display_names, groups, identify, settings)

    if identify and settings.pubchem_lookups:
        await add_pubchem_results(results, paths[0], settings, client=client)

    return output


async def _add_multi_sample_statistics(
    results: dict[str, Any],
    tis_arrays: list[Any],
    display_names: list[str],
    groups: list[str] | None,
    identify: bool,
    settings: Settings,
) -> None:
    """results.multi_comparison and results.group_statistics (None for a single run). A failure
    here is reported as a warning: the peaks and the two-run comparison are still returned."""
    samples = results.get("samples") or []
    sample_groups = groups_for_samples(samples, display_names, groups)
    matcher = (lambda spectra: match_spectra(spectra, settings.library_min_score)) if identify else None
    try:
        stats = await asyncio.to_thread(
            compute_gcms_statistics,
            samples,
            tis_arrays,
            sample_groups,
            results.get("library_matches"),
            matcher,
        )
    except Exception as exc:  # never lose the analysis over the extra statistics
        logger.exception("Multi-sample statistics failed")
        stats = {"multi_comparison": None, "group_statistics": None}
        results.setdefault("warnings", []).append(f"Multi-sample statistics failed: {exc}")
    results["multi_comparison"] = stats["multi_comparison"]
    results["group_statistics"] = stats["group_statistics"]


async def _run_doseresponse(
    paths: list[Path], display_names: list[str], labels: list[str] | None = None
) -> dict[str, Any]:
    """Fit every file, then add LD10/50/90 per file and, for 2+ files, the curve comparison.

    `labels` (one per file, e.g. the job's `groups`) name the samples in the comparison;
    without them each sample is named after its file.
    """
    def run() -> dict[str, Any]:
        result = analyze_dose_response_files(paths, display_names)
        return add_statistics(result, clean_groups(labels, len(paths)))

    output = await asyncio.to_thread(run)
    if output.get("status") != "success":
        raise RuntimeError(output.get("error") or "Dose-response analysis failed.")

    # Add top-level convenience fields from primary sample while keeping full Invoka structure
    results = output.get("results") or {}
    samples = results.get("samples") or []
    if samples:
        primary = samples[0]
        estimate = primary.get("estimate") or {}
        best_model = (primary.get("models") or {}).get(primary.get("best_model")) or {}
        results["ld50_estimate"] = estimate.get("dose")
        results["confidence_interval_lower"] = estimate.get("lower")
        results["confidence_interval_upper"] = estimate.get("upper")
        results["best_model"] = primary.get("best_model")
        results["slope"] = best_model.get("slope")
        results["unit"] = primary.get("unit")
    return output


FINISHED_STATUSES = {"completed", "failed"}


async def _process_worker_job(payload: ProcessJobRequest, settings: Settings) -> str:
    """Run one job, report it to the app and return its final status."""
    job_id = payload.jobId
    analysis_type = payload.analysisType.strip().lower()
    file_urls = [u.strip() for u in payload.fileUrl.split(",") if u.strip()]
    raw_names = [n.strip() for n in payload.originalFilename.split(",")]
    downloaded_paths: list[Path] = []
    display_names: list[str] = []

    async with httpx.AsyncClient() as client:
        previous = await fetch_job_status(client, job_id, settings)
        if previous in FINISHED_STATUSES:
            logger.info("[%s] Job already %s; skipping repeated delivery.", job_id, previous)
            return previous

        status = "failed"
        try:
            if analysis_type not in GCMS_ANALYSIS_TYPES | DRC_ANALYSIS_TYPES:
                raise ValueError(
                    f"Unsupported analysisType '{payload.analysisType}'. "
                    "Supported types are 'xcms' ('gcms') and 'drc' ('ld50')."
                )
            if not file_urls:
                raise ValueError("fileUrl must contain at least one URL.")

            tmp_dir = Path(tempfile.gettempdir())
            default_ext = ".mzML" if analysis_type in GCMS_ANALYSIS_TYPES else ".csv"
            max_bytes = settings.max_download_mb * 1024 * 1024

            for i, url in enumerate(file_urls):
                orig_name = _safe_filename(
                    raw_names[i] if i < len(raw_names) else "", f"file_{i}{default_ext}"
                )
                local_path = tmp_dir / f"{uuid.uuid4()}_{orig_name}"
                logger.info(
                    "[%s] Downloading file %d/%d: %s",
                    job_id,
                    i + 1,
                    len(file_urls),
                    orig_name,
                )
                await download_file(client, url, local_path, max_bytes=max_bytes)
                downloaded_paths.append(local_path)
                display_names.append(orig_name)

            if analysis_type in GCMS_ANALYSIS_TYPES:
                noise_pct = (
                    payload.noiseThresholdPercent
                    if payload.noiseThresholdPercent is not None
                    else settings.default_noise_threshold_percent
                )
                logger.info(
                    "[%s] Running Python GC-MS analysis on %d file(s)...",
                    job_id,
                    len(downloaded_paths),
                )
                output = await _run_gcms(
                    downloaded_paths,
                    display_names,
                    noise_pct,
                    payload.identify,
                    settings,
                    client=client,
                    groups=payload.groups,
                )
            else:
                logger.info(
                    "[%s] Running Python Dose-Response (LD50) analysis on %d file(s)...",
                    job_id,
                    len(downloaded_paths),
                )
                output = await _run_doseresponse(
                    downloaded_paths, display_names, labels=payload.groups
                )

            logger.info("[%s] Analysis completed successfully.", job_id)
            await update_vercel_status(
                client, job_id, "completed", settings, result=output
            )
            status = "completed"
        except Exception as exc:
            logger.error("[%s] JOB FAILED: %s", job_id, exc)
            await update_vercel_status(
                client, job_id, "failed", settings, error=str(exc)
            )
        finally:
            for path in downloaded_paths:
                try:
                    if path.exists():
                        path.unlink()
                except OSError as exc:
                    logger.warning("[%s] Failed to remove %s: %s", job_id, path, exc)
            logger.info("[%s] Cleaned up local temp files.", job_id)
            await delete_from_blob(client, payload.fileUrl, settings)
    return status


@app.on_event("startup")
async def _warn_on_missing_config() -> None:
    settings = get_settings()
    if not settings.worker_secret:
        logger.warning(
            "WORKER_SECRET is not set: every /process-job call will be rejected with 401. "
            "Start the worker with the .env file (e.g. `docker compose up`)."
        )
    if not settings.vercel_status_update_url:
        logger.warning(
            "VERCEL_STATUS_UPDATE_URL is not set: finished jobs will never be reported "
            "back to the app."
        )
    else:
        logger.info("Job results will be posted to %s", settings.vercel_status_update_url)


@app.get("/healthcheck")
async def healthcheck() -> dict[str, str]:
    return {"status": "OK"}


@app.post("/process-job")
async def process_job(
    payload: ProcessJobRequest,
    x_worker_secret: Annotated[str | None, Header(alias="x-worker-secret")] = None,
) -> dict[str, str]:
    """Run a job sent by QStash and answer when it has finished.

    The analysis runs inside the request, not in a background task: on Vercel a function
    stops once it has answered. QStash waits for the reply (its timeout is set by
    /api/jobs/create). The result itself goes to VERCEL_STATUS_UPDATE_URL; a failed
    analysis is reported there too and still answers 200, so QStash does not retry it.
    """
    settings = get_settings()
    if not settings.worker_secret or not hmac.compare_digest(
        x_worker_secret or "", settings.worker_secret
    ):
        logger.warning(
            "[%s] Rejected job: %s",
            payload.jobId,
            "WORKER_SECRET is not configured on the worker"
            if not settings.worker_secret
            else "X-Worker-Secret header does not match WORKER_SECRET",
        )
        raise HTTPException(status_code=401, detail="Unauthorized")

    logger.info("[%s] Received job. Type: %s", payload.jobId, payload.analysisType)
    status = await _process_worker_job(payload, settings)
    return {"jobId": payload.jobId, "status": status}


@app.post("/analyze/gcms")
async def analyze_gcms_direct(
    files: Annotated[list[UploadFile], File(...)],
    noise_threshold_percent: Annotated[float, Form()] = 2.5,
    identify: Annotated[bool, Form()] = True,
    groups: Annotated[str | None, Form()] = None,
) -> dict[str, Any]:
    """Direct synchronous GC-MS endpoint for local testing."""
    if not files:
        raise HTTPException(status_code=400, detail="At least one .mzML file is required.")

    settings = get_settings()
    temp_paths: list[Path] = []
    display_names: list[str] = []
    try:
        tmp_dir = Path(tempfile.gettempdir())
        for i, upload in enumerate(files):
            orig_name = _safe_filename(upload.filename or "", f"file_{i}.mzML")
            local_path = tmp_dir / f"{uuid.uuid4()}_{orig_name}"
            with open(local_path, "wb") as fh:
                while chunk := await upload.read(65536):
                    fh.write(chunk)
            temp_paths.append(local_path)
            display_names.append(orig_name)

        return await _run_gcms(
            temp_paths,
            display_names,
            noise_threshold_percent,
            identify,
            settings,
            groups=groups.split(",") if groups else None,
        )
    except RuntimeError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        for path in temp_paths:
            path.unlink(missing_ok=True)


@app.post("/analyze/ld50")
async def analyze_ld50_direct(
    files: Annotated[list[UploadFile], File(...)],
    labels: Annotated[str | None, Form()] = None,
) -> dict[str, Any]:
    """Direct synchronous LD50 / dose-response endpoint for local testing."""
    if not files:
        raise HTTPException(status_code=400, detail="At least one CSV/TSV/XLSX file is required.")

    temp_paths: list[Path] = []
    display_names: list[str] = []
    try:
        tmp_dir = Path(tempfile.gettempdir())
        for i, upload in enumerate(files):
            orig_name = _safe_filename(upload.filename or "", f"file_{i}.csv")
            local_path = tmp_dir / f"{uuid.uuid4()}_{orig_name}"
            with open(local_path, "wb") as fh:
                while chunk := await upload.read(65536):
                    fh.write(chunk)
            temp_paths.append(local_path)
            display_names.append(orig_name)

        return await _run_doseresponse(
            temp_paths, display_names, labels=labels.split(",") if labels else None
        )
    except RuntimeError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        for path in temp_paths:
            path.unlink(missing_ok=True)
