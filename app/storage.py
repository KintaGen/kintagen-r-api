"""File download, Vercel Blob cleanup, and Vercel status callback helpers."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any
from urllib.parse import quote

import httpx

from app.config import Settings

logger = logging.getLogger(__name__)


async def download_file(
    client: httpx.AsyncClient,
    file_url: str,
    output_path: Path,
    max_bytes: int | None = None,
) -> None:
    """Stream a remote file to local disk with optional size limit."""
    written = 0
    async with client.stream("GET", file_url, follow_redirects=True, timeout=120.0) as resp:
        if not resp.is_success:
            raise RuntimeError(
                f"Failed to download file from {file_url}: {resp.status_code} {resp.reason_phrase}"
            )
        with open(output_path, "wb") as fh:
            async for chunk in resp.aiter_bytes(chunk_size=65536):
                written += len(chunk)
                if max_bytes is not None and written > max_bytes:
                    raise RuntimeError(
                        f"Downloaded file exceeds limit of {max_bytes // (1024 * 1024)} MB."
                    )
                fh.write(chunk)


async def delete_from_blob(
    client: httpx.AsyncClient, file_urls: str | list[str], settings: Settings
) -> None:
    """Delete temporary input files from Vercel Blob storage."""
    if not settings.blob_read_write_token:
        logger.warning("BLOB_READ_WRITE_TOKEN is not set; skipping Blob cleanup.")
        return

    raw_urls = file_urls if isinstance(file_urls, list) else file_urls.split(",")
    urls = [u.strip() for u in raw_urls if u and u.strip()]
    if not urls:
        return

    try:
        resp = await client.post(
            f"{settings.vercel_blob_api_url}/delete",
            json={"urls": urls},
            headers={
                "Authorization": f"Bearer {settings.blob_read_write_token}",
                "x-api-version": "11",
                "Content-Type": "application/json",
            },
            timeout=30.0,
        )
        if not resp.is_success:
            logger.error(
                "Failed to delete Blob URLs (%s): %s", resp.status_code, resp.text
            )
        else:
            logger.info("Deleted %d file(s) from Vercel Blob.", len(urls))
    except Exception as exc:
        logger.error("Error deleting from Vercel Blob: %s", exc)


async def update_vercel_status(
    client: httpx.AsyncClient,
    job_id: str,
    status: str,
    settings: Settings,
    result: dict[str, Any] | None = None,
    error: str | None = None,
) -> None:
    """Notify the Vercel status endpoint that a job completed or failed."""
    if not settings.vercel_status_update_url:
        logger.warning(
            "[%s] VERCEL_STATUS_UPDATE_URL not set; skipping status callback (%s).",
            job_id,
            status,
        )
        return

    payload: dict[str, Any] = {"jobId": job_id, "status": status}
    if result is not None:
        payload["result"] = result
    if error is not None:
        payload["error"] = error

    logger.info("[%s] Updating Vercel status to: %s", job_id, status)
    headers = {"Content-Type": "application/json"}
    if settings.worker_secret:
        # /api/jobs/update only accepts results from the worker (see kintagen-vite-app).
        headers["X-Worker-Secret"] = settings.worker_secret
    try:
        resp = await client.post(
            settings.vercel_status_update_url,
            json=payload,
            headers=headers,
            timeout=30.0,
        )
        if not resp.is_success:
            logger.error(
                "[%s] Vercel status update failed with status: %s",
                job_id,
                resp.status_code,
            )
    except Exception as exc:
        logger.error(
            "[%s] CRITICAL: Failed to update Vercel status: %s", job_id, exc
        )


def job_status_url(settings: Settings, job_id: str) -> str | None:
    """The app's GET /api/jobs/status/<id> URL, next to VERCEL_STATUS_UPDATE_URL."""
    update_url = settings.vercel_status_update_url.rstrip("/")
    if not update_url.endswith("/update"):
        return None
    return f"{update_url[: -len('/update')]}/status/{quote(job_id, safe='')}"


async def fetch_job_status(
    client: httpx.AsyncClient, job_id: str, settings: Settings
) -> str | None:
    """The job's current status in the app, or None when it cannot be read.

    QStash retries a delivery when the worker's reply is lost or late. The worker uses
    this to skip a job that already finished instead of running it twice.
    """
    url = job_status_url(settings, job_id)
    if not url:
        return None
    try:
        resp = await client.get(url, timeout=10.0)
        if not resp.is_success:
            return None
        status = resp.json().get("status")
        return status if isinstance(status, str) else None
    except Exception as exc:  # never block a job on this check
        logger.warning("[%s] Could not read job status: %s", job_id, exc)
        return None
