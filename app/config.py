"""Application configuration loaded from environment variables."""

from __future__ import annotations

import os
from dataclasses import dataclass

from dotenv import load_dotenv

load_dotenv()


@dataclass(frozen=True)
class Settings:
    port: int = 8000
    worker_secret: str = ""
    vercel_status_update_url: str = ""
    blob_read_write_token: str = ""
    vercel_blob_api_url: str = "https://vercel.com/api/blob"
    max_download_mb: int = 500
    mona_api_url: str = "https://mona.fiehnlab.ucdavis.edu/rest/similarity/search"
    mona_min_similarity: int = 500
    mona_max_peaks: int = 50
    mona_concurrency: int = 5
    mona_timeout_seconds: float = 10.0
    library_min_score: int = 700
    mona_online: bool = False
    default_noise_threshold_percent: float = 2.5
    pubchem_lookups: bool = True
    pubchem_timeout_seconds: float = 8.0
    pubchem_max_mass_peaks: int = 10
    pubchem_budget_seconds: float = 30.0
    on_vercel: bool = False


def get_settings() -> Settings:
    on_vercel = os.getenv("VERCEL") == "1"
    return Settings(
        port=int(os.getenv("PORT", "8000")),
        worker_secret=os.getenv("WORKER_SECRET", "").strip(),
        vercel_status_update_url=os.getenv("VERCEL_STATUS_UPDATE_URL", "").strip(),
        blob_read_write_token=os.getenv("BLOB_READ_WRITE_TOKEN", "").strip(),
        vercel_blob_api_url=os.getenv(
            "VERCEL_BLOB_API_URL", "https://vercel.com/api/blob"
        ).rstrip("/"),
        # Vercel functions have 500 MB of /tmp and limited memory: keep inputs smaller there.
        max_download_mb=int(os.getenv("MAX_DOWNLOAD_MB", "200" if on_vercel else "500")),
        mona_api_url=os.getenv(
            "MONA_API_URL", "https://mona.fiehnlab.ucdavis.edu/rest/similarity/search"
        ),
        mona_min_similarity=int(os.getenv("MONA_MIN_SIMILARITY", "500")),
        mona_max_peaks=int(os.getenv("MONA_MAX_PEAKS", "50")),
        mona_concurrency=int(os.getenv("MONA_CONCURRENCY", "5")),
        mona_timeout_seconds=float(os.getenv("MONA_TIMEOUT_SECONDS", "10.0")),
        library_min_score=int(os.getenv("LIBRARY_MIN_SCORE", "700")),
        mona_online=os.getenv("MONA_ONLINE", "").strip().lower() in ("1", "true", "yes"),
        default_noise_threshold_percent=float(
            os.getenv("DEFAULT_NOISE_THRESHOLD_PERCENT", "2.5")
        ),
        pubchem_lookups=os.getenv("PUBCHEM_LOOKUPS", "1").strip() != "0",
        pubchem_timeout_seconds=float(os.getenv("PUBCHEM_TIMEOUT_SECONDS", "8.0")),
        pubchem_max_mass_peaks=int(os.getenv("PUBCHEM_MAX_MASS_PEAKS", "10")),
        pubchem_budget_seconds=float(os.getenv("PUBCHEM_BUDGET_SECONDS", "30.0")),
        on_vercel=on_vercel,
    )
