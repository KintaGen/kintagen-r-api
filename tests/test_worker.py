"""Tests for KintaGen pure-Python worker powered by Invoka analysis modules."""

from __future__ import annotations

import os
from pathlib import Path
from unittest.mock import AsyncMock, patch

from fastapi.testclient import TestClient

from app.library import match_spectra
from app.main import app

client = TestClient(app)
SYNTHETIC_MZML = Path("/home/henrique/projects/kintagen/invoka/api/app/fixtures/invoka-synthetic.mzML.gz")


def test_healthcheck() -> None:
    res = client.get("/healthcheck")
    assert res.status_code == 200
    assert res.json() == {"status": "OK"}


def test_process_job_requires_secret() -> None:
    with patch.dict(os.environ, {"WORKER_SECRET": "top-secret"}):
        res = client.post(
            "/process-job",
            json={
                "jobId": "job_1",
                "analysisType": "xcms",
                "fileUrl": "https://example.com/a.mzML",
                "originalFilename": "a.mzML",
            },
            headers={"x-worker-secret": "wrong"},
        )
    assert res.status_code == 401


def test_analyze_ld50_direct() -> None:
    csv_bytes = (
        b"dose,response,total\n"
        b"0.1,1,50\n"
        b"0.5,5,50\n"
        b"1,10,50\n"
        b"5,25,50\n"
        b"10,40,50\n"
        b"20,48,50\n"
    )
    res = client.post(
        "/analyze/ld50",
        files=[("files", ("bioassay.csv", csv_bytes, "text/csv"))],
    )
    assert res.status_code == 200
    body = res.json()
    assert body["status"] == "success"
    results = body["results"]
    assert len(results["samples"]) == 1
    assert results["ld50_estimate"] is not None
    assert 3.0 < results["ld50_estimate"] < 6.0
    assert results["samples"][0]["best_model"] in ("probit", "logit")
    assert len(results["samples"][0]["curve"]["dose"]) == 120


def test_analyze_gcms_direct_with_local_library() -> None:
    assert SYNTHETIC_MZML.exists(), f"Missing fixture: {SYNTHETIC_MZML}"
    with patch.dict(os.environ, {"PUBCHEM_LOOKUPS": "0"}):
        res = client.post(
            "/analyze/gcms",
            files=[("files", ("invoka-synthetic.mzML.gz", SYNTHETIC_MZML.read_bytes(), "application/gzip"))],
            data={"noise_threshold_percent": "2.5", "identify": "true"},
        )
    assert res.status_code == 200
    body = res.json()
    assert body["status"] == "success"
    results = body["results"]
    assert len(results["quantitative_report"]) > 0
    assert len(results["top_spectra_data"]) > 0
    assert results["spectral_library"]["available"] is True
    assert isinstance(results["library_matches"], list)


def test_local_library_identifies_toluene() -> None:
    toluene = [(91, 100), (92, 62), (65, 8), (39, 5), (63, 5), (51, 4), (89, 4), (93, 4)]
    matches = match_spectra(
        [{"peak_number": 1, "spectrum_data": [{"mz": float(m), "relative_intensity": float(i)} for m, i in toluene]}]
    )
    assert len(matches) == 1
    assert matches[0]["match_name"].lower() == "toluene"
    assert matches[0]["formula"] == "C7H8"


def test_process_job_rejects_removed_nmr_type() -> None:
    with patch.dict(
        os.environ,
        {
            "WORKER_SECRET": "top-secret",
            "VERCEL_STATUS_UPDATE_URL": "https://example.com/api/jobs/update",
            "BLOB_READ_WRITE_TOKEN": "",
        },
    ):
        with patch("app.main.update_vercel_status", new_callable=AsyncMock) as mock_update, patch(
            "app.main.fetch_job_status", new_callable=AsyncMock, return_value="queued"
        ):
            res = client.post(
                "/process-job",
                json={
                    "jobId": "job_nmr_1",
                    "analysisType": "nmr",
                    "fileUrl": "https://example.com/varian.zip",
                    "originalFilename": "varian.zip",
                },
                headers={"x-worker-secret": "top-secret"},
            )
            assert res.status_code == 200
            assert res.json() == {"jobId": "job_nmr_1", "status": "failed"}
            mock_update.assert_awaited_once()
            _, job_id, status, _settings = mock_update.call_args.args
            assert job_id == "job_nmr_1"
            assert status == "failed"
            assert "nmr" in mock_update.call_args.kwargs["error"].lower()


def test_process_job_skips_finished_job() -> None:
    """A repeated QStash delivery of a finished job must not run the analysis again."""
    with patch.dict(
        os.environ,
        {
            "WORKER_SECRET": "top-secret",
            "VERCEL_STATUS_UPDATE_URL": "https://example.com/api/jobs/update",
            "BLOB_READ_WRITE_TOKEN": "",
        },
    ):
        with patch("app.main.update_vercel_status", new_callable=AsyncMock) as mock_update, patch(
            "app.main.fetch_job_status", new_callable=AsyncMock, return_value="completed"
        ), patch("app.main.download_file", new_callable=AsyncMock) as mock_download:
            res = client.post(
                "/process-job",
                json={
                    "jobId": "job_done_1",
                    "analysisType": "xcms",
                    "fileUrl": "https://example.com/a.mzML",
                    "originalFilename": "a.mzML",
                },
                headers={"x-worker-secret": "top-secret"},
            )
    assert res.status_code == 200
    assert res.json()["status"] == "completed"
    mock_download.assert_not_awaited()
    mock_update.assert_not_awaited()


def test_status_callback_sends_worker_secret_and_status_url() -> None:
    import asyncio

    import httpx

    from app.config import get_settings
    from app.storage import job_status_url, update_vercel_status

    seen: dict[str, httpx.Request] = {}

    def handler(request: httpx.Request) -> httpx.Response:
        seen["req"] = request
        return httpx.Response(200, json={"ok": True})

    with patch.dict(
        os.environ,
        {"WORKER_SECRET": "top-secret", "VERCEL_STATUS_UPDATE_URL": "https://app.test/api/jobs/update"},
    ):
        settings = get_settings()

        async def run() -> None:
            async with httpx.AsyncClient(transport=httpx.MockTransport(handler)) as http:
                await update_vercel_status(http, "job_1", "completed", settings, result={"a": 1})

        asyncio.run(run())
        assert seen["req"].headers["x-worker-secret"] == "top-secret"
        assert job_status_url(settings, "job_1") == "https://app.test/api/jobs/status/job_1"
