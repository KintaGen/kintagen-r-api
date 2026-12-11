# KintaGen analysis worker (Python)

FastAPI worker that runs KintaGen's analyses: **GC-MS** (`.mzML` / `.mzML.gz`: peak detection, integration, identification with a local EI library and PubChem, comparison of 2+ samples) and **LD50 / dose-response** (CSV, TSV, XLSX). The analysis modules are shared with Invoka. It replaces the former Node.js + R worker.

The app ([kintagen-vite-app](../kintagen-vite-app)) uploads inputs to Vercel Blob and calls `/api/jobs/create`, which queues the job in **QStash**. QStash calls this worker's `POST /process-job`. The worker runs the analysis, posts the result to the app's `/api/jobs/update`, deletes the uploaded inputs from Blob, then answers QStash.

## Routes

| Route | Use |
| --- | --- |
| `GET /healthcheck` | `{"status":"OK"}` |
| `POST /process-job` | Called by QStash. Requires `X-Worker-Secret`. Answers when the job has finished |
| `POST /analyze/gcms`, `POST /analyze/ld50` | Direct upload, for local testing |

`/process-job` runs the job inside the request, because a Vercel function stops once it answers. The app sets QStash's timeout (`WORKER_TIMEOUT_SECONDS`, default 300 s) and 2 retries. Before running, the worker reads `/api/jobs/status/<id>` and skips a job that already finished, so a retry never runs an analysis twice. A failed analysis is reported to the app and still answers 200, so QStash does not retry it.

## GC-MS: are the samples different?

With 2 to 10 runs, `app/gcms_stats.py` adds two result keys (`app/gcms.py` and `app/comparison.py` stay identical to Invoka's; `results.comparison` still compares the first two runs):

- `multi_comparison`: similarity of every pair of runs (TIC Pearson r, Total Ion Spectrum cosine, shared peaks, matched-peak spectral cosine, peak-profile similarity), average-linkage clustering, a PCA of the runs, and a feature table: the peaks of all runs aligned by retention time (±0.1 min after the alignment shift) and spectrum, with each run's area %.
- `group_statistics`: when the job has `groups` (one label per file; the same label = replicates), PERMANOVA on Bray-Curtis distances (exact over every regrouping when there are at most 10,000, else 999 seeded permutations), per-peak Welch t-test (2 groups) or one-way ANOVA (3+) on log2 area % with Benjamini-Hochberg FDR, and a plain-language verdict. It also reports the smallest p the design can reach: 2 vs 2 runs can never give p < 0.05. Without groups it says so and gives no p-values.

## Deploy on Vercel

The worker is its own Vercel project (FastAPI, detected from `app/main.py`; dependencies come from `pyproject.toml`).

1. From this folder: `vercel link` (create a new project, e.g. `kintagen-analysis`), then `vercel deploy --prod`.
2. Set its environment variables (Production and Preview):
   - `WORKER_SECRET`: the same value as the app's `WORKER_SECRET`.
   - `VERCEL_STATUS_UPDATE_URL`: `https://<app domain>/api/jobs/update`.
   - `BLOB_READ_WRITE_TOKEN`: the app's Blob store token, so inputs are deleted after each job.
   - Optional: `PUBCHEM_LOOKUPS`, `LIBRARY_MIN_SCORE`, `MONA_ONLINE`, `DEFAULT_NOISE_THRESHOLD_PERCENT`, `MAX_DOWNLOAD_MB` (see `.env.example`).
3. In the app's project set `NODE_WORKER_URL=https://<worker domain>` and redeploy the app.
4. Check `https://<worker domain>/healthcheck`, then run one GC-MS analysis from the app.

Limits on Vercel: one job must finish within the function's time limit (300 s by default with Fluid compute; Pro plans can raise `maxDuration`, then raise `WORKER_TIMEOUT_SECONDS` in the app to match). Inputs are limited to `MAX_DOWNLOAD_MB` (default 200 on Vercel).

## Run locally

```bash
pip install -e '.[dev]'
cp .env.example .env   # set WORKER_SECRET and VERCEL_STATUS_UPDATE_URL
uvicorn app.main:app --port 8000
python -m pytest
```

Or `docker compose up --build` (see `docker-compose.yml`). Locally, QStash's dev server must reach the worker: set the app's `NODE_WORKER_URL=http://localhost:8000`.
