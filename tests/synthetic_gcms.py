"""Write small synthetic full-scan GC-MS runs (.mzML) for tests and timing.

Each compound is a Gaussian elution profile times a fixed EI-like spectrum. Replicates of a
group share the compounds; `amount` scales a compound's abundance and `jitter` adds random
run-to-run variation, like real replicate injections.
"""

from __future__ import annotations

import base64
import zlib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

TOLUENE = {91: 100.0, 92: 62.0, 65: 8.0, 39: 5.0, 63: 5.0, 51: 4.0, 89: 4.0, 93: 4.0}


@dataclass
class Compound:
    rt_seconds: float
    width_seconds: float  # Gaussian sigma
    amount: float  # apex TIC
    spectrum: dict[int, float]


@dataclass
class RunDesign:
    compounds: list[Compound]
    run_seconds: float = 600.0
    scan_interval: float = 0.25
    noise_ions: int = 8
    noise_level: float = 30.0
    shift_seconds: float = 0.0
    extra: dict[str, float] = field(default_factory=dict)


def random_spectrum(rng: np.random.Generator, n_ions: int = 25, mz_range: tuple[int, int] = (40, 300)) -> dict[int, float]:
    mz = rng.choice(np.arange(*mz_range), size=n_ions, replace=False)
    rel = rng.gamma(0.8, 20.0, size=n_ions)
    rel = rel / rel.max() * 100.0
    return {int(m): float(r) for m, r in zip(mz, rel) if r >= 1.0}


def make_compounds(n: int, seed: int = 7, run_seconds: float = 600.0) -> list[Compound]:
    """n compounds spread over the run, well separated, with distinct spectra (the first is toluene)."""
    rng = np.random.default_rng(seed)
    rts = np.linspace(40.0, run_seconds - 40.0, n)
    out = []
    for i, rt in enumerate(rts):
        spec = TOLUENE if i == 0 else random_spectrum(rng)
        out.append(Compound(float(rt), float(rng.uniform(1.2, 2.5)), float(rng.uniform(2e4, 2e5)), spec))
    return out


_FLOAT_CV = {
    64: '<cvParam accession="MS:1000523" name="64-bit float"/>',
    32: '<cvParam accession="MS:1000521" name="32-bit float"/>',
}


def _encode(values: np.ndarray, precision: int = 64) -> str:
    dtype = "<f8" if precision == 64 else "<f4"
    return base64.b64encode(zlib.compress(np.asarray(values, dtype=dtype).tobytes(), 9)).decode("ascii")


def write_run(
    path: Path,
    design: RunDesign,
    *,
    scale: dict[int, float] | None = None,
    jitter: float = 0.0,
    seed: int = 0,
    overall: float = 1.0,
    precision: int = 64,
) -> Path:
    """Write one run. `scale` maps compound index -> abundance factor; `jitter` is the relative SD
    of random per-compound variation (replicate noise); `overall` scales every compound (e.g. a
    different injection volume). `precision=32` writes 32-bit arrays with whole-number
    intensities, for small example files."""
    rng = np.random.default_rng(seed)
    scale = scale or {}
    factors = np.array(
        [
            overall * scale.get(i, 1.0) * (max(0.05, 1.0 + rng.normal(0.0, jitter)) if jitter else 1.0)
            for i in range(len(design.compounds))
        ]
    )
    float_cv = _FLOAT_CV[precision]
    times = np.arange(0.0, design.run_seconds, design.scan_interval)
    parts = [
        '<?xml version="1.0" encoding="utf-8"?>\n<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">\n'
        f'<run id="synthetic"><spectrumList count="{times.size}">\n'
    ]
    mz_specs = [
        (np.array(sorted(c.spectrum), dtype=np.float64), np.array([c.spectrum[m] for m in sorted(c.spectrum)]) / 100.0)
        for c in design.compounds
    ]
    for k, t in enumerate(times):
        ions: dict[int, float] = {}
        for ci, c in enumerate(design.compounds):
            rt = c.rt_seconds + design.shift_seconds
            if abs(t - rt) > 6 * c.width_seconds:
                continue
            level = c.amount * factors[ci] * float(np.exp(-0.5 * ((t - rt) / c.width_seconds) ** 2))
            mzs, rel = mz_specs[ci]
            total = rel.sum()
            for m, r in zip(mzs, rel):
                ions[int(m)] = ions.get(int(m), 0.0) + level * r / total
        for m in rng.integers(35, 400, size=design.noise_ions):
            ions[int(m)] = ions.get(int(m), 0.0) + float(rng.uniform(0.2, 1.0) * design.noise_level)
        mz = np.array(sorted(ions), dtype=np.float64)
        it = np.array([ions[int(m)] for m in mz], dtype=np.float64)
        if precision == 32:
            it = np.maximum(np.round(it), 1.0)
        parts.append(
            f'<spectrum index="{k}" id="scan={k + 1}" defaultArrayLength="{mz.size}">'
            '<cvParam accession="MS:1000511" name="ms level" value="1"/>'
            f'<cvParam accession="MS:1000285" name="total ion current" value="{float(it.sum()):.4f}"/>'
            '<scanList count="1"><scan>'
            f'<cvParam accession="MS:1000016" name="scan start time" value="{t:.4f}" unitAccession="UO:0000010" unitName="second"/>'
            '</scan></scanList><binaryDataArrayList count="2">'
            f'<binaryDataArray>{float_cv}'
            '<cvParam accession="MS:1000574" name="zlib compression"/>'
            f'<cvParam accession="MS:1000514" name="m/z array"/><binary>{_encode(mz, precision)}</binary></binaryDataArray>'
            f'<binaryDataArray>{float_cv}'
            '<cvParam accession="MS:1000574" name="zlib compression"/>'
            f'<cvParam accession="MS:1000515" name="intensity array"/><binary>{_encode(it, precision)}</binary></binaryDataArray>'
            "</binaryDataArrayList></spectrum>\n"
        )
    parts.append("</spectrumList></run>\n</mzML>\n")
    path.write_text("".join(parts), encoding="utf-8")
    return path
