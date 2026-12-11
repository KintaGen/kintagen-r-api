"""Write the GC-MS example runs that the app offers as "Or load an example" on the GC-MS page.

Eight small synthetic full-scan EI runs of a leaf-volatile extract: 4 control and 4 treated
replicates. Nine compounds elute over 7 minutes; each one's mass spectrum is taken from the
local EI library (app/spectral_library), so library identification names them. Replicates
differ by random per-compound variation (about 7%), a different injection amount (about 10%)
and a small retention-time shift (up to 1.2 s), like real replicate injections.

Three compounds change in the treated group, the rest do not:

- methyl salicylate: 4x higher
- indole: 5x higher
- hexanal: about 3x lower

With 4 runs per group the PERMANOVA can reach p = 1/35 = 0.029, so the expected verdict is
"the groups differ", with these three peaks significant after FDR control.

Regenerate (from the worker folder, with its Python environment):

    python scripts/make_gcms_examples.py ../kintagen-vite-app/public/examples/gcms

The output is deterministic (fixed seeds, gzip without a timestamp). It also writes
manifest.json (file, label, group) for the app; keep it in step with EXAMPLE_FILES in
kintagen-vite-app/src/components/analysis/xcms/gcmsExamples.ts.
"""

from __future__ import annotations

import gzip
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from app.library import load_library  # noqa: E402
from tests.synthetic_gcms import Compound, RunDesign, write_run  # noqa: E402

RUN_SECONDS = 420.0
SCAN_INTERVAL = 0.5
TOP_IONS = 20  # the library spectrum's largest ions

# name (as in the library), retention time (s), peak sigma (s), apex TIC in the control group
COMPOUNDS: list[tuple[str, float, float, float]] = [
    ("Hexanal", 62.0, 1.6, 1.15e5),
    ("Benzaldehyde", 104.0, 1.7, 4.0e4),
    ("Limonene", 128.0, 1.8, 1.8e5),
    ("Linalool", 166.0, 1.8, 1.2e5),
    ("Nonanal", 190.0, 1.9, 5.0e4),
    ("Methyl salicylate", 232.0, 1.9, 1.5e4),
    ("Indole", 282.0, 2.0, 1.0e4),
    ("Eugenol", 318.0, 2.0, 7.0e4),
    ("Coumarin", 366.0, 2.2, 4.5e4),
]
TREATED_SCALE = {"Methyl salicylate": 4.0, "Indole": 5.0, "Hexanal": 0.33}
JITTER = 0.07
GROUPS = [("Control", "control"), ("Treated", "treated")]
REPLICATES = 4


def library_spectrum(name: str) -> dict[int, float]:
    """The largest ions of the first library record with this exact name (case ignored)."""
    lib = load_library()
    if lib is None:
        raise SystemExit("The spectral library could not be loaded.")
    for i, record in enumerate(lib.names):
        if record.lower() == name.lower():
            points = sorted(lib.spectrum(i), key=lambda p: -p["intensity"])[:TOP_IONS]
            return {int(round(p["mz"])): float(p["intensity"]) for p in points}
    raise SystemExit(f"{name} is not in the library.")


def compounds() -> list[Compound]:
    rng = np.random.default_rng(11)
    out = []
    for name, rt, sigma, amount in COMPOUNDS:
        # A slightly different spectrum than the library's, as from another instrument.
        spectrum = {mz: max(0.5, rel * float(rng.uniform(0.9, 1.1))) for mz, rel in library_spectrum(name).items()}
        out.append(Compound(rt, sigma, amount, spectrum))
    return out


def main(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    base = compounds()
    treated = {i: TREATED_SCALE[name] for i, (name, *_rest) in enumerate(COMPOUNDS) if name in TREATED_SCALE}
    rng = np.random.default_rng(2024)
    manifest = []
    with tempfile.TemporaryDirectory() as tmp:
        for g, (label, stem) in enumerate(GROUPS):
            for r in range(REPLICATES):
                design = RunDesign(
                    base,
                    run_seconds=RUN_SECONDS,
                    scan_interval=SCAN_INTERVAL,
                    noise_ions=4,
                    noise_level=40.0,
                    shift_seconds=float(rng.uniform(-1.2, 1.2)),
                )
                raw = write_run(
                    Path(tmp) / f"{stem}_{r + 1}.mzML",
                    design,
                    scale=treated if g == 1 else None,
                    jitter=JITTER,
                    seed=100 * (g + 1) + r,
                    overall=float(rng.uniform(0.9, 1.1)),
                    precision=32,
                )
                name = f"{stem}_{r + 1}.mzML.gz"
                with gzip.GzipFile(out_dir / name, "wb", compresslevel=9, mtime=0) as fh:
                    fh.write(raw.read_bytes())
                manifest.append({"file": name, "label": f"{label} {r + 1}", "group": label})
                print(f"{name}: {(out_dir / name).stat().st_size / 1024:.0f} KB")
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python scripts/make_gcms_examples.py OUTPUT_DIR")
    main(Path(sys.argv[1]))
