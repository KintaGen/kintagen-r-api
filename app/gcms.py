"""Pure-Python GC-MS mzML reader, chromatogram processor, and peak integrator.

Produces the same JSON schema as the earlier R/xcms pipeline without
requiring R, Bioconductor, or C++ mass-spec libraries.
"""

from __future__ import annotations

import base64
import gzip
import logging
import re
import xml.etree.ElementTree as ET
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Any, BinaryIO

import numpy as np

from app.comparison import compute_sample_comparison

logger = logging.getLogger(__name__)

# HUPO PSI-MS CV accessions used in mzML binaryDataArray and scan elements
_CV_SCAN_START_TIME = "MS:1000016"
_CV_TOTAL_ION_CURRENT = "MS:1000285"
_CV_MZ_ARRAY = "MS:1000514"
_CV_INTENSITY_ARRAY = "MS:1000515"
_CV_MS_LEVEL = "MS:1000511"
_CV_FILTER_STRING = "MS:1000512"
_CV_PRESET_SCAN_CONFIGURATION = "MS:1000616"
_CV_SELECTED_ION_MZ = "MS:1000744"
_CV_32_INT = "MS:1000519"
_CV_32_FLOAT = "MS:1000521"
_CV_64_INT = "MS:1000522"
_CV_64_FLOAT = "MS:1000523"
_CV_ZLIB = "MS:1000574"
_CV_NO_COMPRESSION = "MS:1000576"
_CV_NUMPRESS_ACCESSIONS = {
    "MS:1002312",
    "MS:1002313",
    "MS:1002314",
    "MS:1002746",
    "MS:1002747",
    "MS:1002748",
}

# Unit Ontology accessions for retention time
_UO_SECOND = "UO:0000010"
_UO_MILLISECOND = "UO:0000028"
_UO_MINUTE = "UO:0000031"

_DTYPE_MAP: dict[str, np.dtype[Any]] = {
    _CV_32_FLOAT: np.dtype("<f4"),
    _CV_64_FLOAT: np.dtype("<f8"),
    _CV_32_INT: np.dtype("<i4"),
    _CV_64_INT: np.dtype("<i8"),
}


@dataclass
class Peak:
    peak_number: int
    rt_apex: float
    rt_start: float
    rt_end: float
    peak_height: float
    peak_area: float
    # Height and area are measured above the fitted baseline. The fields below describe the
    # integration the way GC-MS software reports it.
    apex_index: int = 0
    start_index: int = 0
    end_index: int = 0
    peak_type: str = "BB"  # B = ends on the baseline, V = ends in a valley shared with a neighbour
    width_half_height: float = 0.0  # seconds
    signal_to_noise: float = 0.0
    baseline_start: float = 0.0  # baseline level (TIC units) at the integration start
    baseline_end: float = 0.0


@dataclass
class ScanTrace:
    """The chromatogram of one scan function of a run, plus what was left out."""

    rt: np.ndarray  # seconds, sorted
    tic: np.ndarray
    tis: np.ndarray  # 1-Da total ion spectrum of the used scans (empty unless requested)
    scan_index: np.ndarray  # 0-based position of each used scan in the file
    used_group: str
    groups: list[dict[str, Any]]
    file_scans: int


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _open_mzml(file_path: Path) -> BinaryIO:
    with open(file_path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b" or file_path.suffix.lower() == ".gz":
        return gzip.open(file_path, "rb")
    return open(file_path, "rb")


def _decode_binary_array(elem: ET.Element) -> tuple[str | None, np.ndarray]:
    """Decode a <binaryDataArray> element into ('mz'|'intensity'|None, float64 ndarray)."""
    array_kind: str | None = None
    dtype: np.dtype[Any] = np.dtype("<f8")
    compressed = False
    binary_text = ""

    for child in elem:
        name = _local_name(child.tag)
        if name == "cvParam":
            acc = child.attrib.get("accession", "")
            if acc == _CV_MZ_ARRAY:
                array_kind = "mz"
            elif acc == _CV_INTENSITY_ARRAY:
                array_kind = "intensity"
            elif acc in _DTYPE_MAP:
                dtype = _DTYPE_MAP[acc]
            elif acc == _CV_ZLIB:
                compressed = True
            elif acc == _CV_NO_COMPRESSION:
                compressed = False
            elif acc in _CV_NUMPRESS_ACCESSIONS:
                raise ValueError(
                    f"Unsupported MS-Numpress compression ({acc}). "
                    "Convert mzML using standard zlib or uncompressed encoding."
                )
        elif name == "binary" and child.text:
            binary_text = child.text.strip()

    if not binary_text:
        return array_kind, np.empty(0, dtype=np.float64)

    raw_bytes = base64.b64decode(binary_text)
    if compressed:
        raw_bytes = zlib.decompress(raw_bytes)

    arr = np.frombuffer(raw_bytes, dtype=dtype).astype(np.float64, copy=False)
    return array_kind, arr


def _extract_scan_header(spectrum_elem: ET.Element) -> tuple[float, float | None, str, bool]:
    """Retention time (s), header TIC, scan group and whether the scan has a precursor.

    The group tells interleaved acquisitions apart: Waters functions ("function=2" in the id),
    Thermo filter strings, preset scan configurations, else the MS level.
    """
    rt_seconds: float | None = None
    tic_value: float | None = None
    ms_level: str | None = None
    preset: str | None = None
    filter_string: str | None = None
    has_precursor = False

    for elem in spectrum_elem.iter():
        name = _local_name(elem.tag)
        if name == "precursor":
            has_precursor = True
            continue
        if name != "cvParam":
            continue
        acc = elem.attrib.get("accession", "")
        if acc == _CV_SCAN_START_TIME and rt_seconds is None:
            raw_val = float(elem.attrib["value"])
            unit_acc = elem.attrib.get("unitAccession", _UO_SECOND)
            unit_name = elem.attrib.get("unitName", "").lower()
            if unit_acc == _UO_MINUTE or "minute" in unit_name:
                rt_seconds = raw_val * 60.0
            elif unit_acc == _UO_MILLISECOND or "millisecond" in unit_name:
                rt_seconds = raw_val * 0.001
            else:
                rt_seconds = raw_val
        elif acc == _CV_TOTAL_ION_CURRENT and tic_value is None:
            tic_value = float(elem.attrib["value"])
        elif acc == _CV_MS_LEVEL and ms_level is None:
            ms_level = elem.attrib.get("value")
        elif acc == _CV_PRESET_SCAN_CONFIGURATION and preset is None:
            preset = elem.attrib.get("value")
        elif acc == _CV_FILTER_STRING and filter_string is None:
            filter_string = elem.attrib.get("value")
        elif acc == _CV_SELECTED_ION_MZ:
            has_precursor = True

    spectrum_id = spectrum_elem.attrib.get("id", "")
    function = re.search(r"(?:^|\s)function=(\d+)", spectrum_id)
    if function:
        group = f"function {function.group(1)}"
    elif filter_string:
        group = filter_string.strip()
    elif preset:
        group = f"scan configuration {preset}"
    else:
        group = f"MS{ms_level or '1'}"
    return (0.0 if rt_seconds is None else rt_seconds), tic_value, group, has_precursor


def _extract_scan_rt_and_tic(spectrum_elem: ET.Element) -> tuple[float, float | None]:
    """Extract retention time (seconds) and optional TIC from a <spectrum> element."""
    rt_seconds, tic_value, _, _ = _extract_scan_header(spectrum_elem)
    return rt_seconds, tic_value


def _extract_scan_arrays(spectrum_elem: ET.Element) -> tuple[np.ndarray, np.ndarray]:
    """Extract (mz, intensity) arrays from a <spectrum> element."""
    mz_arr = np.empty(0, dtype=np.float64)
    int_arr = np.empty(0, dtype=np.float64)

    for child in spectrum_elem:
        if _local_name(child.tag) == "binaryDataArrayList":
            for bda in child:
                if _local_name(bda.tag) != "binaryDataArray":
                    continue
                kind, arr = _decode_binary_array(bda)
                if kind == "mz":
                    mz_arr = arr
                elif kind == "intensity":
                    int_arr = arr
            break

    return mz_arr, int_arr


def _choose_main_group(totals: dict[str, float], precursor: dict[str, bool]) -> str:
    """The scan function to chromatograph: full scans (no precursor) if any, else the strongest.

    GC-MS software plots the TIC of one scan function. Interleaved MS/MS or SIM scans have a
    different scale; summing them into one trace gives a saw-tooth instead of a chromatogram.
    """
    full = [g for g in totals if not precursor[g]]
    candidates = full or list(totals)
    return max(candidates, key=lambda g: totals[g])


def read_mzml_trace(file_path: Path, *, collect_tis: bool = False, max_mz_bin: int = 2000) -> ScanTrace:
    """Stream an mzML file and return the TIC of its main scan function (see _choose_main_group)."""
    rt_list: list[float] = []
    tic_list: list[float] = []
    group_list: list[str] = []
    totals: dict[str, float] = {}
    counts: dict[str, int] = {}
    precursor: dict[str, bool] = {}
    tis_by_group: dict[str, np.ndarray] = {}

    with _open_mzml(file_path) as fh:
        for _, elem in ET.iterparse(fh, events=("end",)):
            if _local_name(elem.tag) != "spectrum":
                continue

            rt_sec, header_tic, group, has_precursor = _extract_scan_header(elem)
            if collect_tis or header_tic is None:
                mz_arr, int_arr = _extract_scan_arrays(elem)
                scan_tic = (
                    header_tic
                    if header_tic is not None
                    else (float(np.sum(int_arr)) if int_arr.size > 0 else 0.0)
                )
                if collect_tis and mz_arr.size > 0 and int_arr.size > 0:
                    bins = np.rint(mz_arr).astype(np.int64)
                    valid = (bins >= 0) & (bins <= max_mz_bin) & np.isfinite(int_arr) & (int_arr > 0)
                    if np.any(valid):
                        tis = tis_by_group.setdefault(group, np.zeros(max_mz_bin + 1, dtype=np.float64))
                        np.add.at(tis, bins[valid], int_arr[valid])
            else:
                scan_tic = header_tic

            rt_list.append(rt_sec)
            tic_list.append(scan_tic)
            group_list.append(group)
            totals[group] = totals.get(group, 0.0) + (scan_tic if np.isfinite(scan_tic) else 0.0)
            counts[group] = counts.get(group, 0) + 1
            precursor[group] = precursor.get(group, False) or has_precursor
            elem.clear()

    if not rt_list:
        raise ValueError(f"No spectra found in mzML file: {file_path.name}")

    main = _choose_main_group(totals, precursor)
    keep = np.asarray([g == main for g in group_list])
    scan_index = np.flatnonzero(keep)
    rt = np.asarray(rt_list, dtype=np.float64)[keep]
    tic = np.asarray(tic_list, dtype=np.float64)[keep]

    # Ensure scans are ordered by retention time
    if rt.size > 1 and np.any(np.diff(rt) < 0):
        order = np.argsort(rt, kind="mergesort")
        rt, tic, scan_index = rt[order], tic[order], scan_index[order]

    grand_total = sum(totals.values()) or 1.0
    groups = [
        {
            "group": g,
            "scans": counts[g],
            "signal_percent": round(100.0 * totals[g] / grand_total, 1),
            "targeted": precursor[g],
            "used": g == main,
        }
        for g in sorted(totals, key=lambda g: -totals[g])
    ]
    tis = tis_by_group.get(main, np.zeros(max_mz_bin + 1, dtype=np.float64)) if collect_tis else np.empty(0, dtype=np.float64)
    return ScanTrace(rt=rt, tic=tic, tis=tis, scan_index=scan_index, used_group=main, groups=groups, file_scans=len(rt_list))


def read_mzml_tic_and_tis(
    file_path: Path, *, collect_tis: bool = False, max_mz_bin: int = 2000
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Stream an mzML file and return (rt_seconds, tic_intensities, 1-Da TIS array) of its main scan function."""
    trace = read_mzml_trace(file_path, collect_tis=collect_tis, max_mz_bin=max_mz_bin)
    return trace.rt, trace.tic, trace.tis


def read_mzml_tic(file_path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Stream an mzML file and return (rt_seconds, tic_intensities) arrays."""
    rt, tic, _ = read_mzml_tic_and_tis(file_path, collect_tis=False)
    return rt, tic


def read_mzml_scans_by_index(
    file_path: Path, target_indices: set[int]
) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Stream an mzML file and decode (mz, intensity) only for requested 0-based scan indices."""
    if not target_indices:
        return {}

    extracted: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    max_target = max(target_indices)
    scan_idx = 0

    with _open_mzml(file_path) as fh:
        for _, elem in ET.iterparse(fh, events=("end",)):
            if _local_name(elem.tag) != "spectrum":
                continue

            if scan_idx in target_indices:
                extracted[scan_idx] = _extract_scan_arrays(elem)
                if len(extracted) == len(target_indices):
                    elem.clear()
                    break

            elem.clear()
            scan_idx += 1
            if scan_idx > max_target:
                break

    return extracted


def savitzky_golay(
    y: np.ndarray, half_window: int = 5, poly_order: int = 3
) -> np.ndarray:
    """Apply Savitzky-Golay smoothing equivalent to MsCoreUtils::coefSG(hws=5, k=3)."""
    n = y.size
    if n < 3:
        return y.copy()

    # Shrink window if signal is shorter than requested window
    hws = min(half_window, (n - 1) // 2)
    while hws > 0 and (2 * hws + 1) <= poly_order:
        hws -= 1
    if hws < 1:
        return y.copy()

    order = min(poly_order, 2 * hws)
    x = np.arange(-hws, hws + 1, dtype=np.float64)
    vandermonde = np.vander(x, N=order + 1, increasing=True)
    coeffs = np.linalg.pinv(vandermonde)[0]

    # Edge-replicate padding matches typical boundary behavior without shrinking output length
    padded = np.pad(y, pad_width=hws, mode="edge")
    return np.convolve(padded, coeffs[::-1], mode="valid")


def downsample_chrom(
    rt_seconds: np.ndarray, intensity: np.ndarray, n_out: int = 2000
) -> list[dict[str, float]]:
    """Downsample chromatogram to <= n_out points preserving peak maxima per bin."""
    n = rt_seconds.size
    if n <= n_out:
        return [
            {"rt_min": float(r / 60.0), "intensity": float(val)}
            for r, val in zip(rt_seconds, intensity)
        ]

    # Match R's floor(seq(1, length(rt), length.out = n_out + 1)) in 0-based indexing
    idx = np.floor(np.linspace(0, n - 1, n_out + 1)).astype(int)
    result: list[dict[str, float]] = []

    for i in range(n_out):
        s = int(idx[i])
        e = int(idx[i + 1])
        if s < e:
            seg = intensity[s : e + 1]
            finite_seg = seg[np.isfinite(seg)]
            val = float(np.max(finite_seg)) if finite_seg.size > 0 else 0.0
            result.append({"rt_min": float(rt_seconds[s] / 60.0), "intensity": val})
        else:
            result.append({"rt_min": 0.0, "intensity": 0.0})

    return result


def estimate_shift_seconds(
    ref_rt: np.ndarray,
    ref_int: np.ndarray,
    target_rt: np.ndarray,
    target_int: np.ndarray,
    bin_sec: float = 0.5,
    max_lag_steps: int = 200,
) -> float:
    """Estimate constant RT shift (seconds) to align target chromatogram onto ref using CCF."""
    rt_min = float(np.min(ref_rt))
    rt_max = float(np.max(ref_rt))
    if rt_max <= rt_min:
        return 0.0

    common_time = np.arange(rt_min, rt_max + 1e-12, bin_sec)
    if common_time.size < 2:
        return 0.0

    y1 = np.interp(common_time, ref_rt, ref_int)
    y2 = np.interp(common_time, target_rt, target_int)

    y1c = y1 - np.mean(y1)
    y2c = y2 - np.mean(y2)
    denom = float(np.sqrt(np.sum(y1c * y1c) * np.sum(y2c * y2c)))
    if denom == 0.0:
        return 0.0

    # np.correlate(a, v, 'full')[N - 1 + k] == sum_t a[t + k] * v[t], matching R's ccf(y1, y2)
    corr_full = np.correlate(y1c, y2c, mode="full") / denom
    center = common_time.size - 1
    lag_limit = min(max_lag_steps, common_time.size - 1)
    window = corr_full[center - lag_limit : center + lag_limit + 1]
    best_lag = int(np.argmax(window)) - lag_limit
    return float(best_lag * bin_sec)


def smoothing_half_window(rt_seconds: np.ndarray, target_seconds: float = 2.0, cap: int = 5) -> int:
    """Savitzky-Golay half window that spans about `target_seconds` on each side.

    GC peaks last a few seconds. A fixed 11-point window flattens them when scans are sparse
    (one scan every 3 s leaves 2-4 points per peak), so the window follows the scan rate.
    """
    if rt_seconds.size < 3:
        return 0
    dt = float(np.median(np.diff(rt_seconds)))
    if not np.isfinite(dt) or dt <= 0:
        return cap
    return int(np.clip(round(target_seconds / dt), 0, cap))


def estimate_baseline(rt_seconds: np.ndarray, intensity: np.ndarray, window_seconds: float = 60.0) -> np.ndarray:
    """Slowly varying baseline (column bleed, solvent tail) under the peaks.

    The window is wider than a GC peak, so peaks stay above it; the baseline never exceeds the signal.
    """
    n = intensity.size
    if n < 5:
        return np.full(n, float(np.min(intensity)) if n else 0.0)
    dt = float(np.median(np.diff(rt_seconds)))
    half = int(round(window_seconds / 2.0 / dt)) if np.isfinite(dt) and dt > 0 else 10
    half = int(np.clip(half, 2, max(2, (n - 1) // 2)))
    from numpy.lib.stride_tricks import sliding_window_view

    def rolling(values: np.ndarray, op: str) -> np.ndarray:
        windows = sliding_window_view(np.pad(values, half, mode="edge"), 2 * half + 1)
        return getattr(windows, op)(axis=1)

    # Morphological opening (moving min, then moving max) removes everything narrower than the
    # window and follows linear drift exactly; the moving mean smooths its steps.
    opened = rolling(rolling(intensity, "min"), "max")
    baseline = rolling(opened, "mean")
    return np.minimum(baseline, intensity)


def estimate_noise(corrected: np.ndarray) -> float:
    """Noise (1 sigma) from the median absolute scan-to-scan difference; robust to peaks."""
    if corrected.size < 3:
        return 0.0
    d = np.diff(corrected)
    mad = float(np.median(np.abs(d - np.median(d))))
    return 1.4826 * mad / np.sqrt(2.0)


def detect_and_integrate_peaks(
    rt_seconds: np.ndarray,
    intensity: np.ndarray,
    noise_thresh: float,
    *,
    baseline: np.ndarray | None = None,
    noise_sigma: float | None = None,
    min_snr: float = 5.0,
) -> list[Peak]:
    """Find peaks above the baseline and integrate them, as GC-MS software does.

    A peak's apex must rise above both `noise_thresh` and `min_snr` x noise (above the baseline).
    Its integration runs down each side until the signal returns to the baseline (B) or reaches
    a valley shared with a neighbouring peak (V). Height and area are measured above the baseline.
    Without a baseline, the raw signal is integrated down to its valleys.
    """
    n = rt_seconds.size
    if n < 3:
        return []
    base = np.zeros(n, dtype=np.float64) if baseline is None else np.asarray(baseline, dtype=np.float64)
    c = np.asarray(intensity, dtype=np.float64) - base
    sigma = float(noise_sigma) if noise_sigma and np.isfinite(noise_sigma) and noise_sigma > 0 else 0.0
    threshold = max(float(noise_thresh), min_snr * sigma)
    floor = sigma  # "back on the baseline" level
    if baseline is not None and sigma == 0.0:
        floor = 0.0

    rising = c[1:-1] >= c[:-2]
    falling = c[1:-1] > c[2:]
    apexes = np.flatnonzero(rising & falling) + 1
    apexes = apexes[c[apexes] > threshold]

    peaks: list[Peak] = []
    seen_bounds: set[tuple[int, int]] = set()
    for apex in apexes:
        i = int(apex)
        left = i
        while left > 0 and c[left - 1] <= c[left] and (baseline is None or c[left] > floor):
            left -= 1
        right = i
        while right < n - 1 and c[right + 1] <= c[right] and (baseline is None or c[right] > floor):
            right += 1
        if left >= right or (left, right) in seen_bounds:
            continue
        seen_bounds.add((left, right))

        # Apex by a parabola through the three top points: sparse scans rarely hit the true maximum.
        rt_apex, height = float(rt_seconds[i]), float(c[i])
        if 0 < i < n - 1:
            denom = c[i - 1] - 2.0 * c[i] + c[i + 1]
            if denom < 0:
                delta = float(np.clip(0.5 * (c[i - 1] - c[i + 1]) / denom, -0.5, 0.5))
                step = (rt_seconds[i + 1] - rt_seconds[i - 1]) / 2.0
                rt_apex = float(rt_seconds[i] + delta * step)
                height = float(c[i] - 0.25 * (c[i - 1] - c[i + 1]) * delta)

        # Width at half height, interpolated between scans.
        half = height / 2.0
        k = i
        while k > left and c[k] > half:
            k -= 1
        t_left = float(np.interp(half, [c[k], c[k + 1]], [rt_seconds[k], rt_seconds[k + 1]])) if c[k] <= half < c[k + 1] else float(rt_seconds[k])
        k = i
        while k < right and c[k] > half:
            k += 1
        t_right = float(np.interp(half, [c[k], c[k - 1]], [rt_seconds[k], rt_seconds[k - 1]])) if c[k] <= half < c[k - 1] else float(rt_seconds[k])

        seg_rt = rt_seconds[left : right + 1]
        seg = np.clip(c[left : right + 1], 0.0, None) if baseline is not None else c[left : right + 1]
        area = float(np.sum(np.diff(seg_rt) * (seg[:-1] + seg[1:]) * 0.5))
        edge = max(2.0 * sigma, 0.01 * height)
        peak_type = ("B" if c[left] <= edge else "V") + ("B" if c[right] <= edge else "V")

        peaks.append(
            Peak(
                peak_number=0,
                rt_apex=rt_apex,
                rt_start=float(rt_seconds[left]),
                rt_end=float(rt_seconds[right]),
                peak_height=height,
                peak_area=area,
                apex_index=i,
                start_index=left,
                end_index=right,
                peak_type=peak_type,
                width_half_height=max(0.0, t_right - t_left),
                signal_to_noise=(height / sigma) if sigma > 0 else 0.0,
                baseline_start=float(base[left]),
                baseline_end=float(base[right]),
            )
        )

    peaks.sort(key=lambda p: p.rt_apex)
    for idx, peak in enumerate(peaks, start=1):
        peak.peak_number = idx
    return peaks


def _binned(mz: np.ndarray, intensity: np.ndarray, size: int) -> tuple[np.ndarray, np.ndarray]:
    """Nominal-mass (1 Da) bins: summed intensity and intensity-weighted m/z sum."""
    if mz.size == 0 or intensity.size == 0:
        return np.zeros(size), np.zeros(size)
    bins = np.rint(mz).astype(np.int64)
    ok = (bins >= 0) & (bins < size) & np.isfinite(intensity) & (intensity > 0)
    return (
        np.bincount(bins[ok], weights=intensity[ok], minlength=size),
        np.bincount(bins[ok], weights=(mz * intensity)[ok], minlength=size),
    )


def peak_spectrum(
    apex_scans: list[tuple[np.ndarray, np.ndarray]],
    background_scans: list[tuple[np.ndarray, np.ndarray]],
    min_relative: float = 1.0,
) -> list[dict[str, float]]:
    """Background-subtracted spectrum of a peak: mean of the apex scans minus the mean of the
    scans where its integration starts and ends (column bleed and co-eluting background).
    Falls back to the raw apex spectrum when the subtraction leaves nothing."""
    every = [s for s in apex_scans + background_scans if s[0].size]
    if not apex_scans or not every:
        return []
    size = int(max(float(np.max(mz)) for mz, _ in every)) + 2
    apex_sum, apex_mz = np.zeros(size), np.zeros(size)
    for mz, it in apex_scans:
        a, m = _binned(mz, it, size)
        apex_sum += a
        apex_mz += m
    apex_mean = apex_sum / len(apex_scans)
    background = np.zeros(size)
    for mz, it in background_scans:
        background += _binned(mz, it, size)[0]
    if background_scans:
        background /= len(background_scans)
    net = np.clip(apex_mean - background, 0.0, None)
    if float(np.max(net)) <= 0.0:
        net = apex_mean
    top = float(np.max(net))
    if top <= 0.0:
        return []
    centre = np.where(apex_sum > 0, apex_mz / np.where(apex_sum > 0, apex_sum, 1.0), np.arange(size, dtype=np.float64))
    keep = np.flatnonzero(net > top * (min_relative / 100.0))
    return [{"mz": round(float(centre[k]), 4), "relative_intensity": float(net[k] / top * 100.0)} for k in keep]


MIN_SIGNAL_TO_NOISE = 5.0
BASELINE_WINDOW_SECONDS = 60.0


def _build_sample_analysis(
    fpath: Path,
    fname: str,
    trace: ScanTrace,
    smooth_int: np.ndarray,
    half_window: int,
    shift_sec: float,
    noise_threshold_percent: float,
) -> dict[str, Any]:
    """Compute chromatograms, baseline, peaks, and top-50 spectra for a single mzML file."""
    raw_rt, raw_int = trace.rt, trace.tic
    aligned_rt = raw_rt + shift_sec
    raw_chrom = downsample_chrom(raw_rt, raw_int, n_out=2000)
    smoothed_chrom = downsample_chrom(raw_rt, smooth_int, n_out=2000)
    aligned_chrom = (
        smoothed_chrom
        if shift_sec == 0.0
        else downsample_chrom(aligned_rt, smooth_int, n_out=2000)
    )

    baseline = estimate_baseline(raw_rt, smooth_int, BASELINE_WINDOW_SECONDS)
    corrected = smooth_int - baseline
    max_val = float(np.nanmax(smooth_int)) if smooth_int.size > 0 else 0.0
    max_above = float(np.nanmax(corrected)) if corrected.size > 0 else 0.0
    sigma = float(estimate_noise(corrected))
    if sigma <= 1e-6 * max_above:  # noise-free (synthetic) signal: S/N is not meaningful
        sigma = 0.0
    abs_noise = max_above * (noise_threshold_percent / 100.0)
    peaks = detect_and_integrate_peaks(
        raw_rt, smooth_int, abs_noise, baseline=baseline, noise_sigma=sigma, min_snr=MIN_SIGNAL_TO_NOISE
    )

    quantitative_report: list[dict[str, Any]] = []
    integrated_peaks_details: list[dict[str, Any]] = []
    top_spectra_data: list[dict[str, Any]] = []
    total_area = sum(p.peak_area for p in peaks)

    def area_pct(p: Peak) -> float:
        return round((p.peak_area / total_area) * 100.0 if total_area > 0 else 0.0, 2)

    if peaks:
        quantitative_report = [
            {
                "peak_number": p.peak_number,
                "rt_minutes": round(p.rt_apex / 60.0, 3),
                "peak_area": round(p.peak_area, 0),
                "area_percent": area_pct(p),
                "peak_height": round(p.peak_height, 0),
                "peak_type": p.peak_type,
                "width_minutes": round(p.width_half_height / 60.0, 4),
                "signal_to_noise": round(p.signal_to_noise, 1) if sigma > 0 else None,
            }
            for p in peaks
        ]
        integrated_peaks_details = [
            {
                "rt_apex": p.rt_apex,
                "rt_start": p.rt_start,
                "rt_end": p.rt_end,
                "peak_height": p.peak_height,
                "peak_area": p.peak_area,
                "peak_number": p.peak_number,
                "rt_apex_min": p.rt_apex / 60.0,
                "rt_start_min": p.rt_start / 60.0,
                "rt_end_min": p.rt_end / 60.0,
                "peak_type": p.peak_type,
                "width_half_height_min": p.width_half_height / 60.0,
                "signal_to_noise": p.signal_to_noise if sigma > 0 else None,
                "baseline_start": p.baseline_start,
                "baseline_end": p.baseline_end,
                "apex_intensity": float(smooth_int[p.apex_index]),
            }
            for p in peaks
        ]

        # Spectra: the apex scan (and its neighbours on well-sampled peaks), minus the scans where
        # the integration starts and ends. Positions refer to the used scan function.
        top_50 = sorted(peaks, key=lambda p: p.peak_height, reverse=True)[:50]
        plan: dict[int, tuple[list[int], list[int]]] = {}
        for p in top_50:
            apex = [p.apex_index]
            if p.end_index - p.start_index + 1 >= 7:
                apex = [p.apex_index - 1, p.apex_index, p.apex_index + 1]
            background = [k for k in {p.start_index, p.end_index} if k not in apex]
            plan[p.peak_number] = (apex, background)
        wanted = {int(trace.scan_index[k]) for apex, bg in plan.values() for k in apex + bg}
        scans = read_mzml_scans_by_index(fpath, wanted)
        empty = (np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64))

        for p in top_50:
            apex, background = plan[p.peak_number]
            spectrum_points = peak_spectrum(
                [scans.get(int(trace.scan_index[k]), empty) for k in apex],
                [scans.get(int(trace.scan_index[k]), empty) for k in background],
            )
            top_spectra_data.append(
                {
                    "peak_number": p.peak_number,
                    "rt_minutes": round(p.rt_apex / 60.0, 3),
                    "aligned_rt_minutes": round((p.rt_apex + shift_sec) / 60.0, 3),
                    "peak_height": round(p.peak_height, 2),
                    "area_percent": area_pct(p),
                    "background_subtracted": bool(background),
                    "spectrum_data": spectrum_points,
                }
            )

    return {
        "filename": fname,
        "shift_seconds": shift_sec,
        "total_scans": int(raw_rt.size),
        "rt_range_min": [
            round(float(np.min(raw_rt) / 60.0), 3),
            round(float(np.max(raw_rt) / 60.0), 3),
        ],
        "tic_max": round(max_val, 2),
        "total_peak_area": round(total_area, 0),
        "raw_chromatogram_data": raw_chrom,
        "smoothed_chromatogram_data": smoothed_chrom,
        "baseline_chromatogram_data": downsample_chrom(raw_rt, baseline, n_out=2000),
        "aligned_chromatogram_data": aligned_chrom,
        "quantitative_report": quantitative_report,
        "integrated_peaks_details": integrated_peaks_details,
        "top_spectra_data": top_spectra_data,
        "scan_selection": {
            "used_group": trace.used_group,
            "used_scans": int(raw_rt.size),
            "file_scans": trace.file_scans,
            "groups": trace.groups,
        },
        "processing": {
            "smoothing_half_window": half_window,
            "scan_interval_seconds": round(float(np.median(np.diff(raw_rt))), 3) if raw_rt.size > 1 else None,
            "baseline_window_seconds": BASELINE_WINDOW_SECONDS,
            "noise_sigma": round(sigma, 2) if sigma > 0 else None,
            "min_signal_to_noise": MIN_SIGNAL_TO_NOISE,
            "noise_threshold_percent": noise_threshold_percent,
            "height_threshold": round(float(max(abs_noise, MIN_SIGNAL_TO_NOISE * sigma)), 2),
        },
    }


def no_full_scan_warning(fname: str, trace: ScanTrace) -> str | None:
    """A plain warning when the file has no full-scan data: every scan function is MS/MS or targeted.

    Peak finding still works on such a trace, but the spectra are product-ion or selected-ion
    spectra, not full-scan EI spectra, so a GC-MS EI library cannot identify them.
    """
    if not trace.groups or not all(g.get("targeted") for g in trace.groups):
        return None
    return (
        f"{fname}: no full-scan data. All {trace.file_scans} spectra are MS/MS or targeted scans "
        f"({', '.join(g['group'] for g in trace.groups)}); the peaks come from {trace.used_group}. "
        "Library identification needs full-scan electron-ionization (EI) GC-MS spectra, so compound "
        "matches from this file are not expected. Check the instrument's acquisition method."
    )


def analyze_gcms_files(
    file_paths: list[Path],
    noise_threshold_percent: float = 2.5,
    display_names: list[str] | None = None,
) -> dict[str, Any]:
    """Run full GC-MS TIC extraction, smoothing, alignment, peak detection, and spectra extraction."""
    if not file_paths:
        return {"status": "error", "error": "No input mzML files provided.", "results": {}}

    chrom_before_list: list[dict[str, Any]] = []
    chrom_list: list[dict[str, Any]] = []
    deviation_list: list[dict[str, Any]] = []
    samples_list: list[dict[str, Any]] = []
    sample_tis_arrays: list[np.ndarray] = []
    results: dict[str, Any] = {}
    errors: list[str] = []

    ref_rt: np.ndarray | None = None
    ref_int: np.ndarray | None = None
    collect_tis = len(file_paths) > 1

    for i, fpath in enumerate(file_paths):
        fname = (
            display_names[i]
            if display_names and i < len(display_names) and display_names[i]
            else fpath.name
        )
        try:
            trace = read_mzml_trace(fpath, collect_tis=collect_tis)
            raw_rt, raw_int, tis_bins = trace.rt, trace.tic, trace.tis
            half_window = smoothing_half_window(raw_rt)
            smooth_int = savitzky_golay(raw_int, half_window=half_window, poly_order=3)

            shift_sec = 0.0
            if i == 0:
                ref_rt = raw_rt
                ref_int = smooth_int
            elif ref_rt is not None and ref_int is not None:
                shift_sec = estimate_shift_seconds(ref_rt, ref_int, raw_rt, smooth_int)

            deviation_list.append(
                {
                    "filename": fname,
                    "data": [
                        {
                            "rt_min": float(np.min(raw_rt) / 60.0),
                            "deviation_seconds": shift_sec,
                        },
                        {
                            "rt_min": float(np.max(raw_rt) / 60.0),
                            "deviation_seconds": shift_sec,
                        },
                    ],
                }
            )

            sample_data = _build_sample_analysis(
                fpath=fpath,
                fname=fname,
                trace=trace,
                smooth_int=smooth_int,
                half_window=half_window,
                shift_sec=shift_sec,
                noise_threshold_percent=noise_threshold_percent,
            )
            samples_list.append(sample_data)
            sample_tis_arrays.append(tis_bins)
            note = no_full_scan_warning(fname, trace)
            if note:
                errors.append(note)
            chrom_before_list.append(
                {"filename": fname, "data": sample_data["smoothed_chromatogram_data"]}
            )
            chrom_list.append(
                {"filename": fname, "data": sample_data["aligned_chromatogram_data"]}
            )

            if i == 0:
                results["quantitative_report"] = sample_data["quantitative_report"]
                results["integrated_peaks_details"] = sample_data["integrated_peaks_details"]
                results["top_spectra_data"] = sample_data["top_spectra_data"]
                results["raw_chromatogram_data"] = sample_data["raw_chromatogram_data"]
                results["smoothed_chromatogram_data"] = sample_data["smoothed_chromatogram_data"]
                results["baseline_chromatogram_data"] = sample_data["baseline_chromatogram_data"]

        except Exception as exc:
            logger.exception("Error processing file %s", fname)
            errors.append(f"{fname}: {exc}")
            if i == 0:
                return {
                    "status": "error",
                    "error": f"Failed to process primary file {fname}: {exc}",
                    "results": {},
                }

    results["samples"] = samples_list
    results["chromatograms_before_alignment"] = chrom_before_list
    results["chromatograms_after_alignment"] = chrom_list
    results["retention_time_deviation"] = deviation_list
    results["comparison"] = compute_sample_comparison(samples_list, sample_tis_arrays)

    if errors:
        results["warnings"] = errors

    return {"status": "success", "error": None, "results": results}


_CV_NEGATIVE_SCAN = "MS:1000129"
_CV_POSITIVE_SCAN = "MS:1000130"


def read_scan_polarity(file_path: Path, group: str | None = None, max_scans: int = 20) -> dict[str, Any]:
    """Polarity and m/z precision of the first scans of one scan function.

    Used only to explain exact-mass candidates; peak detection never calls it.
    "polarity" is "negative", "positive" or None (not stated, or both in the same function).
    "fine_mz_fraction" is the share of ions (>= 1% of each scan's base peak) whose m/z is not
    on a 0.01 grid: high-resolution centroids have real third and fourth decimals, unit-mass
    or rounded data do not.
    """
    polarities: set[str] = set()
    fine = total = scans = 0
    try:
        with _open_mzml(file_path) as fh:
            for _, elem in ET.iterparse(fh, events=("end",)):
                if _local_name(elem.tag) != "spectrum":
                    continue
                if group is None or _extract_scan_header(elem)[2] == group:
                    for child in elem:
                        if _local_name(child.tag) == "cvParam":
                            acc = child.attrib.get("accession")
                            if acc == _CV_NEGATIVE_SCAN:
                                polarities.add("negative")
                            elif acc == _CV_POSITIVE_SCAN:
                                polarities.add("positive")
                    mz, intensity = _extract_scan_arrays(elem)
                    if mz.size and intensity.size == mz.size and float(np.max(intensity)) > 0:
                        ions = mz[intensity >= 0.01 * float(np.max(intensity))]
                        hundredths = ions * 100.0
                        fine += int(np.count_nonzero(np.abs(hundredths - np.rint(hundredths)) >= 0.005))
                        total += int(ions.size)
                    scans += 1
                elem.clear()
                if scans >= max_scans:
                    break
    except Exception as exc:  # metadata only: never fail a run over it
        logger.warning("Could not read scan polarity: %s", exc)
    return {
        "polarity": next(iter(polarities)) if len(polarities) == 1 else None,
        "fine_mz_fraction": round(fine / total, 3) if total else None,
        "scans_read": scans,
    }
