# ABOUTME: Bridges CCPNmr AnalysisAssign V3 SpectrumGroup and NEF peak lists to lunaNMR peak integrators.
# ABOUTME: Exports integrated series tables to CCPNmr DataTables, ChemEx CEST profiles, and tidy CSV/TSV files.

from __future__ import annotations

from pathlib import Path
import re
import shlex
from typing import Any

import numpy as np
import pandas as pd

from lunaNMR.utils.delay_extractor import DelayExtractor


# CCPNmr V3 stores Spectrum.noiseLevel = 3.5 * noise_SD.
CCPN_NOISE_LEVEL_SIGMAS = 3.5

_SERIES_TOKEN_RE = re.compile(
    r"(?:^|[_.-])(?:tp[_.-]?)?(?P<val>[+-]?\d+(?:[o.]\d+)?)\s*(?P<unit>min|m|sec|s|ms|h|hr|hz|ppm)?(?:$|[_.-])",
    re.IGNORECASE,
)


def _parse_series_value_from_label(label: str, fallback_index: int, dt_default: float = 1.0) -> float | None:
    if re.search(r"(?:^|[_.-])ref(?:$|[_.-])", label, re.IGNORECASE):
        return None
    for match in _SERIES_TOKEN_RE.finditer(label):
        unit = match.group("unit")
        if unit:
            return float(match.group("val").replace("o", "."))
    extractor = DelayExtractor()
    parsed_ms = extractor.extract_value(label)
    if parsed_ms is not None:
        return float(parsed_ms)
    return float(fallback_index) * float(dt_default)


def _peak_assignment_text(peak: Any, index: int) -> str:
    for attr in ("assignments", "assignment", "annotation"):
        val = getattr(peak, attr, None)
        if isinstance(val, str) and val.strip():
            return val.strip()
        if isinstance(val, (list, tuple)) and val:
            parts = []
            for item in val:
                if isinstance(item, (list, tuple)):
                    parts.append(".".join(str(x) for x in item if x is not None))
                elif item is not None:
                    parts.append(str(item))
            joined = "/".join(p for p in parts if p)
            if joined:
                return joined
    pid = getattr(peak, "pid", None)
    return str(pid) if pid else f"Peak_{index + 1}"


def _choose_spectrum_peaklist(spectrum: Any, preferred_pid: str | None = None) -> Any | None:
    peak_lists = list(getattr(spectrum, "peakLists", None) or [])
    if not peak_lists:
        return None
    if preferred_pid:
        for pl in peak_lists:
            if getattr(pl, "pid", None) == preferred_pid:
                return pl
    for pl in peak_lists:
        title = str(getattr(pl, "title", "") or getattr(pl, "name", "") or "")
        if title.upper().startswith(("PS2D", "PS1D")):
            return pl
    return peak_lists[0]


def _quantify_spectrum_via_lunanmr(file_path: str, ref_df: pd.DataFrame) -> tuple[list[dict[str, Any]], float | None]:
    from lunaNMR.core.core_integrator import EnhancedVoigtIntegrator
    from lunaNMR.processors.single_spectrum_processor import SingleSpectrumProcessor
    from lunaNMR.utils.output_manager import OutputManager
    from lunaNMR.utils.parameter_manager import NMRParameterManager

    integrator = EnhancedVoigtIntegrator()
    loaded = integrator.load_nmr_file(str(file_path))
    if not loaded:
        raise RuntimeError(f"lunaNMR could not load spectrum file {file_path!r}")
    integrator.peak_list = ref_df.copy()
    noise_sd = getattr(integrator, "noise_level", None)

    param_manager = NMRParameterManager()
    param_manager.current_params["use_parallel_processing"] = False
    processor = SingleSpectrumProcessor(integrator, param_manager)
    processor.sync_parameters_to_integrator()

    previous_cb = OutputManager.get_callback()
    OutputManager.set_callback(lambda *_args, **_kwargs: None)
    try:
        fitted_results, _ = processor.process_peak_list(
            ref_df,
            processing_options={"use_parallel": False},
        )
    finally:
        OutputManager.set_callback(previous_cb)
    return fitted_results, (float(noise_sd) if noise_sd is not None else None)


def extract_timeseries_from_ccpn_project(
    ccpn_project: Any,
    spectrum_group_pid: str,
    reference_peaklist_pid: str | None = None,
    *,
    quantify_with_lunanmr: bool = False,
    dt_default: float = 1.0,
) -> pd.DataFrame:
    """Extract a tidy peak-series DataFrame from a CCPNmr V3 SpectrumGroup.

    Reads SpectrumGroup series values (timepoints, relaxation delays, ligand
    concentrations, or CEST RF saturation offsets; ``None`` marks reference planes).
    When ``quantify_with_lunanmr=True`` and each spectrum carries a ``filePath`` on
    disk, peak volumes and heights are fitted directly by lunaNMR's 2D Voigt integrator.
    """
    if ccpn_project is None or not hasattr(ccpn_project, "getByPid"):
        raise TypeError("ccpn_project must expose CCPNmr V3 getByPid(pid)")

    spectrum_group = ccpn_project.getByPid(spectrum_group_pid)
    if spectrum_group is None:
        raise KeyError(f"SpectrumGroup {spectrum_group_pid!r} was not found in ccpn_project")

    spectra = list(getattr(spectrum_group, "spectra", None) or [])
    if not spectra:
        raise ValueError(f"SpectrumGroup {spectrum_group_pid!r} contains no spectra")

    raw_series = list(getattr(spectrum_group, "series", None) or [])
    series_units = str(getattr(spectrum_group, "seriesUnits", "") or "")

    ref_pl = ccpn_project.getByPid(reference_peaklist_pid) if reference_peaklist_pid else None
    if ref_pl is None:
        ref_pl = _choose_spectrum_peaklist(spectra[0], preferred_pid=reference_peaklist_pid)

    ref_rows = []
    if ref_pl is not None:
        for idx, pk in enumerate(getattr(ref_pl, "peaks", None) or []):
            pos = tuple(getattr(pk, "position", ()) or ())
            px = float(pos[0]) if len(pos) >= 1 else 0.0
            py = float(pos[1]) if len(pos) >= 2 else 0.0
            ref_rows.append(
                {
                    "Assignment": _peak_assignment_text(pk, idx),
                    "Position_X": px,
                    "Position_Y": py,
                }
            )
    ref_df = pd.DataFrame(ref_rows)

    records: list[dict[str, Any]] = []
    for sp_idx, spectrum in enumerate(spectra):
        sp_name = str(getattr(spectrum, "name", None) or getattr(spectrum, "pid", f"spectrum_{sp_idx}"))
        if sp_idx < len(raw_series):
            raw_val = np.nan if raw_series[sp_idx] is None else float(raw_series[sp_idx])
        else:
            parsed = _parse_series_value_from_label(sp_name, sp_idx, dt_default=dt_default)
            raw_val = np.nan if parsed is None else float(parsed)

        file_path = getattr(spectrum, "filePath", None)
        if quantify_with_lunanmr and file_path and Path(file_path).exists() and not ref_df.empty:
            fitted, noise_sd = _quantify_spectrum_via_lunanmr(str(file_path), ref_df)
            for fit_idx, item in enumerate(fitted):
                records.append(
                    {
                        "spectrum_name": sp_name,
                        "series_value": raw_val,
                        "series_units": series_units,
                        "assignment": str(item.get("assignment", f"Peak_{fit_idx + 1}")),
                        "ppm_x": float(item.get("center_x", item.get("peak_x", np.nan))),
                        "ppm_y": float(item.get("center_y", item.get("peak_y", np.nan))),
                        "height": float(item.get("height", np.nan)),
                        "volume": float(item.get("volume", item.get("intensity", np.nan))),
                        "noise_sd": float(noise_sd) if noise_sd is not None else np.nan,
                        "snr": float(item.get("detection_sigma", item.get("snr", np.nan))),
                        "quality": str(item.get("fitting_quality", item.get("quality", ""))),
                    }
                )
            continue

        pl = _choose_spectrum_peaklist(spectrum, preferred_pid=reference_peaklist_pid)
        if pl is None:
            continue

        noise_level = getattr(spectrum, "noiseLevel", None)
        noise_sd = (
            abs(float(noise_level)) / CCPN_NOISE_LEVEL_SIGMAS
            if noise_level is not None and np.isfinite(float(noise_level)) and float(noise_level) != 0.0
            else None
        )

        for pk_idx, pk in enumerate(getattr(pl, "peaks", None) or []):
            pos = tuple(getattr(pk, "position", ()) or ())
            px = float(pos[0]) if len(pos) >= 1 else np.nan
            py = float(pos[1]) if len(pos) >= 2 else np.nan
            height = getattr(pk, "height", None)
            volume = getattr(pk, "volume", None)
            h_val = float(height) if height is not None else np.nan
            v_val = float(volume) if volume is not None else h_val

            snr = getattr(pk, "signalToNoiseRatio", None)
            if snr is not None and np.isfinite(float(snr)):
                snr_val = float(snr)
            elif noise_sd and np.isfinite(h_val):
                snr_val = abs(h_val) / noise_sd
            else:
                snr_val = np.nan

            quality = ""
            if hasattr(pk, "getParameter"):
                stored_q = pk.getParameter("lunanmr_ps2d", "quality")
                if stored_q:
                    quality = str(stored_q)

            assign = _peak_assignment_text(pk, pk_idx)
            if assign.startswith("Peak_") and not ref_df.empty and np.isfinite(px):
                dx = (ref_df["Position_X"] - px) / 0.070
                dy = ((ref_df["Position_Y"] - py) / 0.300) if np.isfinite(py) else 0.0
                dist = np.hypot(dx, dy)
                best_i = int(dist.idxmin())
                if float(dist.loc[best_i]) <= 1.0:
                    assign = str(ref_df.loc[best_i, "Assignment"])

            records.append(
                {
                    "spectrum_name": sp_name,
                    "series_value": raw_val,
                    "series_units": series_units,
                    "assignment": assign,
                    "ppm_x": px,
                    "ppm_y": py,
                    "height": h_val,
                    "volume": v_val,
                    "noise_sd": float(noise_sd) if noise_sd is not None else np.nan,
                    "snr": snr_val,
                    "quality": quality,
                }
            )

    return pd.DataFrame(records)


def _parse_nef_peak_saveframes(path: Path, dt_default: float = 1.0) -> pd.DataFrame:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    spectrum_name = path.stem
    sp_counter = 0
    in_peak_loop = False
    loop_tags: list[str] = []
    rows: list[dict[str, Any]] = []

    for raw_line in lines:
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("save_"):
            in_peak_loop = False
            loop_tags = []
            if len(line) > 5:
                spectrum_name = re.sub(r"^save_(?:nef_nmr_spectrum_)?", "", line)
            continue
        if line == "loop_":
            in_peak_loop = False
            loop_tags = []
            continue
        if line == "stop_":
            if in_peak_loop:
                sp_counter += 1
            in_peak_loop = False
            loop_tags = []
            continue
        if line.startswith("_nef_peak."):
            in_peak_loop = True
            loop_tags.append(line[len("_nef_peak."):])
            continue
        if line.startswith("_"):
            continue
        if in_peak_loop and loop_tags:
            tokens = shlex.split(line)
            if len(tokens) < len(loop_tags):
                continue
            entry = dict(zip(loop_tags, tokens[:len(loop_tags)]))
            res_seq = entry.get("sequence_code_1", "")
            res_name = entry.get("residue_name_1", "")
            atom_1 = entry.get("atom_name_1", "")
            parts = [p for p in (res_seq, res_name, atom_1) if p and p != "."]
            assignment = "_".join(parts) if parts else f"Peak_{entry.get('index', len(rows) + 1)}"

            def _num(key: str) -> float:
                val = entry.get(key, ".")
                return np.nan if val in {".", "?"} else float(val)

            parsed_val = _parse_series_value_from_label(spectrum_name, sp_counter, dt_default=dt_default)
            s_val = np.nan if parsed_val is None else float(parsed_val)
            h_val = _num("height")
            v_val = _num("volume")
            rows.append(
                {
                    "spectrum_name": spectrum_name,
                    "series_value": s_val,
                    "series_units": "",
                    "assignment": assignment,
                    "ppm_x": _num("position_1"),
                    "ppm_y": _num("position_2"),
                    "height": h_val,
                    "volume": v_val if np.isfinite(v_val) else h_val,
                    "noise_sd": np.nan,
                    "snr": np.nan,
                    "quality": "",
                }
            )

    return pd.DataFrame(rows)


def load_ccpn_or_nef_peak_table(
    table_path: Path | str,
    *,
    dt_default: float = 1.0,
) -> pd.DataFrame:
    """Load a CCPNmr V3 exported PeakList TSV/CSV, NEF file, or lunaNMR 1D/2D series CSV."""
    path = Path(table_path)
    suffix = path.suffix.lower()
    if suffix in {".nef", ".str", ".star"}:
        return _parse_nef_peak_saveframes(path, dt_default=dt_default)

    sep = "\t" if suffix == ".tsv" else None
    df = pd.read_csv(path, sep=sep, engine="python" if sep is None else "c")
    cols_lower = {c.lower().strip(): c for c in df.columns}

    if "spectrum" in cols_lower and "assignment" not in cols_lower and "assign f1" not in cols_lower:
        spec_col = cols_lower["spectrum"]
        peak_cols = [c for c in df.columns if c != spec_col]
        rows = []
        for sp_idx, row in df.iterrows():
            sp_name = str(row[spec_col])
            parsed_val = _parse_series_value_from_label(sp_name, int(sp_idx), dt_default=dt_default)
            s_val = np.nan if parsed_val is None else float(parsed_val)
            for pk_col in peak_cols:
                val = float(row[pk_col]) if pd.notna(row[pk_col]) else np.nan
                rows.append(
                    {
                        "spectrum_name": sp_name,
                        "series_value": s_val,
                        "series_units": "",
                        "assignment": str(pk_col),
                        "ppm_x": np.nan,
                        "ppm_y": np.nan,
                        "height": val,
                        "volume": val,
                        "noise_sd": np.nan,
                        "snr": np.nan,
                        "quality": "",
                    }
                )
        return pd.DataFrame(rows)

    spec_col = cols_lower.get("spectrum_name") or cols_lower.get("spectrum") or cols_lower.get("spectrum_file")
    assign_col = (
        cols_lower.get("assignment")
        or cols_lower.get("assign")
        or cols_lower.get("assign f1")
        or cols_lower.get("annotation")
    )
    if spec_col is None or assign_col is None:
        raise ValueError(f"Unrecognized peak table columns in {path}: {list(df.columns)}")

    height_col = cols_lower.get("height") or cols_lower.get("intensity")
    vol_col = cols_lower.get("volume") or cols_lower.get("area") or height_col
    px_col = cols_lower.get("ppm_x") or cols_lower.get("pos f1") or cols_lower.get("position_x")
    py_col = cols_lower.get("ppm_y") or cols_lower.get("pos f2") or cols_lower.get("position_y")
    series_col = cols_lower.get("series_value") or cols_lower.get("series") or cols_lower.get("time_min")

    unique_specs = list(dict.fromkeys(df[spec_col].astype(str)))
    spec_index = {name: idx for idx, name in enumerate(unique_specs)}

    out = pd.DataFrame(
        {
            "spectrum_name": df[spec_col].astype(str),
            "assignment": df[assign_col].astype(str),
            "ppm_x": pd.to_numeric(df[px_col], errors="coerce") if px_col else np.nan,
            "ppm_y": pd.to_numeric(df[py_col], errors="coerce") if py_col else np.nan,
            "height": pd.to_numeric(df[height_col], errors="coerce") if height_col else np.nan,
            "volume": pd.to_numeric(df[vol_col], errors="coerce") if vol_col else np.nan,
            "noise_sd": pd.to_numeric(df[cols_lower["noise_sd"]], errors="coerce") if "noise_sd" in cols_lower else np.nan,
            "snr": pd.to_numeric(df[cols_lower["snr"]], errors="coerce") if "snr" in cols_lower else np.nan,
            "quality": df[cols_lower["quality"]].astype(str) if "quality" in cols_lower else "",
        }
    )
    if series_col:
        out["series_value"] = pd.to_numeric(df[series_col], errors="coerce")
    else:
        out["series_value"] = [
            _parse_series_value_from_label(sp, spec_index[sp], dt_default=dt_default)
            for sp in out["spectrum_name"]
        ]
    out["series_units"] = ""
    return out


def export_cest_for_chemex(
    tidy_df: pd.DataFrame,
    output_dir: Path | str,
    *,
    observable: str = "height",
    offset_col: str = "series_value",
) -> list[Path]:
    """Write per-residue CEST profile files (.out) formatted directly for ChemEx.

    Reference planes (where ``offset_col`` is NaN/None) are written with offset
    ``NONE``; irradiated planes carry numeric RF offsets alongside peak intensity
    and per-plane noise uncertainty.
    """
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if observable not in tidy_df.columns:
        raise KeyError(f"Column {observable!r} not present in tidy_df")

    written: list[Path] = []
    for assign, grp in tidy_df.groupby("assignment", sort=True):
        safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(assign)).strip("_") or "peak"
        file_path = out_dir / f"{safe_name}.out"
        lines = ["# OFFSET        INTENSITY        UNCERTAINTY"]
        for _, row in grp.iterrows():
            val = row.get(observable)
            if pd.isna(val):
                continue
            intensity = float(val)
            noise_sd = row.get("noise_sd")
            snr = row.get("snr")
            if noise_sd is not None and pd.notna(noise_sd) and float(noise_sd) > 0.0:
                uncertainty = float(noise_sd)
            elif snr is not None and pd.notna(snr) and float(snr) > 0.0:
                uncertainty = abs(intensity) / float(snr)
            else:
                uncertainty = max(1e-6, 0.02 * abs(intensity))

            offset_val = row.get(offset_col)
            offset_str = "NONE" if (offset_val is None or pd.isna(offset_val)) else f"{float(offset_val):.2f}"
            lines.append(f"{offset_str:<14s}  {intensity:15.6e}  {uncertainty:15.6e}")

        file_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        written.append(file_path)
    return written


def export_series_table(
    tidy_df: pd.DataFrame,
    output_path: Path | str,
    *,
    ccpn_project: Any | None = None,
    table_name: str = "lunaNMR_Series_Integrals",
) -> Path:
    """Write integrated series peak table to TSV/CSV and optionally register a CCPNmr V3 DataTable."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    sep = "\t" if out.suffix.lower() == ".tsv" else ","
    tidy_df.to_csv(out, sep=sep, index=False)
    if ccpn_project is not None and hasattr(ccpn_project, "newDataTable"):
        ccpn_project.newDataTable(name=table_name, data=tidy_df)
    return out
