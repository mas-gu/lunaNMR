#!/usr/bin/env python3
# ABOUTME: Self-contained 1D reaction time-series peak tracking and integration quickstart demo.
# ABOUTME: Synthesizes a 20-point Voigt conversion series, runs lunaNMR's integration_1d engine, and writes CSVs and a plot.

from __future__ import annotations

import argparse
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np
import pandas as pd

from lunaNMR.analysis_modules import add_to_import_path

add_to_import_path("integration_1d_v1o0")

from oned_loader import from_arrays  # noqa: E402
from oned_series import integrate_series, write_series_csv  # noqa: E402
from oned_voigt import voigt_1d  # noqa: E402


def run_series_demo(out_dir: Path, seed: int = 42) -> pd.DataFrame:
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    ppm_axis = np.linspace(-4.2, -6.2, 4096)
    times_min = np.linspace(0.0, 95.0, 20)
    rate_min_inv = 0.032

    spectra = []
    names = []
    for idx, t_min in enumerate(times_min):
        frac_gtp = float(np.exp(-rate_min_inv * t_min))
        frac_gdp = 1.0 - frac_gtp

        # Two well-resolved 31P-like nucleotide resonances with realistic Voigt widths and slight drift
        drift = 0.0003 * idx
        signal = (
            voigt_1d(ppm_axis, area=1.0e5 * frac_gtp, center=-4.95 + drift, sigma=0.008, gamma=0.010)
            + voigt_1d(ppm_axis, area=1.0e5 * frac_gdp, center=-5.45 + drift, sigma=0.008, gamma=0.011)
            + rng.normal(0.0, 12.0, size=ppm_axis.size)
        )
        name = f"tp_{int(round(t_min)):03d}min"
        spectra.append(from_arrays(signal, ppm_axis, metadata={"source": name}))
        names.append(name)

    peaks = [
        {"assignment": "GTP_peak", "position": -4.95},
        {"assignment": "GDP_peak", "position": -5.45},
    ]

    table = integrate_series(spectra, peaks, names=names)
    area_csv = Path(write_series_csv(table, out_dir / "series_area.csv", value="area"))
    tidy_df = pd.DataFrame(table)
    tidy_df["time_min"] = tidy_df["point"].map(dict(enumerate(times_min)))
    tidy_df.to_csv(out_dir / "series_tidy.csv", index=False)

    wide_df = pd.read_csv(area_csv)
    wide_df["time_min"] = times_min

    fig = Figure(figsize=(9.2, 4.0), dpi=160)
    FigureCanvasAgg(fig)
    ax_spec, ax_time = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.15, 1.25]})

    for idx in (0, 5, 11, 19):
        sp = spectra[idx]
        ax_spec.plot(sp.ppm_axis, sp.data, linewidth=1.1, alpha=0.85, label=f"{times_min[idx]:.0f} min")
    ax_spec.invert_xaxis()
    ax_spec.set_xlim(-4.70, -5.70)
    ax_spec.set_xlabel("Chemical Shift (ppm)")
    ax_spec.set_ylabel("Intensity (a.u.)")
    ax_spec.set_title("1D Reaction Time-Series Spectra")
    ax_spec.grid(True, alpha=0.25)
    ax_spec.legend(frameon=False, fontsize=8.5)

    ax_time.plot(wide_df["time_min"], wide_df["GTP_peak"], "o-", color="#2B6CB0", markersize=4.5, label="GTP_peak (region area)")
    ax_time.plot(wide_df["time_min"], wide_df["GDP_peak"], "s-", color="#C05621", markersize=4.5, label="GDP_peak (region area)")
    ax_time.plot(
        wide_df["time_min"],
        wide_df["GTP_peak"] + wide_df["GDP_peak"],
        "--",
        color="#4A5568",
        linewidth=1.3,
        label="Total area (mass balance)",
    )
    ax_time.set_xlabel("Reaction Time (min)")
    ax_time.set_ylabel("Integrated Peak Area (a.u.)")
    ax_time.set_title("lunaNMR Automated Peak Tracking & Integration")
    ax_time.grid(True, alpha=0.25)
    ax_time.legend(frameon=False, fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out_dir / "series_integration_demo.png", dpi=160)
    return wide_df


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run self-contained 1D reaction series tracking and integration quickstart demo."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=REPO_ROOT / "examples" / "output",
        help="Directory for generated CSV tables and PNG figure.",
    )
    args = parser.parse_args()
    wide_df = run_series_demo(args.out_dir)
    print(wide_df.head(6).to_string(index=False))
    print(f"\nOutputs written to: {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
