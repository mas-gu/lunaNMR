# ABOUTME: Verifies the self-contained 1D reaction series integration quickstart demo and flagship README links.
# ABOUTME: Bounds CPU time (so parallel xdist runs do not flake on wall-clock load) and checks outputs and README claims.

import importlib.util
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1]
DEMO_SCRIPT = REPO_ROOT / "examples" / "quickstart_series_integration.py"


def _load_demo_module():
    spec = importlib.util.spec_from_file_location("quickstart_series_integration", DEMO_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_quickstart_series_integration_runs_under_5_cpu_seconds_and_cli_succeeds(tmp_path):
    assert DEMO_SCRIPT.is_file(), "examples/quickstart_series_integration.py must exist"

    demo = _load_demo_module()
    cpu_t0 = time.process_time()
    demo.run_series_demo(tmp_path)
    cpu_elapsed_s = time.process_time() - cpu_t0
    assert cpu_elapsed_s < 5.0, f"Demo exceeded 5 s CPU budget ({cpu_elapsed_s:.2f} s)"

    area_csv = tmp_path / "series_area.csv"
    tidy_csv = tmp_path / "series_tidy.csv"
    figure_png = tmp_path / "series_integration_demo.png"

    assert area_csv.is_file()
    assert tidy_csv.is_file()
    assert figure_png.is_file()
    assert figure_png.stat().st_size > 5_000

    df_area = pd.read_csv(area_csv)
    assert set(["spectrum", "GTP_peak", "GDP_peak"]).issubset(df_area.columns)
    assert len(df_area) == 20
    assert df_area["GTP_peak"].iloc[0] > df_area["GTP_peak"].iloc[-1]
    assert df_area["GDP_peak"].iloc[-1] > df_area["GDP_peak"].iloc[0]
    total_area = df_area["GTP_peak"] + df_area["GDP_peak"]
    rel_spread = (total_area.max() - total_area.min()) / total_area.mean()
    assert rel_spread < 0.08

    cli_dir = tmp_path / "cli_run"
    proc = subprocess.run(
        [sys.executable, str(DEMO_SCRIPT), "--out-dir", str(cli_dir)],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"Demo CLI failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    assert (cli_dir / "series_area.csv").is_file()


def test_readme_is_accurate_and_makes_no_unimplemented_kinetic_nus_or_cest_fitter_claims():
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    assert "CCPNMR_PLUGIN_ARCHITECTURE.md" in readme
    assert "examples/quickstart_series_integration.py" in readme
    assert "ChemEx" in readme
    assert "CITATION.cff" in readme
    assert "@software{lunaNMR" in readme
    assert "10.1038/s41467-025-60343-x" not in readme
    assert "kinetic-NUS" not in readme
    assert "Kinetic-NUS" not in readme
    assert "KINETIC_NUS_MULTIPLEXING" not in readme
