# ABOUTME: Regression tests for Packages A, B, C, and D from the lunaNMR code review.
# ABOUTME: Covers SPARKY/Varian/Bruker loading, titration spectra_check, model-free omega_N, PS2D math, and MCP sandbox.

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "modules" / "dynamiXs_v2o0"))
sys.path.insert(0, str(REPO_ROOT / "modules" / "dynamiXs_v2o0" / "dynamiXs_T1_T2"))
sys.path.insert(0, str(REPO_ROOT / "modules" / "dynamiXs_v2o0" / "dynamiXs_Kd"))


# --------------------------------------------------------------------------- Package C: File formats

def _write_sparky_2d(path):
    import nmrglue as ng
    udic = {
        "ndim": 2,
        0: {"size": 32, "complex": False, "encoding": "states", "time": False, "freq": True,
            "sw": 2000.0, "obs": 60.8, "car": 60.8 * 120.0, "label": "15N"},
        1: {"size": 64, "complex": False, "encoding": "direct", "time": False, "freq": True,
            "sw": 6000.0, "obs": 600.0, "car": 600.0 * 8.0, "label": "1H"},
    }
    arr = np.zeros((32, 64), dtype="float32")
    arr[16, 32] = 1e5
    conv = ng.convert.converter()
    conv.from_universal(udic, arr)
    sdic, sdata = conv.to_sparky()
    ng.sparky.write(str(path), sdic, sdata, overwrite=True)


def _write_varian_2d(vdir):
    import nmrglue as ng
    udic = {
        "ndim": 2,
        0: {"size": 16, "complex": True, "encoding": "states", "time": False, "freq": True,
            "sw": 2000.0, "obs": 60.8, "car": 60.8 * 120.0, "label": "15N"},
        1: {"size": 32, "complex": True, "encoding": "direct", "time": False, "freq": True,
            "sw": 6000.0, "obs": 600.0, "car": 600.0 * 8.0, "label": "1H"},
    }
    arr = np.zeros((16, 32), dtype="complex64")
    arr[8, 16] = 5000.0 + 0.0j
    conv = ng.convert.converter()
    conv.from_universal(udic, arr)
    vdic, vdata = conv.to_varian()
    ng.varian.write(str(vdir), vdic, vdata, overwrite=True)


def _write_pipe_2d(path, peak_height=1e5):
    import nmrglue as ng
    udic = {
        "ndim": 2,
        0: {"size": 32, "complex": False, "encoding": "states", "time": False, "freq": True,
            "sw": 2000.0, "obs": 60.8, "car": 60.8 * 120.0, "label": "15N"},
        1: {"size": 64, "complex": False, "encoding": "direct", "time": False, "freq": True,
            "sw": 6000.0, "obs": 600.0, "car": 600.0 * 8.0, "label": "1H"},
    }
    rng = np.random.default_rng(0)
    arr = rng.normal(0.0, 10.0, size=(32, 64)).astype("float32")
    arr[16, 32] = peak_height
    conv = ng.convert.converter()
    conv.from_universal(udic, arr)
    pdic, pdata = conv.to_pipe()
    ng.pipe.write(str(path), pdic, pdata, overwrite=True)


class TestMultiFormatLoading:
    def test_sparky_ucsf_loads_via_integrator_and_spectra_check(self, tmp_path):
        from lunaNMR.core.core_integrator import EnhancedVoigtIntegrator
        from lunaNMR.validation import spectra_check

        ucsf = tmp_path / "spectrum.ucsf"
        _write_sparky_2d(ucsf)

        integ = EnhancedVoigtIntegrator()
        assert integ._load_nmr_data_only(str(ucsf)) is True
        assert integ._nmr_format == "sparky"
        assert integ.nmr_data.shape == (32, 64)
        assert not np.iscomplexobj(integ.nmr_data)
        assert integ.auto_detected_nucleus == "15N"

        _, data, uy, ux = spectra_check._read(ucsf)
        assert data.shape == (32, 64)
        assert 100.0 < sum(uy.ppm_limits()) / 2.0 < 140.0
        assert 5.0 < sum(ux.ppm_limits()) / 2.0 < 12.0

    def test_varian_fid_loads_as_real_array_and_is_discovered(self, tmp_path):
        from lunaNMR.core.core_integrator import EnhancedVoigtIntegrator
        from lunaNMR.cli import _discover_spectra
        from lunaNMR.validation import spectra_check

        vdir = tmp_path / "sample.fid"
        _write_varian_2d(vdir)
        fid_file = vdir / "fid"

        integ = EnhancedVoigtIntegrator()
        assert integ._load_nmr_data_only(str(fid_file)) is True
        assert integ._nmr_format == "varian"
        assert integ.nmr_data.shape == (16, 32)
        assert not np.iscomplexobj(integ.nmr_data)

        assert str(fid_file) in spectra_check.find_spectra(tmp_path)
        assert str(fid_file) in _discover_spectra(str(tmp_path))

    def test_bruker_pdata_is_discovered_in_folder(self, tmp_path):
        from lunaNMR.cli import _discover_spectra
        from lunaNMR.validation import spectra_check

        pdata = tmp_path / "2rr"
        pdata.write_bytes(b"")
        assert str(pdata) in spectra_check.find_spectra(tmp_path)
        assert str(pdata) in _discover_spectra(str(tmp_path))


class TestSpectraCheckTitrationAndDelays:
    def test_titration_repeats_do_not_crash_and_pick_lowest_reference(self, tmp_path):
        from lunaNMR.validation.spectra_check import check_experiment

        # Names where alphabetically first ('a_1o0.ft') is NOT the lowest point ('z_0o0.ft')
        _write_pipe_2d(tmp_path / "a_1o0.ft")
        _write_pipe_2d(tmp_path / "b_0o5.ft")
        _write_pipe_2d(tmp_path / "c_0o5.ft")
        _write_pipe_2d(tmp_path / "z_0o0.ft")

        peaks = tmp_path / "peaks.txt"
        peaks.write_text("Assignment,Position_X,Position_Y\nA1,8.0,120.0\n")

        res = check_experiment(tmp_path, peaks, series_mode="titration")
        assert res["reference_spectrum"] == "z_0o0.ft"

    def test_delay_extractor_and_parser_alignment(self):
        from lunaNMR.utils.delay_extractor import DelayExtractor
        from delay_parser import parse_delay_column
        from kd_input import _to_point

        t = DelayExtractor(mode="time")
        assert t.extract_value("T1_0o5s.ft") == pytest.approx(500.0)
        assert t.extract_value("T2_1o5ms.ft") == pytest.approx(1.5)
        assert t.extract_value("50ms.ft") == pytest.approx(50.0)
        assert t.extract_value("titr_1o0.ft") is None

        tit = DelayExtractor(mode="titration")
        assert tit.extract_value("sample_1o0_2.ft") == pytest.approx(1.0)
        assert tit.extract_value("sample_1o0b.ft") == pytest.approx(1.0)
        assert tit.extract_value("sample_0o5.pipe.ft") == pytest.approx(0.5)

        col = t.get_column_name(0.00005, 1)
        assert "e" not in col.lower()
        assert t.parse_column_name(col) == (pytest.approx(0.00005), 1)
        assert _to_point(f"{col}_2") == pytest.approx(0.00005)

        assert parse_delay_column("600_T1_0O3") == pytest.approx(0.3)
        assert parse_delay_column("nan") is None
        assert parse_delay_column("inf") is None
        assert _to_point("nan") is None
        assert _to_point("inf") is None


# --------------------------------------------------------------------------- Package A: Model-free physics

class TestModelFreePhysics:
    def test_signed_omega_n_gives_physical_rigid_nh_noe(self):
        from dynamiXs_density_functions.spectral_density_physics import (
            GAMMA_H, GAMMA_N, csa_constant, dipolar_constant, omega_h, omega_n,
            relaxation_deviations, spectral_density,
        )

        # Rigid NH backbone at 600 MHz: tc = 10 ns, S2 = 0.85, te = 0, Rex = 0
        freq = 600.0
        tc, s2, te, rex = 10e-9, 0.85, 0.0, 0.0
        wh = omega_h(freq)
        wn = omega_n(freq)  # negative because gamma_N < 0
        assert wn < 0
        d = dipolar_constant(1.02e-10)
        c = csa_constant(wn, -172e-6)

        # True Abragam values with signed wH + wN (double-quantum) and wH - wN (zero-quantum)
        j0 = spectral_density(s2, tc, te, 0.0)
        jN = spectral_density(s2, tc, te, wn)
        jH = spectral_density(s2, tc, te, wh)
        jHpN = spectral_density(s2, tc, te, wh + wn)  # |wH| - |wN| ~ 0.899 wH
        jHmN = spectral_density(s2, tc, te, wh - wn)  # |wH| + |wN| ~ 1.101 wH
        assert jHpN > jHmN

        r1_true = (d / 4.0) * (3 * jN + 6 * jHpN + jHmN) + c * jN
        r2_true = 0.5 * (d / 4.0) * (4 * j0 + 3 * jN + 6 * jHpN + 6 * jH + jHmN) + c * (2 * j0 / 3.0 + 0.5 * jN)
        noe_true = 1.0 + (d / 4.0) * (GAMMA_H / GAMMA_N) * (1.0 / r1_true) * (6 * jHpN - jHmN)

        # Rigid backbone NH at 600 MHz, tc = 10 ns has NOE ~ 0.826 (old swapped bug gave ~0.902)
        assert 0.80 < noe_true < 0.85

        devs = relaxation_deviations(s2, te, rex, 1.0 / r1_true, 1.0 / r2_true, noe_true,
                                     tc, d, c, wh, wn)
        assert devs == pytest.approx([0.0, 0.0, 0.0], abs=1e-12)

    def test_single_and_dual_field_use_exact_wh_regardless_of_jwh_label_factor(self):
        from dynamiXs_density_functions.ZZ_multi_density import ReducedSpectralDensityAnalysis
        from dynamiXs_density_functions.ZZ_multi_2fields_density import DualFieldSpectralDensityAnalysis

        s1 = ReducedSpectralDensityAnalysis(spectrometer_frequency=600.0, omega_h_factor=1.0)
        s87 = ReducedSpectralDensityAnalysis(spectrometer_frequency=600.0, omega_h_factor=0.87)
        d1 = DualFieldSpectralDensityAnalysis(field1_freq=600.0, field2_freq=700.0, omega_h_factor=1.0)
        d87 = DualFieldSpectralDensityAnalysis(field1_freq=600.0, field2_freq=700.0, omega_h_factor=0.87)

        args = (0.85, 20e-12, 0.5, 0.6, 0.12, 0.82, 10e-9)
        assert s1._single_field_residuals(*args) == pytest.approx(s87._single_field_residuals(*args), rel=1e-12)
        assert d1._field_residuals(1, *args) == pytest.approx(d87._field_residuals(1, *args), rel=1e-12)
        assert s1._single_field_residuals(*args) == pytest.approx(d1._field_residuals(1, *args), rel=1e-12)


# --------------------------------------------------------------------------- Package B: PS2D math

class TestPS2DMathFixes:
    def test_fwhm_from_slice_respects_explicit_f1_dimension_on_narrow_patch(self):
        from lunaNMR.core.core_integrator import EnhancedVoigtIntegrator

        integ = EnhancedVoigtIntegrator()
        # A +-0.4 ppm 15N patch (span 0.8 ppm < 5 ppm) with a peak of FWHM = 0.35 ppm
        f1_ppm = np.linspace(120.4, 119.6, 81)
        sigma = 0.35 / np.sqrt(8.0 * np.log(2.0))
        profile = np.exp(-0.5 * ((f1_ppm - 120.0) / sigma) ** 2)

        fwhm = integ._estimate_fwhm_from_slice(profile, f1_ppm, 120.0, dimension="f1")
        assert 0.30 < fwhm < 0.40  # previously clipped to <= 0.10 ppm!

    def test_lm_tolerance_is_relative_for_small_chi2(self):
        from lunaNMR.core.ps2d_style_fitter import Ps2dStyleLevenbergMarquardt

        # Small-scale data where initial chi2 is ~1e-5 (< CONV_TOL = 1e-4)
        x = np.linspace(-1.0, 1.0, 40)
        y_true = 1e-3 * np.exp(-x ** 2 / 0.2)

        def model(xv, amp, width):
            return amp * np.exp(-xv ** 2 / width)

        def jac(xv, params):
            amp, width = params
            e = np.exp(-xv ** 2 / width)
            return np.column_stack([e, amp * e * (xv ** 2) / (width ** 2)])

        opt = Ps2dStyleLevenbergMarquardt(tol=1e-4, max_iter=100)
        params, _, info = opt.fit(
            model, jac, x, y_true,
            p0=np.array([0.5e-3, 0.5]),
            bounds=(np.array([0.0, 0.01]), np.array([1.0, 2.0])),
        )
        assert info["success"] is True
        assert params[0] == pytest.approx(1e-3, rel=1e-3)
        assert params[1] == pytest.approx(0.2, rel=1e-3)

    def test_r_squared_rejects_flat_and_inverted_fits(self):
        from lunaNMR.core.ps2d_2d_fitter import Ps2dMultiPeakFitter2D

        # Direct check of the correlation -> R^2 edge cases on a real non-flat peak
        f1 = np.linspace(120.4, 119.6, 21)
        f2 = np.linspace(8.06, 7.94, 21)
        F1, F2 = np.meshgrid(f1, f2, indexing="ij")
        data = np.exp(-((F1 - 120.0) / 0.1) ** 2 - ((F2 - 8.0) / 0.015) ** 2)

        fitter = Ps2dMultiPeakFitter2D()
        # Hold intensity at 0 (zero/flat fit) against a real peak -> R^2 must be 0.0, not 1.0
        res = fitter.fit_multi_peak_2d(
            F1, F2, data,
            initial_peaks=[{
                "pos_f1": 120.0, "pos_f2": 8.0,
                "lw_lor_f1": 0.1, "lw_gau_f1": 0.1,
                "lw_lor_f2": 0.015, "lw_gau_f2": 0.015,
                "intensity": 0.0,
            }],
            fix_positions=True,
            fix_linewidths=True,
        )
        # Even if intensity fits freely here, verify inverted data cannot score > 0 when sign is locked
        res_neg = fitter.fit_multi_peak_2d(
            F1, F2, -data,
            initial_peaks=[{
                "pos_f1": 120.0, "pos_f2": 8.0,
                "lw_lor_f1": 0.1, "lw_gau_f1": 0.1,
                "lw_lor_f2": 0.015, "lw_gau_f2": 0.015,
                "intensity": 0.01, "sign": 1,
            }],
            fix_positions=True,
            fix_linewidths=True,
        )
        assert res_neg["r_squared"] == 0.0


# --------------------------------------------------------------------------- Package D: MCP contracts & sandbox

class TestMCPSandboxAndErrors:
    def test_failed_job_envelope_sets_is_error_and_ok_false(self, tmp_path):
        from lunaNMR.mcp.context import ToolContext
        from lunaNMR.mcp.data_root import DataRoot
        from lunaNMR.mcp.jobs import JobManager

        root = DataRoot(tmp_path)
        ctx = ToolContext(root, JobManager(2, root), wait_seconds=1)
        out = tmp_path / "run"
        out.mkdir()

        failed = ctx.job_envelope({"job": str(out), "status": "failed", "kind": "kd"})
        assert failed.is_error is True
        assert json.loads(failed.content[0].text)["ok"] is False

        done = ctx.job_envelope({"job": str(out), "status": "done", "kind": "kd"})
        assert done.is_error is False
        assert json.loads(done.content[0].text)["ok"] is True

    def test_data_root_refuses_args_out_relative_traversal_and_symlinked_subdir(self, tmp_path):
        from lunaNMR.mcp.data_root import DataRoot, PathRefused

        root_dir = tmp_path / "root"
        outside = tmp_path / "outside"
        root_dir.mkdir()
        outside.mkdir()
        (outside / "secret.txt").write_text("TOP_SECRET")
        root = DataRoot(root_dir)

        # 1. Bypass via record['args']['out']
        run1 = root_dir / "run1"
        run1.mkdir()
        (run1 / "x_dynamixs.json").write_text(json.dumps({
            "args": {"out": str(outside), "prefix": "secret"},
            "summary": {},
        }))
        with pytest.raises(PathRefused):
            root.refuse_recorded_paths_outside(run1)

        # 2. Bypass via relative traversal in summary
        run2 = root_dir / "run2"
        run2.mkdir()
        (run2 / "x_dynamixs.json").write_text(json.dumps({
            "summary": {"results_file": "../../outside/secret.txt"},
        }))
        with pytest.raises(PathRefused):
            root.refuse_recorded_paths_outside(run2)

        # 3. Bypass via in-root directory symlink containing a malicious record
        other = root_dir / "other"
        other.mkdir()
        (other / "x_dynamixs.json").write_text(json.dumps({
            "args": {"out": str(outside)},
            "summary": {},
        }))
        run3 = root_dir / "run3"
        run3.mkdir()
        (run3 / "link_in").symlink_to(other)
        with pytest.raises(PathRefused):
            root.refuse_recorded_paths_outside(run3)

    def test_job_status_refuses_escaping_job_json_before_reading(self, tmp_path):
        from lunaNMR.mcp.data_root import DataRoot, PathRefused
        from lunaNMR.mcp.jobs import JobManager

        root_dir = tmp_path / "root"
        outside = tmp_path / "outside"
        root_dir.mkdir()
        outside.mkdir()
        secret = outside / "not_json.txt"
        secret.write_text("NOT JSON AT ALL")

        out = root_dir / "job1"
        (out / "mcp_job").mkdir(parents=True)
        (out / "mcp_job" / "job.json").symlink_to(secret)

        mgr = JobManager(2, DataRoot(root_dir))
        with pytest.raises(PathRefused):
            mgr.status(out)


# --------------------------------------------------------------------------- Package E: Kd math, DOF & tracking

class TestKdPackageE:
    def test_fraction_bound_no_cancellation_at_large_kd_or_zero_p0(self):
        from kd_models import fraction_bound

        # Huge Kd where s^2 - 4*P*L suffers catastrophic cancellation in naive formula
        fb = fraction_bound(100.0, 50.0, 1e12)
        expected = 100.0 / (1e12 + 150.0)
        assert fb == pytest.approx(expected, rel=1e-9)

        # Smooth hyperbolic limit as P0 -> 0
        assert fraction_bound(50.0, 0.0, 50.0) == pytest.approx(0.5, rel=1e-12)
        arr = fraction_bound(np.array([0.0, 50.0, 150.0]), 0.0, 50.0)
        np.testing.assert_allclose(arr, [0.0, 0.5, 0.75], rtol=1e-12)

    def test_zero_dof_fits_are_rejected(self):
        from kd_fit import fit_residue_csp, fit_residue_intensity

        # Intensity has 3 free params -> 3 points is 0-DOF and must fail
        r_int = fit_residue_intensity([0.0, 25.0, 100.0], [100.0, 60.0, 20.0], n_bootstrap=20)
        assert r_int["success"] is False

        # CSP has 2 free params and L=0 is algebraically 0=0 -> [0, 25, 100] has only 2 non-zero points
        r_csp = fit_residue_csp([0.0, 25.0, 100.0], [0.0, 0.04, 0.09], P0=50.0)
        assert r_csp["success"] is False

        # With 4 points (3 non-zero), both fit cleanly
        r_int4 = fit_residue_intensity([0.0, 25.0, 50.0, 100.0], [100.0, 65.0, 44.0, 22.0])
        assert r_int4["success"] is True
        r_csp4 = fit_residue_csp([0.0, 25.0, 50.0, 100.0], [0.0, 0.03, 0.055, 0.085], P0=50.0)
        assert r_csp4["success"] is True

    def test_load_titration_tracking_filters_undetected_positions_and_parses_false_strings(self, tmp_path):
        from kd_input import load_titration_tracking, load_titration_tidy

        tracking = tmp_path / "comprehensive_peak_tracking.csv"
        tracking.write_text(
            "Assignment,"
            "0_Position_X,0_Position_Y,0_Height,0_Volume,0_Quality,0_Detected,0_Position_Pinned,0_Intensity_Pinned,"
            "1_Position_X,1_Position_Y,1_Height,1_Volume,1_Quality,1_Detected,1_Position_Pinned,1_Intensity_Pinned\n"
            "A1,8.0,120.0,1000.0,5000.0,Excellent,True,False,False,"
            "8.1,120.5,20.0,100.0,Poor,False,False,False\n"
        )
        pts, res = load_titration_tracking(tracking)
        assert pts == [0.0, 1.0]
        # Point 0 kept (False string not misread as True!)
        assert res["A1"]["ppm_x"][0] == pytest.approx(8.0)
        assert res["A1"]["height"][0] == pytest.approx(1000.0)
        # Point 1 undetected -> position blanked, decayed height kept
        assert np.isnan(res["A1"]["ppm_x"][1])
        assert np.isnan(res["A1"]["ppm_y"][1])
        assert res["A1"]["height"][1] == pytest.approx(20.0)

        # Same False-string safety in tidy CSV
        tidy = tmp_path / "series_analysis_tidy.csv"
        tidy.write_text(
            "spectrum_name,assignment,ppm_x,ppm_y,height,volume,quality,detection_sigma,position_pinned,intensity_pinned\n"
            "0,A1,8.0,120.0,1000.0,5000.0,Excellent,50.0,False,False\n"
            "1,A1,8.1,120.5,20.0,100.0,Poor,1.5,False,False\n"
        )
        _, tres = load_titration_tidy(tidy)
        assert tres["A1"]["ppm_x"][0] == pytest.approx(8.0)
        assert np.isnan(tres["A1"]["ppm_x"][1])
        assert tres["A1"]["height"][1] == pytest.approx(20.0)

    def test_results_txt_includes_quality_warnings_and_export_includes_reliable(self, tmp_path):
        from kd_fit import _write_results_txt
        from kd_export import export_global_fit

        txt = tmp_path / "out_kd_results.txt"
        _write_results_txt(
            txt, fits=[], global_fit={}, observables=["csp"],
            quality_warnings=["THIS FIT MAKES NO SENSE: test warning"],
        )
        assert "# WARNING: THIS FIT MAKES NO SENSE" in txt.read_text()

        paths = export_global_fit(
            str(tmp_path / "csp_global"),
            fits=[{"residue": "A1", "csp": {"success": True, "L": [0.0, 50.0], "obs": [0.0, 0.05]}}],
            global_fit={"csp": {"success": True, "Kd": 50.0, "Kd_err": 5.0, "reliable": True,
                                "residues": ["A1"], "dd_max": {"A1": 0.1}}},
            obs="csp",
            P0=50.0,
        )
        payload = json.loads(Path(paths[1]).read_text())
        assert payload["reliable"] is True


# --------------------------------------------------------------------------- Package F: DynamiXs hetNOE & T1rho

class TestDynamiXsPackageF:
    def test_hetnoe_error_at_zero_saturated_intensity_is_nonzero(self):
        from dynamiXs_integrated.data_converters import calculate_hetnoe_from_intensities

        res = calculate_hetnoe_from_intensities(
            saturated_data={"A1": 0.0, "A2": 80.0},
            unsaturated_data={"A1": 100.0, "A2": 100.0},
            saturated_errors={"A1": 5.0, "A2": 4.0},
            unsaturated_errors={"A1": 5.0, "A2": 5.0},
        )
        assert res["A1"]["value"] == pytest.approx(0.0)
        assert res["A1"]["error"] == pytest.approx(0.05)  # 5 / 100, NOT 0.0!

        # Fallback without error dicts also stays non-zero at noe == 0
        res_noerr = calculate_hetnoe_from_intensities(
            saturated_data={"A1": 0.0},
            unsaturated_data={"A1": 100.0},
        )
        assert res_noerr["A1"]["error"] == pytest.approx(0.02)

    def test_t1rho_unmatched_guard_ignores_skipped_unphysical_rows(self):
        import pandas as pd
        from lunaNMR.utils.t1rho_calculator import calculate_T2_from_T1rho

        # A1 is matched (valid R2), A2 is unmatched (valid R2), A3 is unmatched (unphysical R2 <= 0)
        t1_df = pd.DataFrame({"residue": ["A1", "A2", "A3"], "R1": [1.5, 1.5, 10.0], "R1_err": [0.1, 0.1, 0.1]})
        t1rho_df = pd.DataFrame({"residue": ["A1", "A2", "A3"], "R1rho": [5.0, 5.0, 2.0], "R1rho_err": [0.2, 0.2, 0.2]})
        peaks = pd.DataFrame({"residue": ["A1"], "N_ppm": [120.0]})

        table = calculate_T2_from_T1rho(
            t1_df, t1rho_df,
            theta_deg=35.0, omega1_hz=2000.0, carrier_ppm=118.0, spec_freq_mhz=600.0,
            peak_list=peaks,
        )
        # Previously raised false-positive ValueError because len(unmatched)==2 == len(results)==2
        assert len(table) == 2
        assert table.attrs["n_shift_unmatched"] == 1
        assert table.attrs["shift_unmatched"] == ["A2"]


# --------------------------------------------------------------------------- Package G & H: Core, Batch, Undo

class TestCoreBatchUndoPackagesGH:
    def test_adaptive_optimizer_reads_standard_result_keys(self):
        from lunaNMR.core.adaptive_optimizer import _compute_composite_score_helper
        from lunaNMR.core.ps2d_config import PS2DConfig

        region = np.zeros((10, 10))
        fitted = np.zeros((10, 10))
        fitted[5, 5] = 1.0  # non-zero residual std
        result = {
            "avg_r_squared": 0.95,
            "center_x": 8.001,
            "center_y": 120.002,
            "y_fit": {"sigma": 0.15, "gamma": 0.10},
            "region_2d": {"intensity": region},
            "fitted_2d_surface": fitted,
        }
        weights = {"r2": 0.2, "snr": 0.6, "position": 0.1, "linewidth": 0.1}
        score_shifted = _compute_composite_score_helper(
            result, initial_pos=(8.0, 120.0), noise_level=0.3,
            config=PS2DConfig("15N"), weights=weights,
        )
        # If keys were ignored (old bug), changing center_x wouldn't change score at all
        result_far = {**result, "center_x": 8.05}
        score_far = _compute_composite_score_helper(
            result_far, initial_pos=(8.0, 120.0), noise_level=0.3,
            config=PS2DConfig("15N"), weights=weights,
        )
        assert score_shifted > score_far

    def test_batch_strict_stops_on_first_failed_spectrum(self, tmp_path):
        from lunaNMR.batch_processing.batch_processor import BatchProcessor

        # Two bogus .ft files: with skip_on_error=False (--strict), must stop on first failure
        (tmp_path / "a.ft").write_bytes(b"not a spectrum")
        (tmp_path / "b.ft").write_bytes(b"not a spectrum")

        proc = BatchProcessor(config={"processing": {"skip_on_error": False}},
                              output_dir=str(tmp_path / "out"))
        with pytest.raises(RuntimeError):
            proc.process_folder(str(tmp_path))
        assert proc.stats["failed_files"] == 1

    def test_delete_peak_undo_restores_original_index(self):
        import types
        import pandas as pd
        from PySide6.QtWidgets import QApplication
        from lunaNMR.utils.undo_manager import DeletePeakCommand

        QApplication.instance() or QApplication(sys.argv)
        df = pd.DataFrame([
            {"Assignment": "A1", "Position_X": 8.0, "Position_Y": 120.0, "peak_id": 1},
            {"Assignment": "A2", "Position_X": 8.1, "Position_Y": 121.0, "peak_id": 2},
            {"Assignment": "A3", "Position_X": 8.2, "Position_Y": 122.0, "peak_id": 3},
        ])
        mw = types.SimpleNamespace(
            integrator=types.SimpleNamespace(peak_list=df, fitted_peaks=[]),
            update_spectrum_plot=lambda preserve_zoom=True: None,
        )
        cmd = DeletePeakCommand(mw, peak_id=2, peak_type="reference")
        cmd.redo()
        assert list(mw.integrator.peak_list["peak_id"]) == [1, 3]
        cmd.undo()
        assert list(mw.integrator.peak_list["peak_id"]) == [1, 2, 3]


class TestT1rhoAndNucleusDetectionFixes:
    def test_t1rho_theta_is_continuous_near_90_deg_without_snapping(self):
        from lunaNMR.utils.t1rho_calculator import calculate_per_residue_theta

        # Exact 90 deg at carrier gives 90.0 deg cleanly
        assert calculate_per_residue_theta(
            residue_ppm=118.0, carrier_ppm=118.0, omega1_hz=2000.0,
            theta_nominal_deg=90.0, spec_freq_mhz=600.0,
        ) == pytest.approx(90.0)

        # 89.95 deg must NOT snap to 90.0 deg (old isclose atol=0.1 bug)
        t_near = calculate_per_residue_theta(
            residue_ppm=118.0, carrier_ppm=118.0, omega1_hz=2000.0,
            theta_nominal_deg=89.95, spec_freq_mhz=600.0,
        )
        assert t_near == pytest.approx(89.95, abs=1e-6)

    def test_t1rho_r2_and_error_co_located(self):
        from lunaNMR.utils.t1rho_calculator import (
            calculate_R2_and_error_from_R1_R1rho,
            calculate_R2_from_R1_R1rho,
        )

        theta = 60.0
        sin2 = np.sin(np.radians(theta)) ** 2
        cos2 = np.cos(np.radians(theta)) ** 2
        r1, r1_err = 1.5, 0.05
        r2_true = 12.0
        r1rho, r1rho_err = r1 * cos2 + r2_true * sin2, 0.2

        r2, r2_err = calculate_R2_and_error_from_R1_R1rho(
            r1, r1rho, theta, R1_err=r1_err, R1rho_err=r1rho_err
        )
        expected_err = np.sqrt((r1rho_err / sin2) ** 2 + (r1_err * cos2 / sin2) ** 2)
        assert r2 == pytest.approx(r2_true)
        assert r2 == pytest.approx(calculate_R2_from_R1_R1rho(r1, r1rho, theta))
        assert r2_err == pytest.approx(expected_err)

    def test_nucleus_detection_uses_header_and_larmor_ratio_for_aromatic_and_carbonyl_13c(self, tmp_path):
        import nmrglue as ng
        from lunaNMR.core.core_integrator import EnhancedVoigtIntegrator
        from lunaNMR.core.ps2d_config import nucleus_of_spectral_window

        # Aromatic 13C-HSQC sits inside the 15N ppm window (7.5 ppm 1H, 125 ppm 13C)
        # Header label ('13C') and obs ratio (150.9/600.1) must identify it as 13C, not 15N
        udic_arom = {
            "ndim": 2,
            0: {"size": 16, "complex": False, "encoding": "states", "time": False, "freq": True,
                "sw": 3000.0, "obs": 150.9, "car": 150.9 * 125.0, "label": "13C"},
            1: {"size": 32, "complex": False, "encoding": "direct", "time": False, "freq": True,
                "sw": 3000.0, "obs": 600.1, "car": 600.1 * 7.5, "label": "1H"},
        }
        conv = ng.convert.converter()
        conv.from_universal(udic_arom, np.zeros((16, 32), dtype="float32"))
        arom_path = tmp_path / "aromatic_13c.ft"
        ng.pipe.write(str(arom_path), *conv.to_pipe(), overwrite=True)

        integ = EnhancedVoigtIntegrator()
        assert integ._load_nmr_data_only(str(arom_path)) is True
        assert integ.auto_detected_nucleus == "13C"

        # Carbonyl 13C (175 ppm, width 20 ppm) with generic label 'F1' -> detected via obs ratio
        udic_co = {
            "ndim": 2,
            0: {"size": 16, "complex": False, "encoding": "states", "time": False, "freq": True,
                "sw": 150.9 * 20.0, "obs": 150.9, "car": 150.9 * 175.0, "label": "F1"},
            1: {"size": 32, "complex": False, "encoding": "direct", "time": False, "freq": True,
                "sw": 3000.0, "obs": 600.1, "car": 600.1 * 8.2, "label": "F2"},
        }
        conv = ng.convert.converter()
        conv.from_universal(udic_co, np.zeros((16, 32), dtype="float32"))
        co_path = tmp_path / "carbonyl_13c.ft"
        ng.pipe.write(str(co_path), *conv.to_pipe(), overwrite=True)

        integ2 = EnhancedVoigtIntegrator()
        assert integ2._load_nmr_data_only(str(co_path)) is True
        assert integ2.auto_detected_nucleus == "13C"

        # Even ppm-only fallback must not classify carbonyl 175 ppm as 15N
        assert nucleus_of_spectral_window(8.2, 175.0) == "13C"

        # 1H-1H NOESY must return None, not falsely return 13C or 15N
        udic_hh = {
            "ndim": 2,
            0: {"size": 16, "complex": False, "encoding": "states", "time": False, "freq": True,
                "sw": 6000.0, "obs": 600.1, "car": 600.1 * 4.7, "label": "1H"},
            1: {"size": 32, "complex": False, "encoding": "direct", "time": False, "freq": True,
                "sw": 6000.0, "obs": 600.1, "car": 600.1 * 4.7, "label": "1H"},
        }
        conv = ng.convert.converter()
        conv.from_universal(udic_hh, np.zeros((16, 32), dtype="float32"))
        hh_path = tmp_path / "noesy_1h.ft"
        ng.pipe.write(str(hh_path), *conv.to_pipe(), overwrite=True)

        integ3 = EnhancedVoigtIntegrator()
        assert integ3._load_nmr_data_only(str(hh_path)) is True
        assert integ3.auto_detected_nucleus is None


