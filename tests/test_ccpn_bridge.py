# ABOUTME: Tests the CCPNmr AnalysisAssign V3 bridge across SpectrumGroup extraction, NEF/1D/2D series loading,
# ABOUTME: ChemEx CEST profile export, CCPNmr DataTable export, and direct 2D Voigt integration.

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]


@dataclass
class _CcpnPeakRecord:
    position: tuple[float, ...]
    height: float
    volume: float | None = None
    assignments: str = ""
    signalToNoiseRatio: float | None = None


@dataclass
class _CcpnPeakListRecord:
    pid: str
    title: str
    peaks: list[_CcpnPeakRecord] = field(default_factory=list)


@dataclass
class _CcpnSpectrumRecord:
    pid: str
    name: str
    filePath: str | None = None
    noiseLevel: float | None = 3500.0
    isotopeCodes: tuple[str, ...] = ("1H", "15N")
    peakLists: list[_CcpnPeakListRecord] = field(default_factory=list)


@dataclass
class _CcpnSpectrumGroupRecord:
    pid: str
    name: str
    spectra: list[_CcpnSpectrumRecord]
    series: list[float | None] | None = None
    seriesUnits: str | None = "min"


class _CcpnProjectContainer:
    def __init__(self, objects_by_pid: dict[str, object]):
        self._objects = dict(objects_by_pid)
        self.data_tables: dict[str, pd.DataFrame] = {}

    def getByPid(self, pid: str):
        return self._objects.get(pid)

    def newDataTable(self, name: str, data: pd.DataFrame):
        self.data_tables[name] = data.copy()
        return data


def test_extract_from_ccpn_project_and_export_series_and_chemex(tmp_path):
    from ccpn_plugin import (
        export_cest_for_chemex,
        export_series_table,
        extract_timeseries_from_ccpn_project,
    )

    # Simulate a 4-plane CEST SpectrumGroup inside CCPNmr V3: reference (None) + 3 RF offsets in Hz.
    offsets_hz: list[float | None] = [None, -300.0, 0.0, 250.0]
    heights = [1.00e5, 0.98e5, 0.12e5, 0.64e5]

    spectra = []
    objects: dict[str, object] = {}
    for idx, (off, h_val) in enumerate(zip(offsets_hz, heights)):
        pl = _CcpnPeakListRecord(
            pid=f"PL:cest_{idx}.1",
            title="PS2D",
            peaks=[
                _CcpnPeakRecord(
                    position=(8.42, 121.3),
                    height=h_val,
                    volume=2.4 * h_val,
                    assignments="12GlyN",
                )
            ],
        )
        sp = _CcpnSpectrumRecord(
            pid=f"SP:cest_{idx}",
            name="cest_ref" if off is None else f"cest_{int(off)}Hz",
            noiseLevel=3500.0,  # CCPNmr 3.5 * sigma -> noise_sd = 1000.0
            peakLists=[pl],
        )
        objects[pl.pid] = pl
        objects[sp.pid] = sp
        spectra.append(sp)

    sg = _CcpnSpectrumGroupRecord(
        pid="SG:CEST_25Hz",
        name="CEST_25Hz",
        spectra=spectra,
        series=offsets_hz,
        seriesUnits="Hz",
    )
    objects[sg.pid] = sg
    project = _CcpnProjectContainer(objects)

    tidy_df = extract_timeseries_from_ccpn_project(project, "SG:CEST_25Hz")
    assert len(tidy_df) == 4
    assert set(["spectrum_name", "series_value", "noise_sd", "assignment", "height", "volume", "snr"]).issubset(
        tidy_df.columns
    )
    assert tidy_df["noise_sd"].iloc[0] == pytest.approx(1000.0)

    # Export per-residue profile files directly formatted for ChemEx.
    chemex_dir = tmp_path / "chemex_profiles"
    written_files = export_cest_for_chemex(tidy_df, chemex_dir, observable="height")
    assert len(written_files) == 1
    profile_text = written_files[0].read_text(encoding="utf-8")
    assert "NONE" in profile_text
    assert "-300.0" in profile_text or "-300.00" in profile_text

    # Export TSV table and register DataTable inside the CCPNmr V3 project.
    tsv_path = export_series_table(
        tidy_df,
        tmp_path / "series_integrals.tsv",
        ccpn_project=project,
        table_name="LunaNMR_Integrals",
    )
    assert tsv_path.is_file()
    assert "LunaNMR_Integrals" in project.data_tables
    loaded_tsv = pd.read_csv(tsv_path, sep="\t")
    assert len(loaded_tsv) == 4


def test_parse_nef_peak_lists_and_real_1d_series_table(tmp_path):
    from ccpn_plugin import load_ccpn_or_nef_peak_table

    nef_content = """data_nef_series_demo

save_nef_nmr_spectrum_tp_0min
   _nef_nmr_spectrum.sf_category          nef_nmr_spectrum
   _nef_nmr_spectrum.sf_framecode         nef_nmr_spectrum_tp_0min
   loop_
      _nef_peak.index
      _nef_peak.position_1
      _nef_peak.position_2
      _nef_peak.height
      _nef_peak.volume
      _nef_peak.chain_code_1
      _nef_peak.sequence_code_1
      _nef_peak.residue_name_1
      _nef_peak.atom_name_1
      1  8.42  121.3  5000.0   12000.0  A  32  TYR  H_GTP
      2  8.18  119.7  95000.0  228000.0 A  32  TYR  H_GDP
   stop_
save_

save_nef_nmr_spectrum_tp_15min
   _nef_nmr_spectrum.sf_category          nef_nmr_spectrum
   _nef_nmr_spectrum.sf_framecode         nef_nmr_spectrum_tp_15min
   loop_
      _nef_peak.index
      _nef_peak.position_1
      _nef_peak.position_2
      _nef_peak.height
      _nef_peak.volume
      _nef_peak.chain_code_1
      _nef_peak.sequence_code_1
      _nef_peak.residue_name_1
      _nef_peak.atom_name_1
      1  8.42  121.3  52000.0  124800.0 A  32  TYR  H_GTP
      2  8.18  119.7  48000.0  115200.0 A  32  TYR  H_GDP
   stop_
save_
"""
    nef_file = tmp_path / "series.nef"
    nef_file.write_text(nef_content, encoding="utf-8")
    nef_df = load_ccpn_or_nef_peak_table(nef_file)
    assert len(nef_df) == 4
    assert set(nef_df["series_value"]) == {0.0, 15.0}

    real_1d_csv = REPO_ROOT / "data_example" / "1D" / "series_intensity.csv"
    if real_1d_csv.is_file():
        df_1d = load_ccpn_or_nef_peak_table(real_1d_csv, dt_default=2.0)
        assert len(df_1d) == 53 * 2
        assert set(df_1d["assignment"]) == {"peak_1", "peak_2"}


def test_bridge_delegates_to_real_lunanmr_2d_core_integrator():
    spec_0 = REPO_ROOT / "data_example" / "2DHSQC" / "600_T1_0o0.ft"
    spec_1 = REPO_ROOT / "data_example" / "2DHSQC" / "600_T1_0o1.ft"
    peaks_file = REPO_ROOT / "data_example" / "2DHSQC" / "600_assi.txt"
    if not (spec_0.is_file() and spec_1.is_file() and peaks_file.is_file()):
        pytest.skip("2DHSQC example spectra not present")

    from ccpn_plugin import extract_timeseries_from_ccpn_project
    from lunaNMR.utils.file_manager import NMRFileManager

    ref_table = NMRFileManager().load_peak_list(str(peaks_file)).head(4)
    ref_peaks = [
        _CcpnPeakRecord(
            position=(float(row["Position_X"]), float(row["Position_Y"])),
            height=1.0,
            assignments=str(row["Assignment"]),
        )
        for _, row in ref_table.iterrows()
    ]
    ref_pl = _CcpnPeakListRecord(pid="PL:ref.1", title="reference", peaks=ref_peaks)
    sp0 = _CcpnSpectrumRecord(pid="SP:t0", name="600_T1_0o0", filePath=str(spec_0), peakLists=[ref_pl])
    sp1 = _CcpnSpectrumRecord(pid="SP:t1", name="600_T1_0o1", filePath=str(spec_1), peakLists=[])
    sg = _CcpnSpectrumGroupRecord(
        pid="SG:T1_demo",
        name="T1_demo",
        spectra=[sp0, sp1],
        series=[0.0, 100.0],
        seriesUnits="ms",
    )
    project = _CcpnProjectContainer({"PL:ref.1": ref_pl, "SP:t0": sp0, "SP:t1": sp1, "SG:T1_demo": sg})

    quant_df = extract_timeseries_from_ccpn_project(
        project,
        "SG:T1_demo",
        reference_peaklist_pid="PL:ref.1",
        quantify_with_lunanmr=True,
    )
    assert set(quant_df["spectrum_name"]) == {"600_T1_0o0", "600_T1_0o1"}
    assert len(quant_df) >= 6
    assert (quant_df["height"].dropna() > 0).any()
