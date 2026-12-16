# `lunaNMR` Plugin & Python Bridge for CCPNmr AnalysisAssign V3

## Overview
To make automated 2D multi-peak Voigt deconvolution and 1D/2D series integration seamlessly accessible to the biomolecular NMR community, `lunaNMR` integrates directly with **CCPNmr AnalysisAssign V3** (verified against CCPNmr 3.4.5+ and 3.5) across two complementary layers:

1. **Interactive Docked GUI Plugin (`LunaNMR Peak Fitting`, `~/.ccpn/plugins/lunanmr_ps2d`):** Brings `lunaNMR`'s 2D simultaneous PS2D Voigt multi-peak deconvolution and 1D series region-sum integration directly inside the CCPNmr V3 workspace with 2D contour, 3D surface, and series curve inspection.
2. **Scriptable Python / Macro Bridge ([`ccpn_plugin/lunanmr_ccpn_bridge.py`](../ccpn_plugin/lunanmr_ccpn_bridge.py)):** Extracts integrated peak intensities, volumes, positions, and calibrated S/N from open CCPNmr V3 `SpectrumGroup` objects or exported NEF / TSV peak tables, and exports clean tables directly for **ChemEx** (CEST / CPMG exchange fitting), **DynamiXs** (multi-field relaxation & model-free), **$K_d$ titration** fitting, and downstream time-course kinetic analysis pipelines.

## Key Capabilities Inside CCPNmr V3
1. **Direct `SpectrumGroup` Series Quantitation:** Reads 1D ($^{31}\text{P}$ / $^1\text{H}$ reaction or metabolite) and 2D ($[^{15}\text{N}, ^1\text{H}]$-TROSY/HSQC or $^{13}\text{C}$-methyl HMQC) time-course, relaxation, CEST, or titration `SpectrumGroup` objects directly from an open CCPNmr V3 project—requiring **no full 3D backbone assignment** to track state-resolved cross-peaks.
2. **CCPNmr V3 Unit & Noise-Floor Guards:** Automatically converts CCPNmr V3's contour-base noise convention (`Spectrum.noiseLevel = 3.5 * sigma`, `CCPN_NOISE_LEVEL_SIGMAS = 3.5`) into true 1-$\sigma$ noise uncertainties (`noise_sd`) and calibrated S/N.
3. **Direct ChemEx CEST / Exchange Profile Export:** Converts `lunaNMR`-deconvolved saturation-offset plane intensities and per-plane noise uncertainties directly into per-residue `.out` profile files (`NONE` for reference planes, RF offsets in Hz for irradiated planes) ready for **[ChemEx](https://github.com/gbouvignies/ChemEx)**.
4. **CCPNmr DataTable & NEF / TSV Interoperability:** Writes integrated peak-series tables directly back to CCPNmr V3 `DataTable` objects (`project.newDataTable`) as well as tidy TSV/CSV tables for external kinetic, Bayesian/MCMC, or relaxation workflows.

---

## Installation into CCPNmr AnalysisAssign V3

### 1. Editable `lunaNMR` Checkout (Required for Standalone & Macro Workflows)
Clone `lunaNMR` and install it in editable mode so `lunaNMR`, `ccpn_plugin`, and the sibling `modules/` analysis engines are importable:

```bash
git clone https://github.com/mas-gu/lunaNMR.git
cd lunaNMR
pip install -e ".[ccpn]"
```

*(Note: A regular `pip install .` is not supported because it leaves the `modules/` analysis folder behind; always run from the clone or an editable install `pip install -e .`.)*

### 2. Docked CCPNmr V3 User Plugin (`~/.ccpn/plugins/lunanmr_ps2d`)
Link the `LunaNMR Peak Fitting` user plugin directory (`lunanmr_ps2d`, descriptor entry point `lunanmr_ps2d.plugin:LunaPS2DPlugin`) into CCPNmr V3's sanctioned user plugin folder:

```bash
mkdir -p ~/.ccpn/plugins
ln -s /path/to/lunanmr_ps2d ~/.ccpn/plugins/lunanmr_ps2d
```

Restart CCPNmr AnalysisAssign V3 (3.4.5+ or 3.5) and open **Plugins ▸ User Plugins ▸ LunaNMR Peak Fitting…**:
- Fitted 2D simultaneous Voigt peaks are written to per-spectrum `PS2D` peak lists (with namespaced `lunanmr_ps2d` quality and linewidth diagnostics) and collected in `PS2D_<SpectrumGroup>`.
- Fitted 1D series integrals are written to `PS1D` peak lists.
- Exporting with the **lunaNMR** preset writes `series_analysis_tidy.csv` and `peak_intensity_matrix.csv` / `peak_volume_matrix.csv`, which `python -m lunaNMR kd`, `python -m lunaNMR dynamixs t1t2`, ChemEx exporters, and external kinetic pipelines ingest directly.

### 3. Running the Python Bridge Inside CCPNmr V3 (Python Console / Macro)
CCPNmr AnalysisAssign V3 ships its own bundled Python environment. Run `ccpn_plugin` inside an open CCPNmr V3 session (**Macro ▸ Run Python Script…** or the Python Console, shortcut `py`):

```python
import sys
from pathlib import Path

LUNANMR_ROOT = Path("/path/to/lunaNMR")
if str(LUNANMR_ROOT) not in sys.path:
    sys.path.insert(0, str(LUNANMR_ROOT))

from ccpn_plugin import (
    export_cest_for_chemex,
    export_series_table,
    extract_timeseries_from_ccpn_project,
)

# 1. Extract fitted PS2D/PS1D peak intensities, volumes, and 1-sigma noise from a SpectrumGroup
tidy_df = extract_timeseries_from_ccpn_project(
    ccpn_project=project,
    spectrum_group_pid="SG:CEST_25Hz",
)

# 2. Export per-residue profiles (.out) directly for ChemEx
export_cest_for_chemex(tidy_df, LUNANMR_ROOT / "exports" / "chemex_25Hz", observable="height")

# 3. Export tidy series table for kinetic / relaxation scripts and register a CCPNmr DataTable
export_series_table(
    tidy_df,
    output_path=LUNANMR_ROOT / "exports" / "series_integrals.tsv",
    ccpn_project=project,
    table_name="LunaNMR_Series_Integrals",
)
```

---

## Standalone NEF / CCPNmr TSV Workflow (No CCPNmr Runtime Required)
Any peak table exported from CCPNmr V3 in **NEF** (`.nef`) or **PeakList TSV/CSV** format can be loaded headlessly outside CCPNmr V3:

```python
from ccpn_plugin import export_series_table, load_ccpn_or_nef_peak_table

tidy_df = load_ccpn_or_nef_peak_table("exported_series.nef")
export_series_table(tidy_df, "series_integrals.tsv")
```
