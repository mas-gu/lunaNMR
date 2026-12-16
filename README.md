# `lunaNMR` — Automated High-Throughput 1D/2D NMR Peak Deconvolution, Series Integration & Dynamics Suite

[![Python](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://python.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![CCPNmr V3](https://img.shields.io/badge/CCPNmr-V3.4.5%2B%20%7C%20V3.5-teal.svg)](docs/CCPNMR_PLUGIN_ARCHITECTURE.md)
[![Platform](https://img.shields.io/badge/platform-Windows%20%7C%20macOS%20%7C%20Linux-lightgrey.svg)](https://github.com/mas-gu/lunaNMR)

`lunaNMR` is an automated 1D and 2D biomolecular NMR peak detection, simultaneous 2D Voigt multi-peak deconvolution (`PS2D`), and series-integration suite built for quantitative **`in-cyclo NMR`** reaction time-courses, ligand binding titrations ($K_d$), CEST / chemical-exchange plane quantification, and multi-field protein relaxation dynamics. It bridges directly into **CCPNmr AnalysisAssign V3**, includes built-in **$K_d$** and **DynamiXs** ($T_1$, $T_2$, $T_{1\rho}$, $^{13}\text{CH}_3$ methyl-$T_2$, hetNOE, spectral density, Lipari-Szabo model-free) fitting engines, and exports calibrated intensities and 1-$\sigma$ noise uncertainties ready for **[ChemEx](https://github.com/gbouvignies/ChemEx)** and downstream kinetic/MCMC modelling pipelines.

🌐 **[Documentation & Landing Page →](https://mas-gu.github.io/lunaNMR/)** | 🔌 **[CCPNmr V3 Plugin Architecture →](docs/CCPNMR_PLUGIN_ARCHITECTURE.md)** | 📖 **[Headless CLI Reference →](docs/CLI.md)**

---

## Quantitative NMR Workflow

```mermaid
flowchart LR
    A["Bruker / NMRPipe / SPARKY<br/>or CCPNmr V3 SpectrumGroup"] --> B["lunaNMR Peak Tracking & Deconvolution<br/>(2D Simultaneous PS2D Voigt + 1D Region Sum)"]
    B --> C["Built-in DynamiXs Relaxation<br/>& Global Kd Titration Engines"]
    B --> D["Direct Export to ChemEx (.out),<br/>CCPNmr DataTables & Kinetic Pipelines"]
```

```
[Bruker / NMRPipe / SPARKY / CCPNmr V3 SpectrumGroup]
                         │
                         ▼
[lunaNMR Automated Peak Tracking, 2D PS2D Voigt Deconvolution & 1D Series Integration]
            │                                            │
            ▼                                            ▼
[Built-in DynamiXs (T1/T2/T1ρ/Methyl-T2/Model-Free)   [Calibrated Intensity & Noise Tables for
 & Global/Per-Residue Kd Titration Fitting]            ChemEx (CEST/CPMG) & Kinetic/MCMC Scripts]
```

---

## Quickstart (Editable Install, 1D Series Demo & CCPNmr V3 Setup)

```bash
git clone https://github.com/mas-gu/lunaNMR.git && cd lunaNMR
pip install -e ".[dev,ccpn]"                                  # editable install (keeps sibling modules/ active)
python3 examples/quickstart_series_integration.py             # <1 s 1D reaction time-series integration -> CSV + plot
```

```python
from ccpn_plugin import export_cest_for_chemex, extract_timeseries_from_ccpn_project

tidy_df = extract_timeseries_from_ccpn_project(ccpn_project=project, spectrum_group_pid="SG:CEST_25Hz")
export_cest_for_chemex(tidy_df, output_dir="exports/chemex_25Hz", observable="height")
```

- **CCPNmr AnalysisAssign V3 Plugin & Macro Bridge:** See **[docs/CCPNMR_PLUGIN_ARCHITECTURE.md](docs/CCPNMR_PLUGIN_ARCHITECTURE.md)** to link the docked `LunaNMR Peak Fitting` plugin (`~/.ccpn/plugins/lunanmr_ps2d`) or run `ccpn_plugin.lunanmr_ccpn_bridge` on open `SpectrumGroup` / NEF tables.
- **Interactive PySide6/Qt6 GUI & Verifier:** Run `python3 lunaNMR/validation/verify_installation.py` and launch the desktop suite with `python3 launch_lunaNMR.py` (requires **numba** and **PySide6**).
- **Important install note:** Run `lunaNMR` from its clone, or install the clone in editable mode (`pip install -e .`). A regular `pip install .` is not supported: it copies the `lunaNMR` package without the `modules/` folder beside it, where DynamiXs, Kd / titration, and 1D integration live. Full details: **[docs/INSTALLATION.md](docs/INSTALLATION.md)**.

---

## Core Capabilities

- **Simultaneous 2D Multi-Peak Voigt Deconvolution (`PS2D`)**: Agglomerative linewidth-metric overlap clustering automatically routes crowded 2D cross-peaks ($^{15}\text{N}$-HSQC/TROSY, $^{13}\text{C}$-methyl HMQC) to staged 2D Levenberg-Marquardt Voigt fitting with parameter normalization and analytical Jacobians (~2.7× parallel speedup).
- **1D & 2D Reaction Time-Series Integration (`in-cyclo NMR` & CEST)**: Competitive linewidth-bounded 1D peak tracking (`modules/integration_1d_v1o0`, Bruker `NS`/`RG` scaling, segmented-MAD noise, conserved region-sum integration) and 2D cascade/reference series tracking (`series_analysis_tidy.csv`, `peak_intensity_matrix.csv`, `peak_volume_matrix.csv`) for downstream kinetic/MCMC scripts and **[ChemEx](https://github.com/gbouvignies/ChemEx)** CEST/CPMG exchange fitting.
- **CCPNmr AnalysisAssign V3 Interoperability** ([docs/CCPNMR_PLUGIN_ARCHITECTURE.md](docs/CCPNMR_PLUGIN_ARCHITECTURE.md)): Quantifies 1D ($^{31}\text{P}$ / $^1\text{H}$) and 2D `SpectrumGroup` series without requiring full 3D backbone assignments, converts CCPNmr's `noiseLevel / 3.5` contour floor to 1-$\sigma$ noise uncertainties, reads NEF and PeakList exports, and writes ChemEx `.out` profiles and CCPNmr `DataTable` summaries.
- **Multi-Field Relaxation Dynamics (`DynamiXs`)**: $T_1$, $T_2$, per-residue tilt-corrected $T_{1\rho} \to R_2$, Tugarinov-Kay bi-exponential $^{13}\text{CH}_3$ methyl-$T_2$ (fitted in the non-degenerate $(A, T_{2,\text{avg}}, \Delta T_2)$ basis), $^{15}\text{N}$ hetNOE, reduced spectral density mapping, and Lipari-Szabo model-free analysis.
- **Binding Affinity ($K_d$ / Titration)**: Cancellation-free quadratic 1:1 CSP isotherms and plateau-aware intensity-decay global shared-$K_d$ fitting with residual-bootstrap cross-checks.
- **Rigorous Fit Diagnostics & Visual Inspection**: Every 2D fit reports bound-pinning flags (`position_pinned`, `intensity_pinned`) and `detection_sigma` alongside $R^2$ so downstream models distinguish true decay to zero from bound-clamped cluster artefacts; `SpectralInspector` exports publication-ready vector 2D contour and multi-page overlaid 1D trace PDFs.

---

## Interface & Deconvolution Previews

<div align="center">
 LunaNMR main workspace <br>
  <img width="776" height="494" alt="luna_interface" src="https://github.com/user-attachments/assets/21e991e3-e622-4e60-8d32-c3b6ccd6d365" />
</div>

<div align="center">
 Multi-spectrum series integration <br>
<img width="405" height="494" alt="serie_integration" src="https://github.com/user-attachments/assets/1b71dcea-e2a6-46d8-ad68-e29f8049ef71" />
</div>

<div align="center">
 Individual-peak Voigt fitting vs volume integration <br>
<img width="776" height="494" alt="individualpeak" src="https://github.com/user-attachments/assets/899ef2f6-3f1c-42aa-87c4-3b4b3702de66" />
</div>

<div align="center">
 Simultaneous 2D multi-peak deconvolution vs volume integration <br>
<img width="776" height="494" alt="multipeaks" src="https://github.com/user-attachments/assets/163800b4-081c-42e3-988f-ad015242c306" />
</div>

---

## Headless CLI & MCP Server (Scriptable & Agent-Ready)

Every quantitative workflow is scriptable headlessly via `python -m lunaNMR` (or `lunanmr` after `pip install -e .`), emitting deterministic JSON envelopes (`--format json`) and pre-flight validation (`--dry-run`):

| Subcommand | Capability |
|---|---|
| `diagnose` | Read-only pre-flight: peak-list registration offset, capture rate, delay parsing, hetNOE plane identity, residue intersection |
| `series` | Automated multi-spectrum time-course, relaxation, CEST, or titration tracking (`series_analysis_tidy.csv` + matrices) |
| `dynamixs t1t2` / `methyl-t2` / `t1rho` / `hetnoe` / `density` / `modelfree` | Multi-field relaxation & Lipari-Szabo model-free dynamics |
| `kd`, `export kd` | Global and per-residue $K_d$ titration fitting (CSP & intensity) and vector PDF reports |
| `integrate-1d` | 1D time-series peak integration across Bruker TopSpin (`1r`) and NMRPipe (`ft1`) folders |
| `peaks shift` | Rigid 1H / indirect peak-list registration correction |
| `project build` / `inventory` / `export` / `remove` | Self-contained `.lunaNMR` project bundle management |
| `batch` | Folder-wide threshold detection and 2D PS2D Voigt fitting |

- **CLI & Agent References:** Start with **[AGENTS.md](AGENTS.md)**, **[docs/CLI.md](docs/CLI.md)**, **[docs/CLI_AGENT.md](docs/CLI_AGENT.md)**, and the domain runbooks in **[docs/CLI_AGENTS_DEEP/](docs/CLI_AGENTS_DEEP/)**.
- **Optional MCP Server (Python 3.10+):** `pip install -e ".[mcp]" && lunanmr-mcp --check` exposes 19 sandboxed tools confined to a data root — see **[docs/MCP.md](docs/MCP.md)**.

---

## Repository Layout

```
lunaNMR/
├── launch_lunaNMR.py              # PySide6/Qt6 desktop launcher
├── lunaNMR/
│   ├── cli.py / __main__.py       # Headless CLI (python -m lunaNMR / lunanmr)
│   ├── core/                      # PS2D 2D Voigt deconvolver, detector, parallel cluster engine
│   ├── processors/                # Single- and multi-spectrum tracking workflows
│   ├── gui/                       # Qt6 main window, Multi-Spectrum Overlay & Spectral Inspector
│   ├── mcp/                       # Optional Model Context Protocol server (lunanmr-mcp)
│   ├── utils/ & validation/       # Noise/quality rules, .lunaNMR bundles, `diagnose` pre-flight
├── ccpn_plugin/
│   └── lunanmr_ccpn_bridge.py     # CCPNmr AnalysisAssign V3 SpectrumGroup / NEF / ChemEx bridge
├── modules/
│   ├── dynamiXs_v2o0/             # Multi-field relaxation dynamics & Kd titration engines
│   └── integration_1d_v1o0/       # Standalone 1D reaction series integrator
├── examples/
│   └── quickstart_series_integration.py  # <1 s 1D reaction time-series integration demo
├── docs/                          # Architecture, CCPNmr plugin, CLI & algorithm guides
└── CITATION.cff                   # Software & methodology citation metadata
```

---

## Testing

```bash
pip install -e ".[dev]"
QT_QPA_PLATFORM=offscreen python -m pytest \
    tests/ modules/dynamiXs_v2o0/tests/ modules/integration_1d_v1o0/tests/ -q
```

---

## Citation

If you use `lunaNMR` in your research, please cite the software ([CITATION.cff](CITATION.cff)) and the associated methodology article:

> Mas, G. & Hiller, S. Mechanism of ATP hydrolysis in the Hsp70 BiP nucleotide-binding domain. *Nature Communications* **16**, 5086 (2025). https://doi.org/10.1038/s41467-025-60343-x

```bibtex
@article{MasHiller2025,
  title   = {Mechanism of {ATP} hydrolysis in the {Hsp70} {BiP} nucleotide-binding domain},
  author  = {Mas, Guillaume and Hiller, Sebastian},
  journal = {Nature Communications},
  volume  = {16},
  pages   = {5086},
  year    = {2025},
  doi     = {10.1038/s41467-025-60343-x}
}
```

## License

MIT — see [LICENSE](LICENSE).
