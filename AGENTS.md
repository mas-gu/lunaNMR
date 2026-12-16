# AGENTS.md — driving lunaNMR from an agent

LunaNMR is an NMR peak-analysis and integration suite. Every quantitative fitting and
series-analysis workflow the GUI performs is reachable headlessly, with no display, through
one CLI (interactive visual inspection and overlay figure exports such as
`lunaNMR/gui/dialogs/spectral_inspector.py` — 2D contour PDF export and multi-page peak
1D-trace PDF export via `export_1d_traces_pdf` — live in the Qt dialog layer and can be
called headlessly under `QT_QPA_PLATFORM=offscreen` or via their pure Matplotlib helpers).

```bash
cd lunaNMR
python -m lunaNMR --help          # `lunanmr` also works after `pip install -e .`
```

Run it from the clone or from an editable install of the clone (`pip install -e .`). A
regular `pip install .` leaves `modules/` behind, and `dynamixs`, `kd`, `export kd` and
`integrate-1d` then exit 1 with `error.type` `AnalysisModulesNotFound`: an install problem,
fixed by the editable install, not by other arguments.

## Read these before running anything

| Document | What it is |
|---|---|
| [`docs/CLI_AGENT.md`](docs/CLI_AGENT.md) | **Start here.** The machine contract: subcommand table, `--format json` output shapes, exit codes, input file shapes, and the gotchas that silently corrupt results rather than raising. |
| [`docs/CLI_AGENTS_DEEP/`](docs/CLI_AGENTS_DEEP/) | Long-form runbooks — the phase structure, physical QC bands, and worked end-to-end flows for relaxation (`RELAXATION_*.md`) and affinity/titration (`AFFINITY_*.md`). |
| [`docs/CLI.md`](docs/CLI.md) | The human reference: every subcommand and flag. `--help` is authoritative when they disagree. |

The gotchas are the point. Most failure modes here are **not** exceptions — a wrong peak
list produces zero heights and R²≈0.2 fits that read as noisy data; a mislabelled
concentration unit produces a confident Kd wrong by a constant factor; an unparseable delay
produces a complete relaxation table built on times never measured; a fit pinned on a bound
reports a plausible height at its cluster's healthy R². Each is documented, and each exits 0.

## Before a real run

```bash
python -m lunaNMR diagnose <dataset_root> --format json
```

Read-only, seconds, writes nothing. It checks peak-list registration, capture rate, delay
parsing, hetNOE plane identity and the cross-experiment residue sets — the questions every
later step depends on.

## Conventions

- `--format json` puts one JSON summary object on stdout; all engine output goes to stderr.
- `--dry-run` validates inputs and prints the plan without running.
- Exit codes are listed in `docs/CLI.md` under Global conventions.

## Repository layout

- `lunaNMR/` — the package (`cli.py` is the CLI entry point; `core/` holds the fitting engines; `gui/dialogs/spectral_inspector.py` holds multi-spectrum visual overlay, 2D vector PDF export, and multi-page overlaid 1D trace PDF export).
- `modules/` — the analysis modules (dynamiXs relaxation, Kd titration, 1D integration), kept beside the package and not inside it.
- `docs/` — everything above.

## Tests

```bash
pip install pytest          # the test runner; requirements.txt does not install it
QT_QPA_PLATFORM=offscreen python -m pytest \
    tests/ modules/dynamiXs_v2o0/tests/ modules/integration_1d_v1o0/tests/ -q   # all three test roots, headless
```
