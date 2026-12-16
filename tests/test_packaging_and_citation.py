# ABOUTME: Verifies repository packaging metadata, CITATION.cff citation record, and gitignore hygiene.
# ABOUTME: Ensures optional extras (ccpn, dev, mcp), console scripts, and demo data rules stay consistent.

import subprocess
import tomllib
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]


def test_citation_cff_cites_lunanmr_software_only():
    citation_path = REPO_ROOT / "CITATION.cff"
    assert citation_path.is_file(), "CITATION.cff must exist at repository root"
    text = citation_path.read_text(encoding="utf-8")
    assert "cff-version: 1.2.0" in text
    assert "type: software" in text
    assert 'version: "1.1.0"' in text
    assert "given-names: Guillaume" in text
    assert "family-names: Mas" in text
    assert "license: MIT" in text
    assert "https://github.com/mas-gu/lunaNMR" in text
    assert "preferred-citation" not in text
    assert "10.1038/s41467-025-60343-x" not in text
    assert "affiliation:" not in text


def test_pyproject_metadata_and_optional_extras():
    config = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    project = config["project"]
    assert project["name"] == "lunaNMR"
    assert any(author.get("name") == "Guillaume Mas" for author in project["authors"])
    assert project["scripts"]["lunanmr"] == "lunaNMR.cli:main"
    assert "Repository" in project.get("urls", {})

    extras = project["optional-dependencies"]
    assert "mcp" in extras
    assert "ccpn" in extras
    assert "dev" in extras
    dev_joined = " ".join(extras["dev"])
    assert "pytest" in dev_joined
    assert "ruff" in dev_joined


def test_gitignore_covers_ruff_bruker_raw_and_allows_demo_data():
    check = lambda rel_path: subprocess.run(
        ["git", "check-ignore", "-q", rel_path],
        cwd=REPO_ROOT,
        capture_output=True,
    ).returncode

    assert check(".ruff_cache/ dummy") == 0 or check(".ruff_cache/") == 0
    assert check("scratch_run/pdata/1/2rr") == 0
    assert check("examples/output/demo.csv") == 0
    assert check("examples/demo_data/sample.ft2") == 1
