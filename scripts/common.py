"""Shared helpers: project paths and config loading."""
from pathlib import Path

import yaml

# Project root = parent of the scripts/ folder, so scripts work from any working directory
ROOT = Path(__file__).resolve().parent.parent


def load_config() -> dict:
    with open(ROOT / "config.yaml", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def project_path(relative: str) -> Path:
    """Return an absolute path inside the project and make sure its folder exists."""
    path = ROOT / relative
    path.mkdir(parents=True, exist_ok=True)
    return path
