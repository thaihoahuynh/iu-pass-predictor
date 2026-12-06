"""Load config.yaml and expose project paths."""
from __future__ import annotations

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
MANIFEST = ROOT / "data" / "manifest.csv"
TABLES_DIR = ROOT / "outputs" / "tables"
FIGURES_DIR = ROOT / "outputs" / "figures"

# Physical constants (WGS-84 / EGM-96 values used by SGP4 wgs72 are close enough here)
MU_EARTH = 398600.4418      # km^3/s^2
R_EARTH = 6378.137          # km, WGS-84 equatorial radius
C_LIGHT = 299792.458        # km/s


def load_config(path: Path | str = ROOT / "config.yaml") -> dict:
    with open(path, encoding="utf-8") as f:
        return yaml.safe_load(f)
