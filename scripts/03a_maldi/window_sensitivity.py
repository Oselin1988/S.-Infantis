#!/usr/bin/env python3
"""Compatibility entry point for the corrected all-11-gene resolution sweep."""
from pathlib import Path
import runpy
TARGET = Path(__file__).resolve().parents[1] / "04_vulnerability" / "module4_recompute_corrected.py"
runpy.run_path(str(TARGET), run_name="__main__")
