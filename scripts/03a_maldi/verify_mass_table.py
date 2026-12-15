#!/usr/bin/env python3
"""Compatibility entry point. Use the complete NCP/ACV digest recomputation and its verification report.
"""
from pathlib import Path
import runpy

TARGET = Path(__file__).with_name("module3a_complete_digest.py")
runpy.run_path(str(TARGET), run_name="__main__")
