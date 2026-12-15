#!/usr/bin/env python3
"""Compatibility entry point. The older demo assigned unsupported PMF detectability to oadB.
"""
from pathlib import Path
import runpy

TARGET = Path(__file__).with_name("observation_output_demo_v2.py")
runpy.run_path(str(TARGET), run_name="__main__")
