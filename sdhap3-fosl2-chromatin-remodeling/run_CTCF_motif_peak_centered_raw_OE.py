#!/usr/bin/env python3
"""
Reproducible entry point for the CTCF-motif-centered raw Hi-C O/E figure.

The workflow is:
    FIMO CTCF motif BED
        -> CTCF motif filtering against ATAC/FOSL2 gained regions
        -> 10-kb site preparation and motif/peak centering
        -> raw Hi-C depth normalization and distance-dependent expected
        -> control, SDHAP3-OE, and OE-minus-control aggregate O/E matrices
        -> PDF/PNG figure and tabular outputs

The detailed analysis functions are kept in the original analysis module
``ctcf_motif_centered_raw_oe_analysis.py``. This script provides a reproducible
single-command entry point without duplicating that long implementation.
All paths used to locate the analysis module are relative to this script.
"""

from __future__ import annotations

import runpy
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
ANALYSIS_SCRIPT = SCRIPT_DIR / "ctcf_motif_centered_raw_oe_analysis.py"


def main() -> None:
    """Run the complete CTCF motif-to-figure workflow."""
    if not ANALYSIS_SCRIPT.is_file():
        raise FileNotFoundError(f"Analysis script not found: {ANALYSIS_SCRIPT}")

    # The source module contains the complete motif filtering, Hi-C extraction,
    # aggregation, and plotting workflow.  run_path executes it as a script,
    # preserving its existing input/output definitions and figure names.
    runpy.run_path(str(ANALYSIS_SCRIPT), run_name="__main__")


if __name__ == "__main__":
    main()
