#!/usr/bin/env python3
"""Compatibility entry point for the six-program Figure J specification.

The canonical analysis already excludes Metabolic process and uses Cell cycle,
DNA replication, chromosome segregation, DNA repair, apoptosis, and immune
response. This entry point delegates to that analysis rather than maintaining
a second implementation with conflicting input and output paths.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def main() -> None:
    script = (
        Path(__file__).resolve().parents[1]
        / "1.CNV_correction"
        / "07_run_strict_figure_j.py"
    )
    subprocess.run(
        [sys.executable, str(script), "--resolution", "100000"],
        check=True,
    )


if __name__ == "__main__":
    main()
