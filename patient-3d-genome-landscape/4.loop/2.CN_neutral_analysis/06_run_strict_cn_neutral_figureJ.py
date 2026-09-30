#!/usr/bin/env python3
"""Run the canonical HiNT CN-neutral Figure J analysis at 100-kb resolution."""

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
