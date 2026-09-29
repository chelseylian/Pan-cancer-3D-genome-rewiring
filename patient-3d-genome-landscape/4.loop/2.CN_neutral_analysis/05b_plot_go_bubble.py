#!/usr/bin/env python3
"""Plot the canonical 100-kb HiNT CN-neutral UpSet and GO figures."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def main() -> None:
    script = (
        Path(__file__).resolve().parents[1]
        / "1.CNV_correction"
        / "06_plot_upset_and_go.py"
    )
    subprocess.run(
        [sys.executable, str(script), "--resolution", "100000"],
        check=True,
    )


if __name__ == "__main__":
    main()
