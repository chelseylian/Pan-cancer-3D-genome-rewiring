#!/usr/bin/env python3
"""Extract raw, unbalanced 100-kb contact row sums from hg19 .hic files."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

from workflow_config import (
    EXPECTED_HIC_FILES,
    GENOME_BUILD,
    HIC_ROOT,
    LOOP_ROOT,
    RESOLUTION,
    RESULT_ROOT,
    SOFTWARE_ROOT,
)

BASE = RESULT_ROOT
HIC_DIR = HIC_ROOT
GROUP_FILE = LOOP_ROOT / "cell_group.csv"
JAVA = os.environ.get("JAVA_BIN", "java")
JUICER = os.environ.get(
    "JUICER_TOOLS_JAR",
    str(SOFTWARE_ROOT / "juicer_tools.2.20.00.jar"),
)
RES = RESOLUTION
CHROMS = [f"chr{i}" for i in range(1, 23)]
HG19 = {
    1: 249250621,
    2: 243199373,
    3: 198022430,
    4: 191154276,
    5: 180915260,
    6: 171115067,
    7: 159138663,
    8: 146364022,
    9: 141213431,
    10: 135534747,
    11: 135006516,
    12: 133851895,
    13: 115169878,
    14: 107349540,
    15: 102531392,
    16: 90354753,
    17: 81195210,
    18: 78077248,
    19: 59128983,
    20: 63025520,
    21: 48129895,
    22: 51304566,
}


def norm(x):
    return re.sub(r"[^a-z0-9]", "", str(x).lower())


def load_groups():
    g = pd.read_csv(
        GROUP_FILE, header=None, names=["cell_line", "cancer"], encoding="utf-8-sig"
    )
    g.cell_line = g.cell_line.astype(str).str.strip()
    g.cancer = g.cancer.astype(str).str.strip()
    g["key"] = g.cell_line.map(norm)
    hic = {norm(p.stem): p for p in HIC_DIR.glob("*.hic")}
    g["hic_path"] = g.key.map(hic)
    g["status"] = np.where(g.hic_path.notna(), "matched", "missing_hic")
    return g


def bin_table():
    rows = []
    for c in CHROMS:
        n = HG19[int(c[3:])]
        for s in range(0, n, RES):
            rows.append((c, s, min(s + RES, n)))
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def sample_coverage(row):
    """Return sparse cis endpoint coverage; off-diagonal contacts count at both ends."""
    cov = {}
    diagnostics = {
        "cell_line": row.cell_line,
        "hic_path": str(row.hic_path),
        "records": 0,
        "positive_records": 0,
        "positive_contact_sum": 0.0,
        "failed_chromosomes": [],
    }
    for chrom in CHROMS:
        cmd = [
            JAVA,
            "-Xmx3g",
            "-jar",
            JUICER,
            "dump",
            "observed",
            "NONE",
            str(row.hic_path),
            chrom,
            chrom,
            "BP",
            str(RES),
        ]
        try:
            p = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                bufsize=1,
            )
            for line in p.stdout:
                f = line.split()
                if len(f) < 3:
                    continue
                try:
                    x, y, value = int(f[0]), int(f[1]), float(f[2])
                except ValueError:
                    continue
                if not np.isfinite(value) or value <= 0:
                    continue
                diagnostics["records"] += 1
                diagnostics["positive_records"] += 1
                diagnostics["positive_contact_sum"] += value
                k1, k2 = (chrom, (x // RES) * RES), (chrom, (y // RES) * RES)
                cov[k1] = cov.get(k1, 0.0) + value
                if k2 != k1:
                    cov[k2] = cov.get(k2, 0.0) + value
            stderr = p.stderr.read()
            code = p.wait()
            if code != 0:
                diagnostics["failed_chromosomes"].append(
                    f"{chrom}: exit {code}; {stderr[-300:]}"
                )
        except Exception as exc:
            diagnostics["failed_chromosomes"].append(f"{chrom}: {exc}")
    out = bin_table()
    out["coverage"] = [cov.get((c, s), 0.0) for c, s in zip(out.chrom, out.start)]
    out.to_csv(
        BASE / "01_raw_coverage" / f"{row.cell_line}_100kb.tsv", sep="\t", index=False
    )
    return diagnostics


def main():
    for d in ["00_input_audit", "01_raw_coverage"]:
        (BASE / d).mkdir(parents=True, exist_ok=True)
    hic_files = sorted(HIC_DIR.glob("*.hic"))
    if len(hic_files) != EXPECTED_HIC_FILES:
        raise RuntimeError(
            f"Expected {EXPECTED_HIC_FILES} hg19 .hic files, found "
            f"{len(hic_files)} in {HIC_DIR}"
        )

    groups = load_groups()
    groups["genome_build"] = GENOME_BUILD
    groups.to_csv(
        BASE / "00_input_audit" / "cell_line_hic_manifest.tsv", sep="\t", index=False
    )
    if groups.status.ne("matched").any():
        raise RuntimeError(
            "Some cell lines are missing .hic files; see cell_line_hic_manifest.tsv"
        )
    # The .hic dump is expensive; write one diagnostic row per cell line and run in parallel.
    results = []
    with ThreadPoolExecutor(max_workers=min(4, len(groups))) as ex:
        futures = [
            ex.submit(sample_coverage, row) for row in groups.itertuples(index=False)
        ]
        for f in as_completed(futures):
            result = f.result()
            results.append(result)
            print(result, flush=True)
    pd.DataFrame(results).to_csv(
        BASE / "00_input_audit" / "hic_dump_diagnostics.tsv", sep="\t", index=False
    )
    audit_script = Path(__file__).resolve().parent / "00_audit_inputs.py"
    subprocess.run([sys.executable, str(audit_script)], check=True)
    print("Raw unbalanced Hi-C row sums completed:", BASE / "01_raw_coverage")


if __name__ == "__main__":
    main()
