#!/usr/bin/env python3
"""Convert full-depth allValidPairs into raw 50-kb and 100-kb row sums."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess

import pandas as pd

from workflow_config import DATA_ROOT, NSCLC_ALLVALIDPAIRS_ROOT, RESULT_ROOT

SCRIPT_DIR = Path(__file__).resolve().parent
BASE = RESULT_ROOT
ROOT = DATA_ROOT
BIN = SCRIPT_DIR / "bin/allvalidpairs_to_coverage"
OUT = BASE / "01_raw_coverage"
OUT.mkdir(parents=True, exist_ok=True)


def samples():
    rows = []
    for path in sorted(NSCLC_ALLVALIDPAIRS_ROOT.glob("*.allValidPairs")):
        sample = path.name.replace(".allValidPairs", "")
        rows.append(
            {
                "cancer_type": "NSCLC",
                "sample_id": sample,
                "role": (
                    "tumor" if sample in {"01", "03", "05", "07", "11"} else "normal"
                ),
                "build": "hg19",
                "input_path": str(path),
                "size_bytes": path.stat().st_size,
            }
        )
    for cancer, build, root, normal_label in [
        ("BRCA", "hg19", ROOT / "BRCA/single_sample/allvalidpairs", "normal"),
        ("LAML", "hg38", ROOT / "LAML/single_sample/allvalidpairs", "control"),
    ]:
        for role in ("cancer", normal_label):
            for p in sorted((root / role).glob("**/*.allValidPairs")):
                name = p.name.replace(".bwt2pairs.allValidPairs", "").replace(
                    ".allValidPairs", ""
                )
                rows.append(
                    {
                        "cancer_type": cancer,
                        "sample_id": name,
                        "role": "tumor" if role == "cancer" else "normal",
                        "build": build,
                        "input_path": str(p),
                        "size_bytes": p.stat().st_size,
                    }
                )
    return pd.DataFrame(rows)


def run(row):
    label = (
        row.sample_id
        if row.cancer_type == "NSCLC"
        else f"{row.cancer_type}_{row.sample_id}"
    )
    prefix = OUT / label
    if (prefix.parent / f"{prefix.name}_50000bp.tsv").exists() and (
        prefix.parent / f"{prefix.name}_metadata.tsv"
    ).exists():
        return "cached", str(prefix)
    cmd = [str(BIN), row.input_path, str(prefix), row.build]
    subprocess.run(cmd, check=True)
    return "done", str(prefix)


if __name__ == "__main__":
    d = samples()
    (BASE / "00_input_audit").mkdir(exist_ok=True)
    d.to_csv(BASE / "00_input_audit/sample_manifest.tsv", sep="\t", index=False)
    with ThreadPoolExecutor(max_workers=8) as ex:
        fut = [ex.submit(run, r) for r in d.itertuples(index=False)]
        for x in as_completed(fut):
            print(x.result(), flush=True)
