#!/usr/bin/env python3
"""Remove existing loops whose anchors overlap official-threshold HiNT calls."""

import re
from pathlib import Path

import numpy as np
import pandas as pd

from workflow_config import LOOP_ROOT, RESOLUTION, RESULT_ROOT

ROOT = LOOP_ROOT
BASE = RESULT_ROOT
LOOPDIR = ROOT / "single_loop"
ANNDIR = ROOT / "single_loop_genes_annotation"
GROUP = ROOT / "cell_group.csv"
OUT_LOOP = BASE / "03_CN_neutral_loops"
BIN = RESOLUTION


def norm(x):
    return re.sub(r"[^a-z0-9]", "", str(x).lower())


def loop_key(r):
    a = (str(r.chr1), int(r.x1), int(r.x2), str(r.chr2), int(r.y1), int(r.y2))
    b = (a[3], a[4], a[5], a[0], a[1], a[2])
    return min(a, b)


def intervals(row, c1, c2):
    # Return all 100-kb bins touched by an anchor interval.
    start, end = int(row[c1]), int(row[c2])
    if end <= start:
        end = start + 1
    return {(str(row["chr1"]), b) for b in range((start // BIN) * BIN, end, BIN)}


def read_bedpe(path):
    raw = path.read_text(errors="replace").splitlines()
    header = next(
        (
            x.lstrip("#").split("\t")
            for x in raw
            if x.startswith("#chr1") or x.startswith("chr1\t")
        ),
        None,
    )
    if header is None:
        header = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
    if raw and raw[0].startswith("#chr1"):
        table = pd.read_csv(
            path, sep="\t", skiprows=1, header=None, names=header, engine="python"
        )
    elif raw and raw[0].startswith("chr1\t"):
        table = pd.read_csv(path, sep="\t", header=0, engine="python")
    else:
        table = pd.read_csv(
            path, sep="\t", comment="#", header=None, names=header, engine="python"
        )
    return table, raw, header


def main():
    OUT_LOOP.mkdir(parents=True, exist_ok=True)
    annotations_out = OUT_LOOP / "annotations"
    annotations_out.mkdir(parents=True, exist_ok=True)
    groups = pd.read_csv(
        GROUP, header=None, names=["cell_line", "cancer"], encoding="utf-8-sig"
    )
    groups.cell_line = groups.cell_line.astype(str).str.strip()
    groups["key"] = groups.cell_line.map(norm)
    loop_dirs = {norm(p.name): p for p in LOOPDIR.iterdir() if p.is_dir()}
    rows = []
    for row in groups.itertuples(index=False):
        cell = loop_dirs[row.key].name
        # CNV profiles use the labels from cell_group.csv; loop directories use
        # the original HIC filename convention (e.g. H1hESC vs H1-hESC).
        profile = pd.read_csv(
            BASE / "02_HiNT_CNV" / f"{row.cell_line}_CNV_100kb.tsv", sep="\t"
        )
        altered = set(
            zip(
                profile.loc[profile.cn_state.ne("CN_neutral"), "chrom"].astype(str),
                profile.loc[profile.cn_state.ne("CN_neutral"), "start"].astype(int),
            )
        )
        bedpe_path = LOOPDIR / cell / "merged_loops.bedpe"
        d, raw, header = read_bedpe(bedpe_path)
        keep = []
        for i, r in d.iterrows():
            try:
                touched = intervals(r, "x1", "x2") | {
                    (str(r["chr2"]), b)
                    for b in range(
                        (int(r.y1) // BIN) * BIN,
                        int(r.y2) if int(r.y2) > int(r.y1) else int(r.y1) + 1,
                        BIN,
                    )
                }
            except Exception:
                touched = set()
            keep.append(not bool(touched & altered))
        filtered = d.loc[keep].copy()
        outdir = OUT_LOOP / cell
        outdir.mkdir(parents=True, exist_ok=True)
        with open(outdir / "merged_loops.bedpe", "w") as handle:
            handle.write("#" + "\t".join(header) + "\n")
            filtered.to_csv(handle, sep="\t", index=False, header=False)

        for kind in ("targeted", "associated"):
            src = ANNDIR / f"{cell}_loop_{kind}.genes.bed"
            if not src.exists():
                continue
            ann, _, _ = read_bedpe(src)
            ann_keep = []
            neutral_keys = set()
            for _, r in filtered.iterrows():
                try:
                    neutral_keys.add(loop_key(r))
                except Exception:
                    pass
            for _, r in ann.iterrows():
                try:
                    ann_keep.append(loop_key(r) in neutral_keys)
                except Exception:
                    ann_keep.append(False)
            ann.loc[ann_keep].to_csv(
                annotations_out / f"{cell}_loop_{kind}.genes.bed", sep="\t", index=False
            )
        rows.append(
            {
                "cell_line": cell,
                "cancer": row.cancer,
                "original_loops": len(d),
                "CN_neutral_loops": len(filtered),
                "CNV_associated_loops_removed": int((~np.asarray(keep)).sum()),
                "CN_neutral_fraction": len(filtered) / len(d) if len(d) else np.nan,
                "altered_CNV_bins": len(altered),
            }
        )
    pd.DataFrame(rows).to_csv(
        BASE / "03_CN_neutral_loops" / "loop_filter_summary.tsv", sep="\t", index=False
    )
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
