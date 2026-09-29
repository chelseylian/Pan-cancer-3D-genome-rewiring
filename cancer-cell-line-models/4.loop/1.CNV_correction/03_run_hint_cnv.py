#!/usr/bin/env python3
"""Run the HiNT Poisson-GAM and BIC-seq2 workflow for 45 cell lines."""

from __future__ import annotations

import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

from workflow_config import REPOSITORY_ROOT, RESULT_ROOT

BASE = RESULT_ROOT
MANIFEST = BASE / "00_input_audit/cell_line_HiNT_input_manifest.tsv"
COVARIATES = BASE / "01_references/hg19/hg19_100kb_covariates.tsv"
RSCRIPT = "Rscript"
GAM_SCRIPT = Path(__file__).resolve().parent / "hint_poisson_gam.R"
BICSEQ_IMAGE = "quay.io/biocontainers/bicseq2-seg:0.7.2--h7b50bb2_6"
CHROMS = [f"chr{i}" for i in range(1, 23)]


def sample_dir(cell_line: str) -> Path:
    return BASE / "02_HiNT_CNV" / cell_line


def prepare(cell_line: str, coverage_path: str) -> None:
    output = sample_dir(cell_line)
    output.mkdir(parents=True, exist_ok=True)
    coverage = pd.read_csv(coverage_path, sep="\t")
    covariates = pd.read_csv(COVARIATES, sep="\t")
    data = covariates.merge(
        coverage,
        on=["chrom", "start", "end"],
        how="left",
        validate="one_to_one",
    )
    data["coverage"] = data["coverage"].fillna(0).astype(float)
    valid = ~(
        data.cutSitesNumber.eq(0)
        & data.gcper.fillna(0).eq(0)
        & data.mapscore.fillna(0).eq(0)
    )
    excluded = data.loc[~valid].copy()
    data = data.loc[valid].copy()
    data["binIndex"] = data.bin_index.astype(int)
    data["rowsum"] = data.coverage
    columns = [
        "chrom",
        "start",
        "end",
        "binIndex",
        "cutSitesNumber",
        "gcper",
        "mapscore",
        "rowsum",
    ]
    regression = output / "regression_input.tsv"
    data[columns].to_csv(regression, sep="\t", index=False)
    excluded.to_csv(output / "excluded_bins.tsv", sep="\t", index=False)
    subprocess.run(
        [
            str(RSCRIPT),
            str(GAM_SCRIPT),
            str(regression),
            str(output / "bias_corrected_bins.tsv"),
            str(output / "poisson_gam.log"),
            str(output / "poisson_gam_diagnostics.pdf"),
        ],
        check=True,
    )
    corrected = pd.read_csv(output / "bias_corrected_bins.tsv", sep="\t")
    bin_dir = output / "bicseq_bins"
    bin_dir.mkdir(exist_ok=True)
    config = output / "bicseq_config.tsv"
    with config.open("w") as handle:
        handle.write("chrom\tsample\n")
        for chrom in CHROMS:
            current = corrected.loc[corrected.chrom.eq(chrom)].copy()
            if current.empty:
                continue
            minimum = float(current.working_residual.min())
            expected = -minimum
            bins = pd.DataFrame(
                {
                    "start": current.start.astype(int),
                    "end": current.end.astype(int) - 1,
                    "obs": current.working_residual - minimum,
                    "expected": expected,
                    "var": current.working_residual,
                }
            )
            path = bin_dir / f"{cell_line}.{chrom}.bin.tsv"
            bins.to_csv(path, sep="\t", index=False)
            handle.write(f"{chrom}\t{path}\n")
    pd.DataFrame(
        [
            {
                "cell_line": cell_line,
                "genome_build": "hg19",
                "resolution": 100000,
                "coverage_path": coverage_path,
                "raw_coverage_sum": float(data.rowsum.sum()),
                "bins_used": len(data),
                "bins_excluded": len(excluded),
                "cnv_method": "HiNT Poisson GAM working residual plus BICseq2",
                "bicseq2_lambda": 3,
                "bicseq2_bootstrap": True,
            }
        ]
    ).to_csv(output / "run_provenance.tsv", sep="\t", index=False)


def segment(cell_line: str) -> None:
    output = sample_dir(cell_line)
    result = output / "hint_bicseq_segments.tsv"
    temp = output / "bicseq_tmp"
    temp.mkdir(exist_ok=True)
    command = [
        "docker",
        "run",
        "--rm",
        "-v",
        f"{REPOSITORY_ROOT}:{REPOSITORY_ROOT}",
        BICSEQ_IMAGE,
        "NBICseq-seg.pl",
        "--lambda=3",
        "--bootstrap",
        f"--tmp={temp}",
        f"--title={cell_line}_100kb_HiNT_CNV",
        f"--fig={output / 'hint_bicseq_profile.png'}",
        str(output / "bicseq_config.tsv"),
        str(result),
    ]
    with (output / "bicseq2.log").open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    if not result.exists() or result.stat().st_size == 0:
        raise RuntimeError(f"BIC-seq2 did not produce {result}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["prepare", "segment", "all"], default="all")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cell-line")
    args = parser.parse_args()
    manifest = pd.read_csv(MANIFEST, sep="\t")
    if args.cell_line:
        manifest = manifest.loc[manifest.cell_line.eq(args.cell_line)]

    def run(record) -> str:
        print(f"[{args.stage}] {record.cell_line}", flush=True)
        if args.stage in ("prepare", "all"):
            prepare(record.cell_line, record.raw_coverage_path)
        if args.stage in ("segment", "all"):
            segment(record.cell_line)
        return record.cell_line

    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = [
            executor.submit(run, row) for row in manifest.itertuples(index=False)
        ]
        for future in as_completed(futures):
            future.result()


if __name__ == "__main__":
    main()
