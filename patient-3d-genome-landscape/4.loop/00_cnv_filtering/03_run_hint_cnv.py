#!/usr/bin/env python3
"""Run the HiNT-CNV GAM and BIC-seq2 workflow from audited row sums.

The row-sum coverage tables were generated from full-depth allValidPairs.  For
each inter-bin contact the original converter increments both contact ends; a
diagonal contact is incremented once.  This is the same one-dimensional raw
coverage that HiNT obtains by summing an unbalanced symmetric contact matrix.
"""

from __future__ import annotations

import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

from workflow_config import ANNOTATION_ROOT, REPOSITORY_ROOT, RESULT_ROOT

ROOT = RESULT_ROOT
RSCRIPT = "Rscript"
BICSEQ_IMAGE = "quay.io/biocontainers/bicseq2-seg:0.7.2--h7b50bb2_6"
CANONICAL = [f"chr{i}" for i in range(1, 23)]

SAMPLES = {
    "NSCLC": {
        "build": "hg19",
        "tumor": ["01", "03", "05", "07", "11"],
        "normal": ["02", "04", "06", "08", "12"],
    },
    "BRCA": {
        "build": "hg19",
        "tumor": [f"cancer{i}" for i in range(1, 6)],
        "normal": ["normal1", "normal2"],
    },
    "LAML": {
        "build": "hg38",
        "tumor": [
            "GSM4604274_629_Hi-C",
            "GSM4604275_170_Hi-C",
            "GSM4604277_773_Hi-C",
            "GSM4604280_018_Hi-C",
            "GSM4604281_160_Hi-C",
            "GSM4604283_1021_Hi-C",
            "GSM4604284_1916_Hi-C",
            "GSM4604285_472_Hi-C",
            "GSM4604286_936_Hi-C",
            "GSM4604287_1360_Hi-C",
            "GSM4604288_168_Hi-C",
            "GSM4604289_027_Hi-C",
        ],
        "normal": [
            "GSM4604271_576_Hi-C",
            "GSM4604272_103_Hi-C",
            "GSM4604273_673_Hi-C",
        ],
    },
}


def coverage_path(cancer: str, sample: str, resolution: int) -> Path:
    label = sample if cancer == "NSCLC" else f"{cancer}_{sample}"
    return ROOT / "01_raw_coverage" / f"{label}_{resolution}bp.tsv"


def sample_dir(cancer: str, sample: str, resolution: int) -> Path:
    return ROOT / "02_HiNT_CNV" / cancer / f"res_{resolution // 1000}kb" / sample


def write_gam_script(regression_path: Path, output_dir: Path) -> Path:
    script = output_dir / "run_hint_poisson_gam.R"
    script.write_text("""suppressPackageStartupMessages(library(mgcv))
args <- commandArgs(trailingOnly = TRUE)
input_file <- args[[1]]
output_file <- args[[2]]
log_file <- args[[3]]
pdf_file <- args[[4]]

data <- read.delim(input_file, check.names = FALSE)
fit <- gam(
    rowsum ~ s(gcper) + s(mapscore) + s(cutSitesNumber),
    data = data,
    family = poisson(link = \"log\")
)

sink(log_file)
print(summary(fit))
sink()

data$expected_coverage <- as.numeric(predict(fit, type = \"response\"))
data$working_residual <- as.numeric(residuals.gam(fit, type = \"working\"))
write.table(
    data,
    file = output_file,
    sep = \"\\t\",
    quote = FALSE,
    row.names = FALSE
)

pdf(pdf_file, width = 8, height = 8, family = \"Helvetica\")
par(mfrow = c(2, 2))
plot(fit)
dev.off()
""")
    return script


def prepare_sample(cancer: str, sample: str, resolution: int) -> Path:
    build = SAMPLES[cancer]["build"]
    output_dir = sample_dir(cancer, sample, resolution)
    output_dir.mkdir(parents=True, exist_ok=True)

    coverage_file = coverage_path(cancer, sample, resolution)
    covariate_file = (
        ROOT
        / "01_references"
        / build
        / f"{build}_{resolution // 1000}kb_covariates.tsv"
    )
    coverage = pd.read_csv(coverage_file, sep="\t")
    covariates = pd.read_csv(covariate_file, sep="\t")
    data = covariates.merge(
        coverage,
        on=["chrom", "start", "end"],
        how="left",
        validate="one_to_one",
    )
    data["coverage"] = data["coverage"].fillna(0).astype(float)
    data = data[data["chrom"].isin(CANONICAL)].copy()

    # This is the exclusion rule in HiNT prepare_regression.getnonzeros().
    valid = ~(
        data["cutSitesNumber"].eq(0)
        & data["gcper"].fillna(0).eq(0)
        & data["mapscore"].fillna(0).eq(0)
    )
    excluded = data.loc[~valid].copy()
    data = data.loc[valid].copy()
    data["binIndex"] = data["bin_index"].astype(int)
    data["rowsum"] = data["coverage"]

    regression = data[
        [
            "chrom",
            "start",
            "end",
            "binIndex",
            "cutSitesNumber",
            "gcper",
            "mapscore",
            "rowsum",
        ]
    ]
    regression_path = output_dir / "regression_input.tsv"
    regression.to_csv(regression_path, sep="\t", index=False)
    excluded.to_csv(output_dir / "excluded_bins.tsv", sep="\t", index=False)

    gam_script = write_gam_script(regression_path, output_dir)
    corrected_path = output_dir / "bias_corrected_bins.tsv"
    subprocess.run(
        [
            str(RSCRIPT),
            str(gam_script),
            str(regression_path),
            str(corrected_path),
            str(output_dir / "poisson_gam.log"),
            str(output_dir / "poisson_gam_diagnostics.pdf"),
        ],
        check=True,
    )

    corrected = pd.read_csv(corrected_path, sep="\t")
    config_path = output_dir / "bicseq_config.tsv"
    bin_dir = output_dir / "bicseq_bins"
    bin_dir.mkdir(exist_ok=True)
    with config_path.open("w") as config:
        config.write("chrom\tsample\n")
        for chrom in CANONICAL:
            chrom_data = corrected[corrected["chrom"] == chrom].copy()
            if chrom_data.empty:
                continue
            minimum = float(chrom_data["working_residual"].min())
            expected = -minimum
            bin_table = pd.DataFrame(
                {
                    "start": chrom_data["start"].astype(int),
                    "end": chrom_data["end"].astype(int) - 1,
                    "obs": chrom_data["working_residual"] - minimum,
                    "expected": expected,
                    "var": chrom_data["working_residual"],
                }
            )
            bin_path = bin_dir / f"{sample}.{chrom}.bin.tsv"
            bin_table.to_csv(bin_path, sep="\t", index=False)
            config.write(f"{chrom}\t{bin_path}\n")

    provenance = pd.DataFrame(
        [
            {
                "cancer_type": cancer,
                "sample_id": sample,
                "sample_role": next(
                    role
                    for role in ("tumor", "normal")
                    if sample in SAMPLES[cancer][role]
                ),
                "genome_build": build,
                "resolution": resolution,
                "coverage_file": str(coverage_file),
                "covariate_file": str(covariate_file),
                "raw_coverage_sum": float(regression["rowsum"].sum()),
                "bins_used": len(regression),
                "bins_excluded": len(excluded),
                "hint_version": "2.2.7",
                "bicseq2_image": BICSEQ_IMAGE,
                "bicseq2_lambda": 3,
                "bicseq2_bootstrap": True,
            }
        ]
    )
    provenance.to_csv(output_dir / "run_provenance.tsv", sep="\t", index=False)
    return config_path


def run_bicseq(cancer: str, sample: str, resolution: int) -> Path:
    output_dir = sample_dir(cancer, sample, resolution)
    config_path = output_dir / "bicseq_config.tsv"
    output_path = output_dir / "hint_bicseq_segments.tsv"
    figure_path = output_dir / "hint_bicseq_profile.png"
    temp_dir = output_dir / "bicseq_tmp"
    temp_dir.mkdir(exist_ok=True)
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
        f"--tmp={temp_dir}",
        f"--title={cancer}_{sample}_{resolution // 1000}kb_HiNT_CNV",
        f"--fig={figure_path}",
        str(config_path),
        str(output_path),
    ]
    log_path = output_dir / "bicseq2.log"
    with log_path.open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    return output_path


def selected_samples(cancer: str | None, sample: str | None):
    cancers = [cancer] if cancer else list(SAMPLES)
    for cancer_name in cancers:
        names = SAMPLES[cancer_name]["tumor"] + SAMPLES[cancer_name]["normal"]
        for sample_name in names:
            if sample is None or sample == sample_name:
                yield cancer_name, sample_name


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cancer", choices=sorted(SAMPLES))
    parser.add_argument("--sample")
    parser.add_argument("--resolution", type=int, choices=(50_000, 100_000))
    parser.add_argument("--stage", choices=("prepare", "segment", "all"), default="all")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    resolutions = [args.resolution] if args.resolution else [50_000, 100_000]
    tasks = [
        (cancer, sample, resolution)
        for resolution in resolutions
        for cancer, sample in selected_samples(args.cancer, args.sample)
    ]

    def process(task):
        cancer, sample, resolution = task
        print(f"[{args.stage}] {cancer} {sample} {resolution // 1000} kb", flush=True)
        if args.stage in ("prepare", "all"):
            prepare_sample(cancer, sample, resolution)
        if args.stage in ("segment", "all"):
            run_bicseq(cancer, sample, resolution)
        return task

    if args.workers == 1:
        for task in tasks:
            process(task)
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            futures = {executor.submit(process, task): task for task in tasks}
            for future in as_completed(futures):
                future.result()


if __name__ == "__main__":
    main()
