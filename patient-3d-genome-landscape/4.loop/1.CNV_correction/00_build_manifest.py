#!/usr/bin/env python3
"""Create the audited sample and software manifests for the HiNT-CNV run."""

from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path

import pandas as pd

from importlib.util import module_from_spec, spec_from_file_location

from workflow_config import DATA_ROOT, NSCLC_ALLVALIDPAIRS_ROOT, RESULT_ROOT

ROOT = RESULT_ROOT
RUNNER_PATH = Path(__file__).resolve().parent / "03_run_hint_cnv.py"
SPEC = spec_from_file_location("hint_runner", RUNNER_PATH)
RUNNER = module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(RUNNER)


def allvalidpairs_path(cancer: str, sample: str) -> Path:
    if cancer == "NSCLC":
        return NSCLC_ALLVALIDPAIRS_ROOT / f"{sample}.allValidPairs"
    base = DATA_ROOT / cancer / "single_sample/allvalidpairs"
    if cancer == "BRCA":
        role_dir = "cancer" if sample.startswith("cancer") else "normal"
        return base / role_dir / f"{sample}.bwt2pairs.allValidPairs"
    role_dir = "cancer" if sample in RUNNER.SAMPLES[cancer]["tumor"] else "control"
    return base / role_dir / "fix12col" / f"{sample}.allValidPairs"


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    audit_dir = ROOT / "00_input_audit"
    audit_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for cancer, config in RUNNER.SAMPLES.items():
        for role in ("tumor", "normal"):
            for sample in config[role]:
                source = allvalidpairs_path(cancer, sample)
                coverage_50 = RUNNER.coverage_path(cancer, sample, 50_000)
                coverage_100 = RUNNER.coverage_path(cancer, sample, 100_000)
                rows.append(
                    {
                        "cancer_type": cancer,
                        "sample_id": sample,
                        "role": role,
                        "genome_build": config["build"],
                        "restriction_enzyme": "DpnII",
                        "restriction_motif": "GATC",
                        "allValidPairs_path": str(source),
                        "allValidPairs_exists": source.exists(),
                        "allValidPairs_size_bytes": (
                            source.stat().st_size if source.exists() else None
                        ),
                        "coverage_50kb_path": str(coverage_50),
                        "coverage_50kb_exists": coverage_50.exists(),
                        "coverage_100kb_path": str(coverage_100),
                        "coverage_100kb_exists": coverage_100.exists(),
                        "coverage_definition": "raw unbalanced contact-matrix row sum",
                        "depth_framework": "full-depth allValidPairs",
                    }
                )
    manifest = pd.DataFrame(rows)
    manifest.to_csv(audit_dir / "sample_manifest.tsv", sep="\t", index=False)

    image = subprocess.run(
        ["docker", "image", "inspect", RUNNER.BICSEQ_IMAGE, "--format", "{{.Id}}"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    software = pd.DataFrame(
        [
            {
                "component": "HiNT-Package",
                "version": "2.2.7",
                "source": "PyPI wheel",
                "identifier": "HiNT_Package-2.2.7-py3-none-any.whl",
            },
            {
                "component": "BICseq2-seg",
                "version": "0.7.2",
                "source": RUNNER.BICSEQ_IMAGE,
                "identifier": image,
            },
        ]
    )
    software.to_csv(audit_dir / "software_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
