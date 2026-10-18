"""Shared reference helpers retained by the final anchor-TSS analysis."""

import hashlib
from pathlib import Path

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.paths import BIOTYPE_GTF


GTF = {"hg19": BIOTYPE_GTF["BRCA"], "hg38": BIOTYPE_GTF["LAML"]}
BUILD = {"NSCLC": "hg19", "BRCA": "hg19", "LAML": "hg38"}


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def merge(regions):
    merged = []
    for chrom, start, end in sorted(set(regions)):
        if not merged or chrom != merged[-1][0] or start > merged[-1][2]:
            merged.append([chrom, start, end])
        else:
            merged[-1][2] = max(merged[-1][2], end)
    return merged


def bp(index, chrom, start, end):
    intervals = index.get(chrom)
    if intervals is None:
        return 0
    right = np.searchsorted(intervals[:, 0], end, side="left")
    left = np.searchsorted(intervals[:, 1], start, side="right")
    return int(
        np.maximum(
            0,
            np.minimum(end, intervals[left:right, 1])
            - np.maximum(start, intervals[left:right, 0]),
        ).sum()
    )
