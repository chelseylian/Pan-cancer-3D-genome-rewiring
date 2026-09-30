"""Shared paths and settings for the patient HiNT-CNV workflow."""

from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
DATA_ROOT = REPOSITORY_ROOT / "data/pan_cancer_hic_analysis/3_type_patient"
NSCLC_ALLVALIDPAIRS_ROOT = (
    REPOSITORY_ROOT / "data/SMAD4_ELF3_hic/LUSC/single_sample/allValidPair"
)
LOOP_ROOT = DATA_ROOT / "0.analysis/3.loop"
ANNOTATION_ROOT = LOOP_ROOT / "3.loop_annotation_gene"
RESULT_ROOT = REPOSITORY_ROOT / "results/patient-3d-genome-landscape/4.loop/HiNT_CNV"
REFERENCE_ROOT = REPOSITORY_ROOT / "reference"

RESOLUTIONS = (50_000, 100_000)
PRIMARY_RESOLUTION = 100_000
HINT_LOG2_RATIO_CUTOFF = 0.3
MINIMUM_SAME_DIRECTION_TUMOR_SUPPORT = 2
