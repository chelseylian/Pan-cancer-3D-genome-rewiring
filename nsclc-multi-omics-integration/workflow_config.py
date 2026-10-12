"""Shared paths and parameters for the NSCLC multi-omics workflow."""

from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
MULTIOMICS_ROOT = REPOSITORY_ROOT / "data/pan_cancer_hic_analysis/patient_multi_omics"
RESULT_ROOT = REPOSITORY_ROOT / "results/nsclc-multi-omics-integration"
REFERENCE_ROOT = REPOSITORY_ROOT / "reference"

# Read the patient workflow's result root rather than duplicating its layout.
# This also follows its relative LOOP_RESULT_DIR override, when provided.
import importlib.util

PATIENT_PROJECT_ROOT = REPOSITORY_ROOT / "patient-3d-genome-landscape"
_patient_config = PATIENT_PROJECT_ROOT / "4.loop/workflow_paths.py"
_spec = importlib.util.spec_from_file_location("patient_loop_paths", _patient_config)
if _spec is None or _spec.loader is None:
    raise ImportError(f"Cannot load patient loop paths: {_patient_config}")
_patient_paths = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_patient_paths)
HINT_MASK = (
    _patient_paths.RESULT_ROOT
    / "03_CN_neutral_loops/NSCLC/res_100kb/cancer_level_HiNT_CNV_mask.bed"
)
CIRCOS_ROOT = RESULT_ROOT / "02_circos"
COOL_ROOT = (
    REPOSITORY_ROOT
    / "data/pan_cancer_hic_analysis/3_type_patient/NSCLC/single_sample/cool/cancer"
)
LOOP_RESULT_ROOT = RESULT_ROOT / "00_HiNT_CN_neutral_loops"

ORIGINAL_LOOPS = {
    "Control": (
        MULTIOMICS_ROOT
        / "atac/1.analysis/2.atac_hic/2.loop/NSCLC_control_merged_loops.bedpe"
    ),
    "Cancer": (
        MULTIOMICS_ROOT
        / "atac/1.analysis/2.atac_hic/2.loop/NSCLC _cancer_merged_loops.bedpe"
    ),
}

FILTERED_LOOPS = {
    group: LOOP_RESULT_ROOT / f"NSCLC_{group}_HiNT_CN_neutral_merged_loops.bedpe"
    for group in ORIGINAL_LOOPS
}

TARGETED_LOOP_ANNOTATION = (
    LOOP_RESULT_ROOT / "NSCLC_Cancer_HiNT_CN_neutral_targeted.genes.bed"
)
ASSOCIATED_LOOP_ANNOTATION = (
    LOOP_RESULT_ROOT / "NSCLC_Cancer_HiNT_CN_neutral_associated.genes.bed"
)


def venn_paths():
    """Paths consumed by the shell entry point, in a fixed order."""
    return (
        MULTIOMICS_ROOT / "multi_omics/diff_atac_associated.genes.bed",
        MULTIOMICS_ROOT / "multi_omics/diff_h3k27ac_associated.genes.bed",
        ASSOCIATED_LOOP_ANNOTATION,
        MULTIOMICS_ROOT / "rnaseq/patient_deg_fdr.csv",
        REFERENCE_ROOT / "gtf_new.bed",
        RESULT_ROOT / "04_loop_pair_aware_4omics",
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--venn-paths", action="store_true")
    args = parser.parse_args()
    if args.venn_paths:
        print("\n".join(str(path) for path in venn_paths()))
    else:
        for name in (
            "REPOSITORY_ROOT",
            "MULTIOMICS_ROOT",
            "REFERENCE_ROOT",
            "RESULT_ROOT",
            "HINT_MASK",
            "LOOP_RESULT_ROOT",
            "CIRCOS_ROOT",
        ):
            print(f"{name}={globals()[name]}")
