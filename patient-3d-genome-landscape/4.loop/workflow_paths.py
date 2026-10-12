"""Paths shared by CNV filtering and the downstream loop analyses.

All paths are relative to the repository. Edit the input roots here when staging
an existing data set; results are written under RESULT_ROOT.
"""

from pathlib import Path
import os

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DATA_ROOT = REPOSITORY_ROOT / "data/pan_cancer_hic_analysis/3_type_patient"
LOOP_ROOT = DATA_ROOT / "0.analysis/3.loop"
ANNOTATION_ROOT = LOOP_ROOT / "3.loop_annotation_gene"
NSCLC_ALLVALIDPAIRS_ROOT = (
    REPOSITORY_ROOT / "data/SMAD4_ELF3_hic/LUSC/single_sample/allValidPair"
)
REFERENCE_ROOT = REPOSITORY_ROOT / "reference"
SOFTWARE_ROOT = REPOSITORY_ROOT / "software"
RNA_ROOT = REPOSITORY_ROOT / "data/tcga_gtex"
# A relative override is useful for checks without touching the main results.
RESULT_ROOT = REPOSITORY_ROOT / os.environ.get(
    "LOOP_RESULT_DIR", "results/patient-3d-genome-landscape/4.loop/HiNT_CNV"
)
LENGTH_ROOT = RESULT_ROOT / "04_loop_length"
INTENSITY_ROOT = RESULT_ROOT / "05_loop_intensity"
LIFTOVER_ROOT = RESULT_ROOT / "06_LAML_hg38_to_hg19_liftover"
CDS_ROOT = RESULT_ROOT / "07_anchor_CDS_regions"
BIOTYPE_ROOT = RESULT_ROOT / "08_direct_loop_biotypes"
SIMILARITY_ROOT = RESULT_ROOT / "09_loop_similarity_hg19_10kb"
CELL_CYCLE_ROOT = BIOTYPE_ROOT  # Correlations use the direct-gene annotation here.
CELL_CYCLE_REFERENCE = (
    Path(__file__).resolve().parent / "resources/Cell_cycle_reference_genes.txt"
)
GENE_SOURCES = {
    "BRCA": REFERENCE_ROOT / "gtf_new.bed",
    "NSCLC": REFERENCE_ROOT / "gtf_new.bed",
    "LAML": REFERENCE_ROOT / "Homo_sapiens.GRCh38.104.gtf",
}
BIOTYPE_GTF = {
    "BRCA": REFERENCE_ROOT / "gencode.v19.annotation.gtf",
    "NSCLC": REFERENCE_ROOT / "gencode.v19.annotation.gtf",
    "LAML": GENE_SOURCES["LAML"],
}
RESOLUTIONS = (50_000, 100_000)
PRIMARY_RESOLUTION = 100_000
HINT_LOG2_RATIO_CUTOFF = 0.3
MINIMUM_SAME_DIRECTION_TUMOR_SUPPORT = 2
