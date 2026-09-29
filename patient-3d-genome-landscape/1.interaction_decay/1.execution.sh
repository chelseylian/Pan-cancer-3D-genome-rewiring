#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p results/patient-3d-genome-landscape/1.interaction_decay

python3 "${SCRIPT_DIR}/0.visualization.py" \
  --laml_dir data/pan_cancer_hic_analysis/3_type_patient/LAML/single_sample/cool \
  --nsclc_dir data/pan_cancer_hic_analysis/3_type_patient/NSCLC/single_sample/cool \
  --brca_dir data/pan_cancer_hic_analysis/3_type_patient/BRCA/single_sample/cool \
  --out_png results/patient-3d-genome-landscape/1.interaction_decay/interaction_decay_by_group.pdf \
  --out_csv results/patient-3d-genome-landscape/1.interaction_decay/interaction_decay_by_group_mean.csv \
  --out_sample_csv results/patient-3d-genome-landscape/1.interaction_decay/interaction_decay_by_sample.csv \
  --nproc 16 \
  --laml_genome hg38 --nsclc_genome hg19 --brca_genome hg19 \
  --only_10kb
