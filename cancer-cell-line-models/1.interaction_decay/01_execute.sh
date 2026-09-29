#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p output/1.interaction_decay

python3 "${SCRIPT_DIR}/03_visualize_interaction_decay.py" \
  --cool_dir data/pan_cancer_hic_analysis/pan_cancer_cell_line/cool/10kb \
  --mapping data/pan_cancer_hic_analysis/pan_cancer_cell_line/0.analysis/4.interaction_decay/cellline_to_cancer.xlsx \
  --genome hg19 \
  --out_png output/1.interaction_decay/tumor_interaction_decay.png
