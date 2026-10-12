"""Build-specific references used for direct loop-gene annotation."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_paths import RESULT_ROOT as ROOT, GENE_SOURCES as SOURCE
