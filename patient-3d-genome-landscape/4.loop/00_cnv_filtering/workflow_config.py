"""Shared configuration for the HiNT CNV steps."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_paths import (
    REPOSITORY_ROOT,
    DATA_ROOT,
    NSCLC_ALLVALIDPAIRS_ROOT,
    LOOP_ROOT,
    ANNOTATION_ROOT,
    RESULT_ROOT,
    REFERENCE_ROOT,
    RESOLUTIONS,
    PRIMARY_RESOLUTION,
    HINT_LOG2_RATIO_CUTOFF,
    MINIMUM_SAME_DIRECTION_TUMOR_SUPPORT,
)
