"""
Single source of truth for the marking conventions. Every script that needs to
know which label is which (error checks, CNR calculation) imports from here,
so the label-to-hemisphere mapping cannot drift between scripts again.
"""

# ITK-SNAP label values used when marking
RIGHT_LC = 1
LEFT_LC = 2
PT = 3

# Column name used in results files for each label
LABEL_NAMES = {RIGHT_LC: "Right_LC", LEFT_LC: "Left_LC", PT: "PT"}
VALID_LABELS = set(LABEL_NAMES)

# Expected number of voxels per label on each marked slice
EXPECTED_NVOX = {RIGHT_LC: 5, LEFT_LC: 5, PT: 100}

# Number of contiguous slices that should be marked
N_SLICES = 3
