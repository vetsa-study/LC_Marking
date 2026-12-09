"""
This script performs error checks on LC markings. It takes the LC mask and
tests the following rules:
1. Only labels 1-3 are used, and every label is present
2. Labels are marked on 3 contiguous slices, the same slices for every label
3. Label 1 = right LC, Label 2 = left LC (judged in RAS+ space using the
   image's orientation, so it works regardless of how the image is stored)
4. PT is equidistant from each LC ROI (if odd number of voxels, draw one voxel
    closer to left LC ROI)
5. PT begins 6 voxels ventral to the most ventral LC ROI
6. LC ROIs contain 5 voxels, PT contains 100 voxels

Errors are logged at ERROR level; the function returns the number of errors.
"""

import os, sys
import numpy as np
import logging
from utils.create_logger import create_logger, close_logger
from utils.load_img_data import get_data, load_img_and_mask
from utils.labels import RIGHT_LC, LEFT_LC, PT, LABEL_NAMES, VALID_LABELS, EXPECTED_NVOX, N_SLICES


def get_voxel_coords(dat, label):
    """Get voxel coordinates of a given ROI label"""
    return np.where(dat == label)


def check_labels_present(mask_data):
    """Check that labels 1-3 are all present and no other labels are used."""
    logger = logging.getLogger(__name__)
    error_status = 0
    found = set(np.unique(mask_data).astype(int)) - {0}
    for label in sorted(VALID_LABELS - found):
        logger.error("Label {} ({}) is missing from the mask!".format(label, LABEL_NAMES[label]))
        error_status += 1
    extra = sorted(found - VALID_LABELS)
    if extra:
        logger.error("Unexpected label value(s) in mask: {}".format(extra))
        error_status += 1
    return error_status


def check_slices_marked(z_by_label):
    """
    Check that each label is marked on exactly N_SLICES contiguous slices and
    that every label uses the same slices. Returns (error_status, slices) where
    slices are 0-indexed slice numbers.
    """
    logger = logging.getLogger(__name__)
    error_status = 0
    slices_by_label = {lab: np.unique(z) for lab, z in z_by_label.items()}
    for lab, sl in slices_by_label.items():
        if len(sl) != N_SLICES:
            logger.error("{} is marked on {} slice(s) (slices {}); expected {}".format(
                LABEL_NAMES[lab], len(sl), [int(s) + 1 for s in sl], N_SLICES))
            error_status += 1
    ref = slices_by_label[RIGHT_LC]
    for lab, sl in slices_by_label.items():
        if not np.array_equal(sl, ref):
            logger.error("Labels are not marked on the same slices: {} on {}, {} on {}".format(
                LABEL_NAMES[RIGHT_LC], [int(s) + 1 for s in ref], LABEL_NAMES[lab], [int(s) + 1 for s in sl]))
            error_status += 1
            break
    all_slices = np.unique(np.concatenate(list(slices_by_label.values())))
    if len(all_slices) > 1 and np.any(np.diff(all_slices) != 1):
        logger.error("Marked slices are not contiguous: {}".format([int(s) + 1 for s in all_slices]))
        error_status += 1
    return error_status, all_slices


def check_lc_swapped(x_rightLC, x_leftLC):
    """
    Check if the LC ROI labels are swapped. Assumes data are in RAS+
    orientation (x increases toward the subject's right).
    1 = Right LC
    2 = Left LC
    """
    logger = logging.getLogger(__name__)
    if x_rightLC.min() > x_leftLC.max():
        logger.debug('Left and Right LC Labels OK')
        return 0
    logger.error('Left and Right LC ROIs are flipped (or overlap)! Label 1 must be the RIGHT LC.')
    return 1


def pt_xaxis(x_rightLC, x_leftLC, x_PT):
    """
    Check PT placement along x-axis. The PT should be equidistant from left
    and right LC ROIs. If there are an odd number of voxels, place PT one
    voxel closer to the left LC ROI.
    """
    logger = logging.getLogger(__name__)
    gap_right = x_rightLC.min() - x_PT.max()
    gap_left = x_PT.min() - x_leftLC.max()
    if (gap_left == gap_right):
        logger.debug('PT x-axis is OK')
        return 0
    elif ((gap_right + gap_left) % 2 != 0) & (gap_left + 1 == gap_right):
        logger.debug('PT x-axis is OK')
        return 0
    logger.error('PT is not equidistant from LC ROIs! (gap to left LC = {}, gap to right LC = {})'.format(
        gap_left, gap_right))
    return 1


def pt_yaxis(y_rightLC, y_leftLC, y_PT):
    """
    Check placement of PT along the y-axis. The boundary of the PT should
    begin 6 voxels ventral from the center of the most ventral LC ROI.
    """
    logger = logging.getLogger(__name__)
    ventralLC = int(max(np.median(y_rightLC), np.median(y_leftLC)))
    offset = y_PT.min() - ventralLC
    if offset == 6:
        logger.debug('PT y-axis is OK')
        return 0
    logger.error('PT is not 6 voxels ventral to most ventral LC! (found {})'.format(offset))
    return 1


def check_nvoxels(slice_data):
    """
    Check the number of voxels in each ROI.
    Right LC = 5 voxels
    Left LC = 5 voxels
    PT = 100 voxels
    """
    logger = logging.getLogger(__name__)
    error_status = 0
    for label, expected in EXPECTED_NVOX.items():
        n = int(np.sum(slice_data == label))
        if n != expected:
            logger.error('{} ROI has {} voxels; expected {}!'.format(LABEL_NAMES[label], n, expected))
            error_status += 1
    if error_status == 0:
        logger.debug('Number of voxels in all ROIs is OK')
    return error_status


def check_slices(x_roi1, x_roi2, x_roi3, y_roi1, y_roi2, y_roi3, slice_data):
    error_status = 0
    error_status += check_lc_swapped(x_roi1, x_roi2)
    error_status += pt_xaxis(x_roi1, x_roi2, x_roi3)
    error_status += pt_yaxis(y_roi1, y_roi2, y_roi3)
    error_status += check_nvoxels(slice_data)
    return error_status


def run_error_checks(mask_file, img_file=None, mask_data=None):
    """
    Run all error checks on a marking and return the number of errors found.

    mask_data : mask array already in RAS+ orientation (as returned by
                load_img_and_mask). If not given, the mask is loaded here,
                using the image's orientation when img_file is given.
    """
    logger = logging.getLogger(__name__)
    logger.info("Begin running error checks on mask file {}".format(mask_file))
    if mask_data is None:
        try:
            if img_file is not None:
                _, mask_data, _ = load_img_and_mask(img_file, mask_file)
            else:
                mask_data = get_data(mask_file)
        except Exception as e:
            logger.error("Could not load mask {}: {}".format(mask_file, e))
            return 1
    mask_error_status = check_labels_present(mask_data)
    if mask_error_status:
        logger.error("{0} error(s) found, check {1}".format(mask_error_status, mask_file))
        return mask_error_status
    coords = {lab: get_voxel_coords(mask_data, lab) for lab in (RIGHT_LC, LEFT_LC, PT)}
    slice_error_status, slices = check_slices_marked({lab: c[2] for lab, c in coords.items()})
    mask_error_status += slice_error_status
    for slicenum in slices:
        x = {lab: c[0][c[2] == slicenum] for lab, c in coords.items()}
        y = {lab: c[1][c[2] == slicenum] for lab, c in coords.items()}
        if any(len(v) == 0 for v in x.values()):
            continue  # already reported by check_slices_marked
        slice_data = mask_data[:, :, slicenum]
        slice_error_status = check_slices(x[RIGHT_LC], x[LEFT_LC], x[PT],
                                          y[RIGHT_LC], y[LEFT_LC], y[PT], slice_data)
        mask_error_status += slice_error_status
        if slice_error_status == 0:
            logger.info("No errors found in slice {0}".format(str(slicenum+1)))
        else:
            logger.error("{0} error(s) found, check slice {1}".format(slice_error_status, str(slicenum+1)))
    if mask_error_status == 0:
        logger.info("No errors found in {0}".format(mask_file))
    else:
        logger.error("{0} error(s) found, check {1}".format(mask_error_status, mask_file))
    return mask_error_status


if __name__ == '__main__':

    if len(sys.argv) == 1:
        print('Check the specified LC marking file for errors')
        print('USAGE: python %s <mask file> [<LC image file>]' % os.path.basename(sys.argv[0]))
        print('If the LC image is given, the mask is interpreted using the image orientation (recommended).')
        print('Rules defined in Clewett et al. (2016) NeuroImage paper')
    else:
        mask_file = sys.argv[1]
        img_file = sys.argv[2] if len(sys.argv) > 2 else None
        outdir = os.path.dirname(mask_file)
        logger = create_logger(outdir, name='error_checks.log')
        n_errors = run_error_checks(mask_file, img_file)
        close_logger(logger)
        sys.exit(1 if n_errors else 0)
