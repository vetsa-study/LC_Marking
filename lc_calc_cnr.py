"""
This script calculates neuromelanin contrast to noise ratio and saves to file.
The CNR is calculated (LC - PT) / PT, where LC is the average signal of left
and right LC, and PT is the pontine tegmentum. Individual ROI values, averaged
LC ROI value, and CNR value are saved to a text file.

If the marking fails any error check, the normal results file is NOT written.
Values are instead written to <mask>_FAILED.txt for inspection, which
lc_gather_cnr.py ignores. Use --allow-errors to write the normal file anyway.
"""

import argparse
import os, sys
import logging
import numpy as np
import pandas as pd
from utils.create_logger import create_logger, close_logger, colorize, RED, GREEN, YELLOW
from utils.lc_error_checks import run_error_checks
from utils.load_img_data import load_img_and_mask
from utils.labels import RIGHT_LC, LEFT_LC, PT, LABEL_NAMES

FAILED_SUFFIX = "_FAILED"


def make_outfile(root, name='LC_CNR.txt'):
    """ generate outfile string
    check if files exists
    return exists, file_string
    """
    outfile = os.path.join(root, name)
    exists = False
    if os.path.isfile(outfile):
        exists = True
    return exists, outfile


def get_roi_vals(img_data, mask_data):
    """
    Gets average value within each ROI. Takes LC FSE image data and mask data
    (both in RAS+ orientation, from load_img_and_mask) containing ROIs of
    right LC (label=1), left LC (label=2), and pontine tegmentum (label=3).
    Loops over slices to get separate values for each slice and saves to
    dataframe with columns Left_LC, Right_LC, PT.
    """
    # Get slices with labels
    slices = np.unique(np.where(mask_data != 0)[2])
    colnames = [LABEL_NAMES[LEFT_LC], LABEL_NAMES[RIGHT_LC], LABEL_NAMES[PT]]
    # Initialize dataframe to hold results
    resultsdf = pd.DataFrame(index=slices, columns=colnames, dtype=float)
    for slicenum in slices:
        vals = get_slice_vals(img_data[:, :, slicenum], mask_data[:, :, slicenum])
        for col in colnames:
            resultsdf.loc[slicenum, col] = vals[col]
    return resultsdf


def get_slice_vals(slice_data, slice_mask):
    """
    Takes data from one slice and gets the mean value of each ROI, returned as
    a dict keyed by column name (Right_LC, Left_LC, PT). Label numbers come
    from utils/labels.py.
    """
    out = {}
    for label, name in LABEL_NAMES.items():
        vox = slice_data[slice_mask == label]
        out[name] = vox.mean() if vox.size else np.nan
    return out


def get_cnr(lLC_mean, rLC_mean, PT_mean):
    """Calculate contrast ratio of locus coeruleus to pontine tegmentum"""
    LC_mean = (lLC_mean + rLC_mean) / 2
    mean_cnr = (LC_mean - PT_mean) / PT_mean
    left_cnr = (lLC_mean - PT_mean) / PT_mean
    right_cnr = (rLC_mean - PT_mean) / PT_mean
    return pd.concat([mean_cnr, left_cnr, right_cnr], axis=1)


def cnr_to_file(infile, mask_file, outdir=None, force=False, allow_errors=False):
    """
    Check a marking, calculate CNR and save to file.

    Returns a dict with keys:
        status   : 'passed', 'failed', 'passed_with_errors' (--allow-errors) or 'skipped'
        n_errors : number of errors found by the checks
        outfile  : file written (or None)
    """
    if outdir is None:
        outdir, _ = os.path.split(infile)
    mask_stem = os.path.basename(mask_file).split('.')[0]
    # Name outfile based on mask file
    exists, outfile = make_outfile(outdir, mask_stem + '.txt')
    failed_file = os.path.join(outdir, mask_stem + FAILED_SUFFIX + '.txt')
    if (exists and force == False):
        print(colorize("{} exists, delete before running or use --force flag.".format(outfile), YELLOW, sys.stdout))
        return {"status": "skipped", "n_errors": 0, "outfile": None}
    # Create logger
    subject = os.path.basename(os.path.dirname(os.path.abspath(mask_file)))
    logger = create_logger(outdir, name='calc_cnr_' + mask_stem + '.log',
                           context="{} {}".format(subject, mask_stem))
    try:
        logger.info("Image file: {}".format(infile))
        logger.info("Mask file: {}".format(mask_file))
        # Load image and mask with a shared orientation
        try:
            img_data, mask_data, axcodes = load_img_and_mask(infile, mask_file)
            logger.info("Image orientation: {}".format("".join(axcodes)))
        except Exception as e:
            logger.error("Could not load image/mask: {}".format(e))
            return {"status": "failed", "n_errors": 1, "outfile": None}
        # Run error checks
        n_errors = run_error_checks(mask_file, mask_data=mask_data)
        # Get ROI values put into dataframe
        resultsdf = get_roi_vals(img_data, mask_data)
        # Change slices from 0-based index to 1-based
        resultsdf.index = resultsdf.index + 1
        # Calculate contrast to noise ratio
        resultsdf[['CNR', 'Left_CNR', 'Right_CNR']] = get_cnr(resultsdf['Left_LC'], resultsdf['Right_LC'], resultsdf['PT'])
        if n_errors and not allow_errors:
            # Keep failed values out of the files that lc_gather_cnr.py reads
            resultsdf.to_csv(failed_file, index_label="Slice", sep="\t")
            logger.error("Marking FAILED QC with {} error(s); results written to {} and will not be gathered".format(
                n_errors, failed_file))
            if exists:
                logger.warning("An older results file {} still exists and will be IGNORED by lc_gather_cnr.py "
                               "while {} is newer".format(outfile, failed_file))
            return {"status": "failed", "n_errors": n_errors, "outfile": failed_file}
        # Save results to file
        try:
            resultsdf.to_csv(outfile, index_label="Slice", sep="\t")
        except IOError:
            logger.error('File could not be saved: {}'.format(outfile))
            return {"status": "failed", "n_errors": n_errors + 1, "outfile": None}
        logger.info("Results saved to: {}".format(outfile))
        if os.path.isfile(failed_file):
            os.remove(failed_file)
            logger.info("Removed outdated {}".format(failed_file))
        if n_errors:
            logger.warning("Saved despite {} error(s) because --allow-errors was used".format(n_errors))
            return {"status": "passed_with_errors", "n_errors": n_errors, "outfile": outfile}
        return {"status": "passed", "n_errors": 0, "outfile": outfile}
    finally:
        # Close log files
        close_logger(logger)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="""This is a  script to calculate LC CNR for a single subject and save to file.""")
    parser.add_argument('-i', '--infile', type=str, required=True,
                        help='LC FSE file name.')
    parser.add_argument('-m', '--mask', required=True, type=str,
                        help='Mask file name. (File containing marked ROIs)')
    parser.add_argument('-o', '--outdir', required=False,
                        help='Output directory name. (default = input file directory)')
    parser.add_argument('-f', '--force', action="store_true", default=False,
                        help='Force overwrite of existing results file (default = False)')
    parser.add_argument('--allow-errors', action="store_true", default=False,
                        help='Write the normal results file even if the marking fails error checks (default = False)')

    if len(sys.argv) == 1:
        parser.print_help()
    else:
        args = parser.parse_args()
        if args.outdir is None:
            args.outdir, _ = os.path.split(args.infile)
        ### Begin running script ###
        result = cnr_to_file(args.infile, args.mask, args.outdir, args.force, args.allow_errors)
        if result["status"] == "failed":
            print(colorize("FAILED QC: {} ({} error(s))".format(args.mask, result["n_errors"]), RED, sys.stdout))
            sys.exit(1)
        elif result["status"] == "passed":
            print(colorize("Passed: {}".format(args.mask), GREEN, sys.stdout))
