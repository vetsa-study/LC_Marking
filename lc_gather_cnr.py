"""
After neuromelanin CNR is calculated and saved to file for each subjects, this script helps
extract and combine into a single spreadsheet. It will also produce a second spreadsheet with
the absolute difference between calculated values from each rater for each subject. This 
spreadsheet can be used to identify subjects with large differences for QC and will be named
with the suffix "_diff" appended to the output file name.
"""

import os, sys
import pandas as pd
import numpy as np
import argparse
from glob import glob
from datetime import datetime
from utils.create_logger import colorize, RED, YELLOW, GREEN, _enable_windows_ansi
from utils.labels import N_SLICES

FAILED_SUFFIX = "_FAILED"
REQUIRED_COLS = ["Slice", "Left_LC", "Right_LC", "PT", "CNR", "Left_CNR", "Right_CNR"]


def validate_cnr_file(cnr_file):
    """
    Check a per-subject results file before it is used. Returns a list of
    problems (empty if the file is OK).
    """
    try:
        df = pd.read_csv(cnr_file, sep='\t')
    except Exception as e:
        return ["could not be read ({})".format(e)]
    problems = []
    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        return ["missing column(s) {}".format(missing)]
    if len(df) != N_SLICES:
        problems.append("has {} slice(s) {}; expected {}".format(len(df), [int(s) for s in df["Slice"]], N_SLICES))
    slices = np.sort(df["Slice"].values)
    if len(slices) > 1 and np.any(np.diff(slices) != 1):
        problems.append("slices are not contiguous {}".format([int(s) for s in slices]))
    if df[REQUIRED_COLS].isna().any().any():
        problems.append("contains missing values")
    return problems


def select_cnr_files(folderpath):
    """
    Return (usable_files, problems) for one subject folder. Ignores *_FAILED.txt
    files, and ignores a normal results file if a newer _FAILED file exists for
    the same marking (the marking was re-checked and failed).
    """
    problems = []
    all_txt = glob(os.path.join(folderpath, "LC_ROI_*.txt"))
    failed = [f for f in all_txt if os.path.splitext(f)[0].endswith(FAILED_SUFFIX)]
    usable = []
    for f in sorted(set(all_txt) - set(failed)):
        failed_twin = os.path.splitext(f)[0] + FAILED_SUFFIX + ".txt"
        if failed_twin in failed and os.path.getmtime(failed_twin) >= os.path.getmtime(f):
            problems.append("{} failed its most recent QC run".format(os.path.basename(f)))
            continue
        issues = validate_cnr_file(f)
        if issues:
            problems.append("{} {}".format(os.path.basename(f), "; ".join(issues)))
            continue
        usable.append(f)
    for f in failed:
        if os.path.splitext(f)[0][:-len(FAILED_SUFFIX)] + ".txt" not in all_txt:
            problems.append("{} failed QC".format(os.path.basename(f)))
    return usable, problems

def summarise_cnr(subj_cnr_all):
    """
    Summarize CNR for a subject.

    Slice numbers increase from inferior to superior: lc_calc_cnr.py reorients
    images to RAS+ before extracting values, so a HIGHER slice number is more
    superior, i.e. more ROSTRAL in the brainstem. (Before Dec 2026 this function
    used the lowest slice numbers for "rostral", which selected the caudal end.)

    Methods
    --------------
        rostral2    :  Average of two most rostral (highest-numbered) slices
        avg3         :  Average of all three slices
        max1         :  Maximum value from the three slices
        rostral1    :  Value of the single most rostral (highest-numbered) slice
        middle      :  Value of middle slice
        caudal1     :  Value of the single most caudal (lowest-numbered) slice
    """
    rostral2 = subj_cnr_all.nlargest(2, "Slice").mean().drop("Slice")
    rostral2.index = rostral2.index + "_rostral2"

    avg3 = subj_cnr_all.mean().drop("Slice")
    avg3.index = avg3.index + "_avg3"

    max1 = subj_cnr_all.nlargest(1, 'CNR').mean().drop("Slice")
    max1.index = max1.index + "_max1"

    rostral1 = subj_cnr_all.nlargest(1, "Slice").mean().drop("Slice")
    rostral1.index = rostral1.index + "_rostral1"

    middle = subj_cnr_all.sort_values("Slice").iloc[1,:].drop("Slice")
    middle.index = middle.index + "_middle"

    caudal1 = subj_cnr_all.nsmallest(1, "Slice").mean().drop("Slice")
    caudal1.index = caudal1.index + "_caudal1"
        
    return pd.concat([rostral2, avg3, max1, rostral1, middle, caudal1])


def cnr_from_file(cnr_file):
    """
    Extracts contrast values from a given subject in base directory.
    CNR file can be passed with or without file extension.
    """
    subj_cnr_all = pd.read_csv(cnr_file, sep='\t')
    # Sort by slice so positional summaries (e.g., middle slice) are correct
    subj_cnr_all = subj_cnr_all.sort_values("Slice").reset_index(drop=True)
    subj_cnr = summarise_cnr(subj_cnr_all)
    return subj_cnr


def get_all_subjs(indir):
    """
    This function takes a directory as input and returns two dataframes. The first dataframe contains the average CNR values for each subject
    and the second dataframe contains the absolute difference between the two CNR values for each subject. If more than two CNR files are found
    for a subject, a warning message is printed to the screen and appended to a log file.
    """
    tstamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_dir = os.path.join(indir, "logs")
    if not os.path.exists(log_dir):
        os.makedirs(log_dir)
    log_file = os.path.join(log_dir, "lc_gather_cnr_{}.log".format(tstamp))
    # Initialize empty lists to hold results
    all_subjs_cnr = list()
    all_subjs_diff = list()
    # Get list of folders
    dir_list = glob(os.path.join(indir, "MRIPROC_*"))
    warnings = []
    def warn(msg):
        warnings.append(msg)
        print(colorize("Warning: " + msg, YELLOW, sys.stdout))
        with open(log_file, "a") as f:
            f.write("Warning: {}\n".format(msg))
    # Begin looping over all subject folders
    for folderpath in dir_list:
        folder = os.path.split(folderpath)[-1]
        if os.path.isdir(folderpath):
            cnr_files, problems = select_cnr_files(folderpath)
            for p in problems:
                warn("{}: {}".format(folder, p))
            if len(cnr_files) == 2:
                cnr1 = cnr_from_file(cnr_files[0])
                cnr2 = cnr_from_file(cnr_files[1])
                cnr = pd.DataFrame([cnr1, cnr2]).mean()
                diff = pd.DataFrame([cnr1, cnr2]).diff().abs().iloc[1]
                cnr = pd.DataFrame(cnr, columns=[folder]).T
                # Turn diff into a dataframe and transpose so that it is in the same format as cnr and folder is the index
                diff = pd.DataFrame(diff).T
                diff.index = [folder]
                # Append to list of subject data
                all_subjs_cnr.append(cnr)
                all_subjs_diff.append(diff)
                with open(log_file, "a") as f:
                    f.write("Success: Extracted CNR from two files for subject {}\n".format(folder))
            elif len(cnr_files) < 2:
                warn("{}: {} usable CNR file(s) found; need 2 - subject not gathered".format(folder, len(cnr_files)))
            elif len(cnr_files) > 2:
                warn("{}: {} usable CNR files found; expected 2 - subject not gathered".format(folder, len(cnr_files)))
    if not all_subjs_cnr:
        raise RuntimeError("No subjects with two usable CNR files were found in {}".format(indir))
    # Concatenate data from all subjects
    all_subjs_cnr = pd.concat(all_subjs_cnr)
    all_subjs_diff = pd.concat(all_subjs_diff)
    return all_subjs_cnr, all_subjs_diff, warnings, log_file


def all_cnr_to_file(indir, outfile):
    """
    Searches through indir for cnrfiles and extracts LC CNR estimates.
    Saves to csv in base directory.
    """
    _enable_windows_ansi()
    all_subjs_cnr, all_subjs_diff, warnings, log_file = get_all_subjs(indir)
    diff_outfile = ''.join([os.path.splitext(outfile)[0], "_diff", os.path.splitext(outfile)[1]])
    all_subjs_cnr.to_csv(outfile, index=True, index_label='SubjectID')
    all_subjs_diff.to_csv(diff_outfile, index=True, index_label='SubjectID')
    bar = "=" * 70
    print("\n" + bar)
    print("GATHER SUMMARY: {} subject(s) written to {}".format(len(all_subjs_cnr), outfile))
    if warnings:
        print(colorize("  {} WARNING(S) - affected subjects/files were left out:".format(len(warnings)), RED, sys.stdout))
        for w in warnings:
            print(colorize("  - " + w, YELLOW, sys.stdout))
        print("  Also written to {}".format(log_file))
    else:
        print(colorize("  No warnings.", GREEN, sys.stdout))
    print(bar)
    return len(warnings)


if __name__ == '__main__':


    parser = argparse.ArgumentParser(description="""
    This is a  script to gather metrics calculated for each subject. Given a base input directory, tt will 
    search all subject directories for CNR files. If it finds two files (i.e., from two raters), it will 
    average values of each metric. Averaged values across all subjects will be saved to a csv file in the 
    base directory, with the name <indir>/results/vetsa4_lc_cnr_[date].csv (unless otherwise specified). A second 
    csv file will be saved with the absolute difference between the two raters for each metric to be used
    for QC. Subjects that have less than or morethan two CNR files will be printed to the screen and appended 
    to a log in <indir>/logs/. 
    
    """)

    parser.add_argument('indir', type=str,
                        help='Directory containing subject folders')
    parser.add_argument('-o', '--outfile', type=str, required=False,
                    help='Output filename [optional]. (default=<indir>/results/vetsa4_lc_cnr_[date].csv)')


    if len(sys.argv) == 1:
        parser.print_help()
    else:
        args = parser.parse_args()
        if args.outfile is None:
            outdir = os.path.join(os.path.split(args.indir)[0],"results")
            outname = ''.join(["vetsa4_lc_cnr_", datetime.now().strftime("%Y-%m-%d"), ".csv"])
            outfile = os.path.join(outdir, outname)
        else:
            outfile = args.outfile
        ### Begin running script ###
        all_cnr_to_file(args.indir, outfile)

