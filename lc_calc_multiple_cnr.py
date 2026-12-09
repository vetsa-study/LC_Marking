"""
Takes a list of subjects and calculates neuromelanin CNR for each. These values
are saved out to a file in each subject's directory.

At the end of the run a QC summary is printed listing every subject whose
marking failed an error check (or whose image/mask was missing). The same list
is written to <basedir>/logs/qc_failures_<mask>_<timestamp>.csv, and the
script exits with status 1 if anything failed.
"""

import os, sys
import argparse
import logging
import csv
from datetime import datetime
from glob import glob
import lc_calc_cnr
from utils.create_logger import colorize, RED, GREEN, YELLOW


class _Collector(logging.Handler):
    """Keeps warning/error messages so they can be listed in the summary."""
    def __init__(self):
        super().__init__(level=logging.WARNING)
        self.records = []

    def emit(self, record):
        self.records.append((record.levelname, record.getMessage()))

    def pop(self):
        out, self.records = self.records, []
        return out


def calc_multiple_cnr(basedir, mask_name, sublist, force=False, allow_errors=False):
    """Run lc_calc_cnr for each subject and return a list of per-subject results."""
    collector = _Collector()
    root = logging.getLogger()
    root.addHandler(collector)
    mask_stem = mask_name.split(".")[0]
    results = []
    try:
        for subj in sublist:
            subjdir = os.path.join(basedir, subj)
            row = {"subject": subj, "mask": mask_stem, "status": None, "n_errors": 0, "messages": ""}
            infile = glob(os.path.join(subjdir, 'LC_[FT]SE.nii*'))
            mask_file = glob(os.path.join(subjdir, mask_stem + ".nii*"))
            if not os.path.isdir(subjdir):
                row.update(status="missing", messages="Subject folder not found")
            elif len(infile) != 1:
                row.update(status="missing", messages="{} LC image files found".format(len(infile)))
            elif len(mask_file) != 1:
                row.update(status="missing", messages="{} mask files named {} found".format(len(mask_file), mask_stem))
            else:
                res = lc_calc_cnr.cnr_to_file(infile[0], mask_file[0], force=force, allow_errors=allow_errors)
                # Keep the specific problems; drop the generic roll-up lines
                msgs = [m for lvl, m in collector.pop()
                        if "error(s) found, check" not in m and not m.startswith("Marking FAILED QC")]
                # Collapse repeats (e.g., the same error on every slice) into "message (x3)"
                uniq = list(dict.fromkeys(msgs))
                msgs = ["{} (x{})".format(m, msgs.count(m)) if msgs.count(m) > 1 else m for m in uniq]
                row.update(status=res["status"], n_errors=res["n_errors"], messages=" | ".join(msgs))
            if row["status"] == "missing":
                print(colorize("[{}] WARNING - {}".format(subj, row["messages"]), YELLOW))
            results.append(row)
    finally:
        root.removeHandler(collector)
    return results


def write_summary(results, basedir, mask_name):
    """Print a QC summary and write failures to a CSV. Returns number of problems."""
    problems = [r for r in results if r["status"] in ("failed", "missing", "passed_with_errors")]
    counts = {s: sum(r["status"] == s for r in results)
              for s in ("passed", "failed", "passed_with_errors", "skipped", "missing")}
    bar = "=" * 70
    print("\n" + bar)
    print("QC SUMMARY for {}: {} subject(s)".format(mask_name, len(results)))
    print("  passed: {passed}   failed: {failed}   saved with errors: {passed_with_errors}   "
          "skipped (already done): {skipped}   missing files: {missing}".format(**counts))
    if not problems:
        print(colorize("  All markings passed error checks.", GREEN, sys.stdout))
        print(bar)
        return 0
    print(colorize("  {} PROBLEM(S) - these will NOT be gathered until fixed:".format(len(problems)), RED, sys.stdout))
    for r in problems:
        color = YELLOW if r["status"] == "missing" else RED
        print(colorize("  - {subject} [{status}] {messages}".format(**r), color, sys.stdout))
    log_dir = os.path.join(basedir, "logs")
    os.makedirs(log_dir, exist_ok=True)
    csv_file = os.path.join(log_dir, "qc_failures_{}_{}.csv".format(
        mask_name.split(".")[0], datetime.now().strftime("%Y%m%d_%H%M%S")))
    with open(csv_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["subject", "mask", "status", "n_errors", "messages"])
        writer.writeheader()
        writer.writerows(problems)
    print("  Details written to {}".format(csv_file))
    print(bar)
    return len(problems)


if __name__ == '__main__':

    parser = argparse.ArgumentParser(description="""This is a  script to calculate LC CNR for multiple subjects and save to file.""")
    parser.add_argument('-d', '--basedir', type=str, required=True,
                        help='Base directory containing subject folders.')
    parser.add_argument('-m', '--mask',required=True, type=str,
                        help='Mask file name. (File containing marked ROIs)')
    parser.add_argument('-s','--subjects', nargs='+', required=True,
                        help='List of subject names')
    parser.add_argument('-f','--force', action="store_true", default=False,
                        help='Force overwrite of existing results file (default = False)')
    parser.add_argument('--allow-errors', action="store_true", default=False,
                        help='Write normal results files even for markings that fail error checks (default = False)')

    if len(sys.argv) == 1:
        parser.print_help()
    else:
        args = parser.parse_args()
        ### Begin running script ###
        results = calc_multiple_cnr(args.basedir, args.mask, args.subjects, args.force, args.allow_errors)
        n_problems = write_summary(results, args.basedir, args.mask)
        sys.exit(1 if n_problems else 0)
