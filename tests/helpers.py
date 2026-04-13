#!/usr/bin/env python3

import random
import shutil
import string
from pathlib import Path


TESTS_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = TESTS_DIR.parent
ANNOTATION = PROJECT_ROOT / "Annotation" / "Arabidopsis" / "TAIR9_TE.bed.gz"


class Args:
    pass


def copy_test_inputs(tmp_path):
    for name in [
        "conc.bam",
        "conc.bam.bai",
        "split.bam",
        "conc_empty.bam",
        "conc_empty.bam.bai",
        "split_empty.bam",
        "split_empty.bam.bai",
    ]:
        shutil.copy2(TESTS_DIR / name, tmp_path / name)


def discover_args(tmp_path, name, conc, split):
    args = Args()
    args.keep = True
    args.deletions = False
    args.insertions = False
    args.strict = False
    args.mask = ""
    args.discordant = False
    args.proc = 1
    args.name = name
    args.conc = str(tmp_path / conc)
    args.split = str(tmp_path / split)
    args.te = str(ANNOTATION)
    args.prefix = (
        "".join(random.choice(string.ascii_uppercase + string.digits) for _ in range(6))
        + "_"
    )
    return args


def assert_discover_outputs(tmp_path, sample_name):
    for name in [
        f"insertions_{sample_name}.bed",
        f"deletions_{sample_name}.bed",
        f"insertion_reads_{sample_name}.txt",
        f"deletion_reads_{sample_name}.txt",
        f"tepid_discover_log_{sample_name}.txt",
    ]:
        assert (tmp_path / name).exists(), f"missing output file: {name}"
