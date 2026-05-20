#!/usr/bin/env python3

from __future__ import annotations

import os
import secrets

from argparse import ArgumentParser

from tepid import __version__, tepid


def _random_prefix() -> str:
    return secrets.token_hex(8) + "_"


def _expand_mask(mask: str) -> str:
    if not mask or not os.path.isfile(mask):
        return mask

    masks: list[str] = []
    with open(mask, "r") as infile:
        for line in infile:
            masks.extend(line.strip("\n").split(","))
    return ",".join(masks)


def _reject_unimplemented_statistical_mode(parser: ArgumentParser, enabled: bool) -> bool:
    if not enabled:
        return False
    parser.error(
        "--statistical is not implemented in this Python 3.14 modernization "
        "release; remove the flag or implement the statistical model with "
        "golden-output tests before using it."
    )
    return True


def discover_main(argv: list[str] | None = None) -> int:
    parser = ArgumentParser(
        description="TEPID -- transposable element polymorphism identification"
    )
    group = parser.add_mutually_exclusive_group()
    parser.add_argument(
        "--version", action="version", version="%(prog)s " + str(__version__)
    )
    parser.add_argument(
        "-k",
        "--keep",
        help="keep all intermediate files",
        action="store_true",
        required=False,
        default=False,
    )
    group.add_argument(
        "-d",
        "--deletions",
        help="find deletions only",
        action="store_true",
        required=False,
        default=False,
    )
    group.add_argument(
        "-i",
        "--insertions",
        help="find insertions only",
        action="store_true",
        required=False,
        default=False,
    )
    parser.add_argument(
        "--strict",
        help="Report high-confidence variants only",
        required=False,
        default=False,
        action="store_true",
    )
    parser.add_argument(
        "--mask",
        help="Mask chromosomes in comma separated list or file",
        required=False,
        type=str,
        default="",
    )
    parser.add_argument(
        "-D",
        "--discordant",
        help="Supply discordant reads bam file",
        required=False,
        default=False,
    )
    parser.add_argument(
        "-p", "--proc", help="number of processors", required=False, default=1, type=int
    )
    parser.add_argument("-n", "--name", help="sample name", required=True)
    parser.add_argument("-c", "--conc", help="bam file from bowtie2", required=True)
    parser.add_argument(
        "-s", "--split", help="split reads bam file from yaha", required=True
    )
    parser.add_argument("-t", "--te", help="TE annotation bedfile", required=True)
    parser.add_argument(
        "--se",
        help="Run in single-end mode",
        required=False,
        default=False,
        action="store_true",
    )
    parser.add_argument(
        "--statistical",
        help="Enable Poisson statistical model for coverage ambiguity",
        required=False,
        default=False,
        action="store_true",
    )
    parser.add_argument(
        "--stats-alpha",
        help="Statistical significance threshold (default: 0.01)",
        required=False,
        type=float,
        default=0.01,
    )
    options = parser.parse_args(argv)
    _reject_unimplemented_statistical_mode(parser, options.statistical)

    options.mask = _expand_mask(options.mask)
    options.prefix = _random_prefix()

    if options.se:
        tepid.discover_se(options)
    else:
        tepid.discover_pe(options)
    return 0


def refine_main(argv: list[str] | None = None) -> int:
    parser = ArgumentParser(
        description="TEPID -- refine TE insertion and deletion calls"
    )
    parser.add_argument(
        "--version", action="version", version="%(prog)s " + str(__version__)
    )
    parser.add_argument(
        "-k",
        "--keep",
        help="keep all intermediate files",
        action="store_true",
        required=False,
        default=False,
    )
    parser.add_argument(
        "-i",
        "--insertions",
        help="File containing collapsed TE insertions for all samples in population",
        required=False,
        default=False,
    )
    parser.add_argument(
        "-d",
        "--deletions",
        help="File containing collapsed TE deletions for all samples in population",
        required=False,
        default=False,
    )
    parser.add_argument(
        "-p", "--proc", help="number of processors", required=False, default=1, type=int
    )
    parser.add_argument("-t", "--te", help="TE annotation bedfile", required=True)
    parser.add_argument("-n", "--name", help="sample name", required=True)
    parser.add_argument("-c", "--conc", help="bam file from bowtie2", required=True)
    parser.add_argument(
        "-s", "--split", help="split reads bam file from yaha", required=True
    )
    parser.add_argument(
        "-a", "--all_samples", help="List of all sample names", required=True
    )
    parser.add_argument(
        "--statistical",
        help="Enable Poisson statistical model for coverage ambiguity",
        required=False,
        default=False,
        action="store_true",
    )
    parser.add_argument(
        "--stats-alpha",
        help="Statistical significance threshold (default: 0.01)",
        required=False,
        type=float,
        default=0.01,
    )
    options = parser.parse_args(argv)
    _reject_unimplemented_statistical_mode(parser, options.statistical)

    options.prefix = _random_prefix()

    if options.insertions is False and options.deletions is False:
        raise SystemExit(
            "Error -- you have not supplied an insertions or deletions file"
        )

    tepid.refine(options)
    return 0
