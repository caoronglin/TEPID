from __future__ import annotations

from argparse import ArgumentParser
from collections.abc import Sequence


def create_names_list(inf: str) -> list[str]:
    names: list[str] = []
    with open(inf, "r") as infile:
        for line in infile:
            fields = line.rsplit()
            if fields:
                names.append(fields[0])
    return names


def read_files_to_dict(path: str, key_columns: int) -> dict[str, list[str]]:
    data: dict[str, list[str]] = {}
    with open(path, "r") as infile:
        for line in infile:
            fields = line.rsplit()
            if not fields:
                continue
            coords = "|".join(fields[:key_columns])
            data[coords] = fields[-1].split(",")
    return data


def invert_samples(samples: Sequence[str], all_accessions: Sequence[str], reference: str) -> list[str]:
    inverted = [reference]
    for accession in all_accessions:
        if accession not in samples:
            inverted.append(accession)
    return inverted


def genotype(
    merged: dict[str, list[str]],
    ambiguous: dict[str, list[str]],
    all_accessions: Sequence[str],
    reference: str,
) -> list[str]:
    rows: list[str] = []
    for key, value in merged.items():
        opposite_accessions = invert_samples(value, all_accessions, reference)
        ambiguous_accessions = ambiguous.get(key, [])
        opposite_accessions = [
            accession
            for accession in opposite_accessions
            if accession not in ambiguous_accessions
        ]
        data = key.split("|")
        te = data[-1]
        coords = data[:-1]
        rows.append(
            "\t".join(coords)
            + "\t"
            + te
            + "\t"
            + ",".join(value)
            + "\t"
            + ",".join(opposite_accessions)
        )
    return rows


def build_parser() -> ArgumentParser:
    parser = ArgumentParser(description="Genotype TE insertions")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("-d", "--deletions", help="run on deletions", action="store_true", default=False)
    group.add_argument("-i", "--insertions", help="run on insertions", action="store_true", default=False)
    parser.add_argument("-a", "--ambiguous", help="ambiguous TE variants filename", required=True)
    parser.add_argument("-m", "--merged", help="merged TE variants filename", required=True)
    parser.add_argument("-s", "--samples", help="all sample names", required=True)
    parser.add_argument("-r", "--reference", help="reference sample name", required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    options = parser.parse_args(argv)
    if options.deletions:
        key_columns = 5
    elif options.insertions:
        key_columns = 7
    else:
        parser.error("choose either --deletions or --insertions")

    accession = create_names_list(options.samples)
    merged = read_files_to_dict(options.merged, key_columns)
    ambiguous = read_files_to_dict(options.ambiguous, key_columns)
    for row in genotype(merged, ambiguous, accession, options.reference):
        print(row)
    return 0
