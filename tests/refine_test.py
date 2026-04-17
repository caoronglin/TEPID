#!/usr/bin/env python3

from tepid import tepid

from tests.helpers import ANNOTATION, Args, copy_test_inputs


def _write_all_samples(tmp_path):
    path = tmp_path / "all_samples.txt"
    path.write_text("run\nother\n")
    return path


def _write_insertions(tmp_path):
    path = tmp_path / "merged_insertions.bed"
    path.write_text("chr5\t7608484\t7608542\tAT4TE57000\tother\n")
    return path


def _write_deletions(tmp_path):
    path = tmp_path / "merged_deletions.bed"
    path.write_text("chr3\t9808122\t9809189\t+\tAT3TE40820\tother\n")
    return path


def _refine_args(tmp_path):
    args = Args()
    args.keep = True
    args.proc = 1
    args.te = str(ANNOTATION)
    args.name = "run"
    args.conc = str(tmp_path / "conc.bam")
    args.split = str(tmp_path / "split.bam")
    args.all_samples = str(_write_all_samples(tmp_path))
    args.prefix = "REFINE_"
    return args


def test_refine_insertions_smoke(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    options = _refine_args(tmp_path)
    options.insertions = str(_write_insertions(tmp_path))
    options.deletions = False

    tepid.refine(options)

    assert (tmp_path / "second_pass_insertion_run.bed").exists()
    assert (tmp_path / "second_pass_reads_insertion_run.txt").exists()
    assert (tmp_path / "ambiguous_insertion_run.bed").exists()
    assert (tmp_path / "second_pass_insertion_run.bed").read_text() == ""
    assert (tmp_path / "second_pass_reads_insertion_run.txt").read_text() == ""
    assert (tmp_path / "ambiguous_insertion_run.bed").read_text() == ""


def test_refine_deletions_smoke(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    options = _refine_args(tmp_path)
    options.insertions = False
    options.deletions = str(_write_deletions(tmp_path))

    tepid.refine(options)

    assert (tmp_path / "second_pass_deletion_run.bed").exists()
    assert (tmp_path / "second_pass_reads_deletion_run.txt").exists()
    assert (tmp_path / "ambiguous_deletion_run.bed").exists()
    assert (tmp_path / "second_pass_deletion_run.bed").read_text() == ""
    assert (tmp_path / "second_pass_reads_deletion_run.txt").read_text() == ""
    assert (tmp_path / "ambiguous_deletion_run.bed").read_text() == ""


def test_refine_combined_paths(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    options = _refine_args(tmp_path)
    options.insertions = str(_write_insertions(tmp_path))
    options.deletions = str(_write_deletions(tmp_path))

    tepid.refine(options)

    assert (tmp_path / "ambiguous_insertion_run.bed").exists()
    assert (tmp_path / "ambiguous_deletion_run.bed").exists()
    assert (tmp_path / "second_pass_insertion_run.bed").read_text() == ""
    assert (tmp_path / "second_pass_reads_insertion_run.txt").read_text() == ""
    assert (tmp_path / "second_pass_deletion_run.bed").read_text() == ""
    assert (tmp_path / "second_pass_reads_deletion_run.txt").read_text() == ""
    assert (tmp_path / "ambiguous_insertion_run.bed").read_text() == ""
    assert (tmp_path / "ambiguous_deletion_run.bed").read_text() == ""


class _FakeAlignmentFile:
    header = {}

    def fetch(self, *args, **kwargs):
        return iter(())

    def reset(self):
        return None

    def close(self):
        return None

    def pileup(self, *args, **kwargs):
        return iter(())


class _FakeIndexedReads:
    def __init__(self, bam):
        self.bam = bam

    def build(self):
        return None


class _FakeBedTool:
    def __init__(self, source):
        self.source = source

    def sort(self):
        return self


def test_refine_writes_expected_second_pass_content(tmp_path, monkeypatch):
    options = _refine_args(tmp_path)
    options.insertions = str(tmp_path / "merged_insertions.bed")
    options.deletions = str(tmp_path / "merged_deletions.bed")
    monkeypatch.chdir(tmp_path)

    monkeypatch.setattr(tepid.pybedtools, "BedTool", _FakeBedTool)
    monkeypatch.setattr(tepid, "readNames", lambda _: ["run", "other"])
    monkeypatch.setattr(
        tepid,
        "getOtherLines",
        lambda names, infile: [
            (
                ["chr5", "7608484", "7608542", "AT4TE57000", "other"]
                if infile == options.insertions
                else ["chr3", "9808122", "9809189", "+", "AT3TE40820", "other"],
                ["run"],
            )
        ],
    )
    monkeypatch.setattr(
        tepid, "check_bam", lambda *args, **kwargs: {"chr3": 1000, "chr5": 1000}
    )
    monkeypatch.setattr(tepid, "calc_cov", lambda *args: 25)
    monkeypatch.setattr(
        tepid.pysam, "AlignmentFile", lambda *args, **kwargs: _FakeAlignmentFile()
    )
    monkeypatch.setattr(tepid.pysam, "IndexedReads", _FakeIndexedReads)
    monkeypatch.setattr(tepid, "find_reads_conc", lambda *args, **kwargs: False)
    monkeypatch.setattr(tepid, "find_reads", lambda *args, **kwargs: ["q1", "q2"])
    monkeypatch.setattr(
        tepid, "extract_reads", lambda *args, **kwargs: "extracted_reads_run.bam"
    )
    monkeypatch.setattr(
        tepid, "check_te_overlaps", lambda *args, **kwargs: ["ins1", "ins2", "ins3"]
    )
    monkeypatch.setattr(
        tepid,
        "check_te_overlaps_dels",
        lambda *args, **kwargs: ["del1", "del2", "del3", "del4", "del5"],
    )
    monkeypatch.setattr(tepid, "ambiguous", lambda *args, **kwargs: False)
    monkeypatch.setattr(
        tepid, "get_last_id", lambda acc, indel: 3 if indel == "insertion" else 7
    )

    tepid.refine(options)

    assert (tmp_path / "second_pass_insertion_run.bed").read_text() == (
        "chr5\t7608484\t7608542\tAT4TE57000\t4\n"
    )
    assert (tmp_path / "second_pass_reads_insertion_run.txt").read_text() == (
        ">4\tins1,ins2,ins3\n"
    )
    assert (tmp_path / "second_pass_deletion_run.bed").read_text() == (
        "chr3\t9808122\t9809189\t+\tAT3TE40820\t8\n"
    )
    assert (tmp_path / "second_pass_reads_deletion_run.txt").read_text() == (
        ">8\tdel1,del2,del3,del4,del5\n"
    )
    assert (tmp_path / "ambiguous_insertion_run.bed").read_text() == ""
    assert (tmp_path / "ambiguous_deletion_run.bed").read_text() == ""
