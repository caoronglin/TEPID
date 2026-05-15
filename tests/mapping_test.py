#!/usr/bin/env python3

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from tepid.mapping import map_paired_end_sample, map_single_end_sample


def _script(*lines: str) -> str:
    return "\n".join(lines) + "\n"


def _write_tool(path, body):
    path.write_text(body)
    path.chmod(0o755)


def _install_tools(bin_dir, log):
    log_literal = repr(str(log))
    minimal_sam = "@SQ\tSN:chr1\tLN:1000\nread1\t0\tchr1\t1\t255\t4M\t*\t0\t0\tACGT\t!!!!\n"
    minimal_fastq = "@read1\nACGT\n+\n!!!!\n"

    _write_tool(
        bin_dir / "bowtie2",
        _script(
            "#!/usr/bin/env python3",
            "from pathlib import Path",
            "import sys",
            "",
            f"log = Path({log_literal})",
            'with log.open("a", encoding="utf-8") as fh:',
            '    print("bowtie2", file=fh)',
            f"print({minimal_sam!r}, end='')",
        ),
    )
    _write_tool(
        bin_dir / "yaha",
        _script(
            "#!/usr/bin/env python3",
            "from pathlib import Path",
            "import sys",
            "",
            f"log = Path({log_literal})",
            'with log.open("a", encoding="utf-8") as fh:',
            '    print("yaha", file=fh)',
            f"print({minimal_sam!r}, end='')",
        ),
    )
    _write_tool(
        bin_dir / "samblaster",
        _script(
            "#!/usr/bin/env python3",
            "from pathlib import Path",
            "import sys",
            "",
            f"log = Path({log_literal})",
            "args = sys.argv[1:]",
            'with log.open("a", encoding="utf-8") as fh:',
            '    print("samblaster", file=fh)',
            "",
            "out_fastq = None",
            "split_sam = None",
            "i = 0",
            "while i < len(args):",
            '    if args[i] == "-u":',
            "        i += 1",
            "        out_fastq = args[i]",
            '    elif args[i] == "-s":',
            "        i += 1",
            "        split_sam = args[i]",
            "    i += 1",
            "",
            "if out_fastq:",
            f"    Path(out_fastq).write_text({minimal_fastq!r})",
            "if split_sam:",
            f"    Path(split_sam).write_text({minimal_sam!r})",
            "",
            "sys.stdout.buffer.write(sys.stdin.buffer.read())",
        ),
    )
    _write_tool(
        bin_dir / "samtools",
        _script(
            "#!/usr/bin/env python3",
            "from pathlib import Path",
            "import sys",
            "",
            f"log = Path({log_literal})",
            "args = sys.argv[1:]",
            'with log.open("a", encoding="utf-8") as fh:',
            '    print("samtools", file=fh)',
            "",
            "def emit_header() -> None:",
            '    print("@SQ\tSN:chr1\tLN:1000")',
            "",
            "if not args:",
            "    raise SystemExit(0)",
            "",
            "subcommand = args[0]",
            "rest = args[1:]",
            'if subcommand == "view":',
            '    if "-H" in rest:',
            "        emit_header()",
            "        raise SystemExit(0)",
            "",
            "    output = None",
            "    input_path = None",
            "    i = 0",
            "    while i < len(rest):",
            "        token = rest[i]",
            '        if token == "-o":',
            "            i += 1",
            "            output = rest[i]",
            '        elif token in {"-@", "-f"}:',
            "            i += 1",
            '        elif token.startswith("-"):',
            "            pass",
            "        else:",
            "            input_path = token",
            "        i += 1",
            "",
            "    if output is not None:",
            "        target = Path(output)",
            '        if input_path == "-":',
            "            target.write_bytes(sys.stdin.buffer.read() or bytes([66, 65, 77, 10]))",
            "        else:",
            "            target.write_bytes(bytes([66, 65, 77, 10]))",
            "    else:",
            '        if input_path == "-":',
            "            sys.stdout.buffer.write(sys.stdin.buffer.read())",
            "        else:",
            f"            print({minimal_sam!r}, end='')",
            'elif subcommand == "sort":',
            "    output = None",
            "    i = 0",
            "    while i < len(rest):",
            "        token = rest[i]",
            '        if token == "-o":',
            "            i += 1",
            "            output = rest[i]",
            '        elif token == "-@":',
            "            i += 1",
            "        i += 1",
            "    if output is not None:",
            "        Path(output).write_bytes(bytes([83, 79, 82, 84, 69, 68, 10]))",
            'elif subcommand == "index":',
            "    if rest:",
            '        Path(rest[-1] + ".bai").write_bytes(b"")',
            'elif subcommand == "bam2fq":',
            '    print("@read1")',
            '    print("ACGT")',
            '    print("+")',
            '    print("!!!!")',
            "",
            "raise SystemExit(0)",
        ),
    )


def _install_single_end_semantics_samtools(bin_dir, log):
    log_literal = repr(str(log))
    _write_tool(
        bin_dir / "samtools",
        _script(
            "#!/usr/bin/env python3",
            "from pathlib import Path",
            "import sys",
            "",
            f"log = Path({log_literal})",
            "args = sys.argv[1:]",
            'with log.open("a", encoding="utf-8") as fh:',
            '    print("samtools", file=fh)',
            "",
            'HEADER = "@SQ\\tSN:chr1\\tLN:1000\\n"',
            'MAPPED = "mapped_read\\t0\\tchr1\\t10\\t255\\t10M\\t*\\t0\\t0\\tACGT\\t!!!!\\n"',
            'CLIPPED = "clipped_read\\t0\\tchr1\\t20\\t255\\t5S5M\\t*\\t0\\t0\\tACGT\\t!!!!\\n"',
            'UNMAPPED = "unmapped_read\\t4\\t*\\t0\\t0\\t*\\t*\\t0\\t0\\tNNNN\\t!!!!\\n"',
            "",
            "if not args:",
            "    raise SystemExit(0)",
            "",
            "subcommand = args[0]",
            "rest = args[1:]",
            'if subcommand == "view":',
            '    if "-H" in rest:',
            '        print(HEADER, end="")',
            "        raise SystemExit(0)",
            "",
            "    output = None",
            "    i = 0",
            "    while i < len(rest):",
            "        token = rest[i]",
            '        if token == "-o":',
            "            i += 1",
            "            output = rest[i]",
            '        elif token in {"-@", "-f"}:',
            "            i += 1",
            '        elif token.startswith("-"):',
            "            pass",
            "        i += 1",
            "",
            "    if output is not None:",
            '        Path(output).write_bytes(bytes([66, 65, 77, 10]))',
            "    else:",
            '        if "-f" in rest and "4" in rest:',
            '            print(UNMAPPED, end="")',
            "        else:",
            '            print(MAPPED, end="")',
            '            print(CLIPPED, end="")',
            '            print(UNMAPPED, end="")',
            'elif subcommand == "sort":',
            "    output = None",
            "    i = 0",
            "    while i < len(rest):",
            "        token = rest[i]",
            '        if token == "-o":',
            "            i += 1",
            "            output = rest[i]",
            '        elif token == "-@":',
            "            i += 1",
            "        i += 1",
            "    if output is not None:",
            '        Path(output).write_bytes(bytes([83, 79, 82, 84, 69, 68, 10]))',
            'elif subcommand == "index":',
            "    if rest:",
            '        Path(rest[-1] + ".bai").write_bytes(b"")',
            'elif subcommand == "bam2fq":',
            "    for line in sys.stdin.read().splitlines():",
            '        if not line or line.startswith("@"): ',
            "            continue",
            '        fields = line.split("\t")',
            '        print(f"@{fields[0]}")',
            '        print("ACGT")',
            '        print("+")',
            '        print("!!!!")',
            "",
            "raise SystemExit(0)",
        ),
    )


def test_map_paired_end_sample_chains_processes_and_runs_yaha_once(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "commands.log"
    _install_tools(bin_dir, log)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")
    r1 = tmp_path / "sample 1.fastq"
    r2 = tmp_path / "sample 2.fastq"
    r1.write_text("@r1\nACGT\n+\n!!!!\n")
    r2.write_text("@r2\nTGCA\n+\n!!!!\n")

    map_paired_end_sample("bt2 index", "yaha index", 2, 500, "sample", r1, r2, cwd=tmp_path)

    log_text = log.read_text()
    assert log_text.count("bowtie2") == 1
    assert log_text.count("samblaster") == 2
    assert log_text.count("yaha") == 1
    assert (tmp_path / "sample.bam").exists()
    assert (tmp_path / "sample.bam.bai").exists()
    assert (tmp_path / "sample.split.bam").exists()
    assert not (tmp_path / "sample_unsort.bam").exists()
    assert not (tmp_path / "sample.split.sam").exists()


def test_map_single_end_sample_runs_yaha_once(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "commands.log"
    _install_tools(bin_dir, log)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")
    fastq = tmp_path / "single fastq.fastq"
    fastq.write_text("@r1\nACGT\n+\n!!!!\n")

    map_single_end_sample("bt2 index", "yaha index", 2, "single", fastq, cwd=tmp_path)

    log_text = log.read_text()
    assert log_text.count("bowtie2") == 1
    assert log_text.count("yaha") == 1
    assert (tmp_path / "single.bam").exists()
    assert (tmp_path / "single.bam.bai").exists()
    assert (tmp_path / "single.split.bam").exists()


def test_map_single_end_sample_filters_clipped_and_unmapped_reads(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "commands.log"
    _install_tools(bin_dir, log)
    _install_single_end_semantics_samtools(bin_dir, log)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")
    fastq = tmp_path / "single.fastq"
    fastq.write_text("@r1\nACGT\n+\n!!!!\n")

    map_single_end_sample("bt2 index", "yaha index", 2, "single", fastq, cwd=tmp_path)

    umap_fastq = (tmp_path / "single.umap.fastq").read_text()
    assert "@mapped_read" not in umap_fastq
    assert "@clipped_read" in umap_fastq
    assert "@unmapped_read" in umap_fastq
    assert log.read_text().count("yaha") == 1


def test_map_paired_end_sample_stops_on_failed_bowtie2(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    _write_tool(bin_dir / "bowtie2", _script("#!/usr/bin/env python3", "raise SystemExit(7)"))
    _write_tool(
        bin_dir / "samblaster",
        _script(
            "#!/usr/bin/env python3",
            "import sys",
            "sys.stdout.buffer.write(sys.stdin.buffer.read())",
        ),
    )
    _write_tool(
        bin_dir / "samtools",
        _script(
            "#!/usr/bin/env python3",
            "import sys",
            "sys.stdout.buffer.write(sys.stdin.buffer.read())",
        ),
    )
    _write_tool(
        bin_dir / "yaha",
        _script(
            "#!/usr/bin/env python3",
            "import sys",
            "sys.stdout.buffer.write(sys.stdin.buffer.read())",
        ),
    )
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")
    r1 = tmp_path / "r1.fastq"
    r2 = tmp_path / "r2.fastq"
    r1.write_text("@r1\nACGT\n+\n!!!!\n")
    r2.write_text("@r2\nTGCA\n+\n!!!!\n")

    with pytest.raises(subprocess.CalledProcessError) as exc:
        map_paired_end_sample("bt2", "yaha", 1, 500, "bad", r1, r2, cwd=tmp_path)

    assert exc.value.returncode == 7


def test_map_paired_end_sample_resolves_relative_cwd(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "commands.log"
    _install_tools(bin_dir, log)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")
    monkeypatch.chdir(tmp_path)
    workdir = Path("sample dir")
    workdir.mkdir()
    r1 = workdir / "r1.fastq"
    r2 = workdir / "r2.fastq"
    r1.write_text("@r1\nACGT\n+\n!!!!\n")
    r2.write_text("@r2\nTGCA\n+\n!!!!\n")

    map_paired_end_sample("bt2 index", "yaha index", 2, 500, "sample", r1, r2, cwd=workdir)

    assert (tmp_path / "sample dir" / "sample.bam").exists()
    assert (tmp_path / "sample dir" / "sample.split.bam").exists()
    assert not (tmp_path / "sample dir" / "sample dir" / "sample.bam").exists()
