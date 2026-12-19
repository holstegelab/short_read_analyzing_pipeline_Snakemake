#!/usr/bin/env python3
"""Recover read groups from Illumina QNAMEs in an RG-less CRAM.

Discovery runs in the read-group checkpoint.  The split step streams SAM from
the original CRAM to ``samtools split``; it never writes a full rescued copy.

Both steps see every read, so they work on 64-MiB blocks of whole SAM lines
with C-level bytes/regex operations instead of a Python loop per read, and a
reader thread lets samtools decode the next block while Python handles this one.
Discovery validates every QNAME strictly (with grep, in parallel); split,
which re-reads the same file, checks each read's instrument:run:flowcell:lane
against the discovered groups and the per-group read counts against discovery.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import threading
import queue
from collections import Counter
from pathlib import Path


_ILLUMINA_QNAME = re.compile(
    r"^(?P<instrument>[A-Za-z0-9_.-]+):(?P<run>[0-9]+):"
    r"(?P<flowcell>[A-Za-z0-9_.-]+):(?P<lane>[0-9]+):"
    r"[0-9]+:-?[0-9]+:-?[0-9]+(?:[:][A-Za-z0-9+._-]+)?$"
)
_SAFE_ID = re.compile(r"^[A-Za-z0-9_.-]+$")


def qname_group(qname: str) -> tuple[str, str, str, str]:
    """Return instrument, run, flowcell and lane; reject ambiguous names."""
    match = _ILLUMINA_QNAME.fullmatch(qname)
    if not match:
        raise ValueError(
            f"Cannot recover flowcell/lane from Illumina QNAME {qname!r}"
        )
    return tuple(match.group(name) for name in (
        "instrument", "run", "flowcell", "lane"
    ))


def readgroup_id(sample: str, group: tuple[str, str, str, str]) -> str:
    if not _SAFE_ID.fullmatch(sample):
        raise ValueError(f"Sample name is unsafe for a read-group ID: {sample!r}")
    instrument, run, flowcell, lane = group
    return f"{sample}_{instrument}_{run}_{flowcell}_L{lane}"


# instrument:run:flowcell:lane at the start of each line (QNAME or SAM record).
_LANE_PREFIX = re.compile(
    rb"^([^:\t\n]*:[^:\t\n]*:[^:\t\n]*:[^:\t\n]*):", re.MULTILINE
)
_CHUNK_BYTES = 64 * 1024 * 1024
_END = object()


def _stream_chunks(commands: list[list[str]], chunk_bytes: int | None = None):
    """Run a pipeline and yield blocks of whole lines (bytes, newline-ended).

    A reader thread keeps the pipeline running while the caller processes a
    block.  The real error of a failing command is raised on a non-zero exit.
    """
    chunk_bytes = chunk_bytes or _CHUNK_BYTES
    errors = [tempfile.TemporaryFile(mode="w+b") for _ in commands]
    processes = []
    try:
        stdin = None
        for command, error in zip(commands, errors):
            process = subprocess.Popen(
                command, stdin=stdin, stdout=subprocess.PIPE, stderr=error,
            )
            if stdin is not None:
                stdin.close()  # the next command owns it now (SIGPIPE works)
            stdin = process.stdout
            processes.append(process)
        output = processes[-1].stdout
        assert output is not None
        blocks: queue.Queue = queue.Queue(maxsize=2)
        stop = threading.Event()

        def put(item) -> bool:
            while not stop.is_set():
                try:
                    blocks.put(item, timeout=0.5)
                    return True
                except queue.Full:
                    continue
            return False

        def reader() -> None:
            try:
                rest = b""
                while True:
                    block = output.read(chunk_bytes)
                    if not block:
                        break
                    if rest:
                        block = rest + block
                    cut = block.rfind(b"\n") + 1
                    rest = block[cut:]
                    if cut and not put(block[:cut]):
                        return
                if rest:
                    put(rest + b"\n")
                put(_END)
            except BaseException as error:  # handed to the consumer
                put(error)

        thread = threading.Thread(target=reader, daemon=True)
        thread.start()
        try:
            while True:
                item = blocks.get()
                if item is _END:
                    break
                if isinstance(item, BaseException):
                    raise item
                yield item
        except BaseException:
            stop.set()
            for process in processes:
                process.kill()
            raise
        finally:
            stop.set()
            thread.join()
            output.close()
            statuses = [process.wait() for process in processes]
        for command, status, error in zip(commands, statuses, errors):
            if status:
                error.seek(0)
                raise RuntimeError(
                    f"{os.path.basename(command[0])} exited {status}: "
                    f"{error.read().decode('utf-8', 'replace').strip()}"
                )
    finally:
        for process in processes:
            if process.poll() is None:
                process.kill()
                process.wait()
        for error in errors:
            error.close()


def _raise_bad_qname(block: bytes) -> None:
    for line in block.split(b"\n")[:-1]:
        qname, _, _ = line.partition(b"\t")
        qname_group(qname.decode("utf-8", "replace"))
    raise ValueError("Malformed SAM alignment during RG rescue")


def _lane_counts(block: bytes, n: int) -> Counter:
    """Lines per instrument:run:flowcell:lane prefix in a block of n lines."""
    head = block[:block.index(b"\n")]
    prefix = b":".join(head.split(b":", 4)[:4])
    if b"\t" not in prefix:
        # Usual case: the whole block is one lane (one lane per source file,
        # or a long run of one lane).  Lines contain no newline, so counting
        # newline+prefix is exact.
        same = block.count(b"\n" + prefix + b":") + block.startswith(prefix + b":")
        if same == n:
            return Counter({prefix: n})
    counts = Counter(_LANE_PREFIX.findall(block))
    if sum(counts.values()) != n:
        _raise_bad_qname(block)
    return counts


def _prefix_key(prefix: bytes) -> tuple[str, str, str, str]:
    return tuple(prefix.decode("ascii").split(":"))


def _view_command(
    samtools: str, reference: str, input_cram: str, threads: int,
    header: bool = False,
) -> list[str]:
    command = [samtools, "view"]
    if header:
        command.append("-h")
    if threads > 0:
        command += ["-@", str(threads)]
    return command + ["--reference", reference, input_cram]


# The same rule as _ILLUMINA_QNAME for grep -E in the C locale.
_GREP_QNAME = (
    r"[A-Za-z0-9_.-]+:[0-9]+:[A-Za-z0-9_.-]+:[0-9]+:"
    r"[0-9]+:-?[0-9]+:-?[0-9]+(:[A-Za-z0-9+._-]+)?"
)


def discover_readgroups(
    input_cram: str, reference: str, samtools: str = "samtools",
    threads: int = 0,
) -> dict[tuple[str, str, str, str], int]:
    """Inspect every record; a first-read sample cannot prove lane purity.

    cut passes only QNAMEs to Python, which counts them per lane; a parallel
    grep checks every QNAME against the strict Illumina rule.
    """
    counts: Counter = Counter()
    with tempfile.TemporaryFile() as bad, tempfile.TemporaryFile() as grep_errors:
        checker = subprocess.Popen(
            ["grep", "-a", "-m", "1", "-v", "-x", "-E", _GREP_QNAME],
            stdin=subprocess.PIPE, stdout=bad, stderr=grep_errors,
            env=dict(os.environ, LC_ALL="C"),
        )
        assert checker.stdin is not None
        try:
            for qnames in _stream_chunks([
                _view_command(samtools, reference, input_cram, threads),
                ["cut", "-f1"],
            ]):
                try:
                    checker.stdin.write(qnames)
                except BrokenPipeError:
                    break  # grep stopped at an invalid QNAME (-m 1)
                counts.update(_lane_counts(qnames, qnames.count(b"\n")))
        except BaseException:
            checker.kill()
            raise
        finally:
            try:
                checker.stdin.close()
            except BrokenPipeError:
                pass
            status = checker.wait()
        if status == 0:  # grep printed a QNAME that breaks the rule
            bad.seek(0)
            qname = bad.readline().rstrip(b"\n").decode("utf-8", "replace")
            qname_group(qname)
            raise ValueError(f"Cannot recover flowcell/lane from Illumina QNAME {qname!r}")
        if status != 1:
            grep_errors.seek(0)
            raise RuntimeError(
                f"grep exited {status}: "
                f"{grep_errors.read().decode('utf-8', 'replace').strip()}"
            )
    if not counts:
        raise ValueError(f"RG-less CRAM contains no reads: {input_cram}")
    return dict(sorted((_prefix_key(k), v) for k, v in counts.items()))


def _rg_line(group: dict) -> str:
    info = group["info"]
    fields = ("ID", "SM", "LB", "PL")
    if not all(info.get(field) for field in fields):
        raise ValueError(f"Incomplete rescued read group: {info!r}")
    if any("\t" in str(info[field]) or "\n" in str(info[field]) for field in fields):
        raise ValueError(f"Unsafe rescued read-group field: {info!r}")
    return "@RG\t" + "\t".join(f"{field}:{info[field]}" for field in fields) + "\n"


def split_rescued_cram(
    input_cram: str, output_dir: str, sample: str, groups: list[dict],
    reference: str, output_fmt: str, extension: str, threads: int = 0,
    samtools: str = "samtools",
) -> None:
    """Add RG tags while streaming directly to per-RG CRAMs."""
    if not groups:
        raise ValueError("No rescued read groups were supplied")
    if extension not in {"cram", "ucram"}:
        raise ValueError(f"Unexpected CRAM extension: {extension!r}")
    expected = {}
    for group in groups:
        key = tuple(group["source_group"])
        if key in expected or group["info"]["ID"] in expected.values():
            raise ValueError("Duplicate rescued read group")
        expected[key] = group["info"]["ID"]
    # The tag appended to each record, keyed by instrument:run:flowcell:lane.
    tags = {
        ":".join(key).encode("ascii"): f"\tRG:Z:{rgid}".encode()
        for key, rgid in expected.items()
    }
    rg_header = "".join(_rg_line(group) for group in groups).encode()

    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    # Hold incomplete files under a private name until the whole stream has
    # been validated.  Snakemake's done marker is created by the caller.
    with tempfile.TemporaryDirectory(prefix=".rg-rescue-", dir=output_path) as work:
        filename_format = str(Path(work) / f"{sample}.%!.{extension}")
        split_command = [
            samtools, "split", "-@", str(threads), "--output-fmt", output_fmt,
            "--reference", reference, "-", "-f", filename_format,
        ]
        observed: Counter = Counter()
        with tempfile.TemporaryFile(mode="w+b") as errors:
            splitter = subprocess.Popen(
                split_command, stdin=subprocess.PIPE, stderr=errors,
            )
            assert splitter.stdin is not None
            write = splitter.stdin.write
            header_written = False
            try:
                for chunk in _stream_chunks([_view_command(
                    samtools, reference, input_cram, threads, header=True,
                )]):
                    if not header_written:
                        position = 0
                        while chunk.startswith(b"@", position):
                            if chunk.startswith(b"@RG\t", position):
                                raise ValueError("Source CRAM gained @RG entries after discovery")
                            position = chunk.index(b"\n", position) + 1
                        write(chunk[:position])
                        if position == len(chunk):
                            continue
                        write(rg_header)
                        header_written = True
                        chunk = chunk[position:]
                    # A QNAME cannot start with '@', so this only finds headers.
                    if chunk.startswith(b"@") or b"\n@" in chunk:
                        raise ValueError("Header line found after alignment records")
                    if b"\tRG:" in chunk:
                        line_start = chunk.rfind(b"\n", 0, chunk.index(b"\tRG:")) + 1
                        qname = chunk[line_start:chunk.index(b"\t", line_start)]
                        raise ValueError(
                            "Source read already has an RG tag: "
                            f"{qname.decode('utf-8', 'replace')!r}"
                        )
                    n = chunk.count(b"\n")
                    lanes = _lane_counts(chunk, n)
                    for prefix in lanes:
                        if prefix not in tags:
                            start = (b"\n" + chunk).index(b"\n" + prefix + b":")
                            qname = chunk[start:chunk.index(b"\t", start)]
                            raise ValueError(
                                "Undiscovered flowcell/lane in "
                                f"{qname.decode('utf-8', 'replace')!r}"
                            )
                    observed.update(lanes)
                    if len(lanes) == 1:
                        (prefix,) = lanes
                        write(chunk.replace(b"\n", tags[prefix] + b"\n"))
                    else:
                        lines = chunk.split(b"\n")
                        lines.pop()  # blocks end in a newline
                        write(b"".join([
                            line + tags[prefix] + b"\n"
                            for line, prefix in zip(
                                lines, _LANE_PREFIX.findall(chunk)
                            )
                        ]))
                if not header_written:
                    raise ValueError("Source CRAM has no alignment records")
                for group in groups:
                    key = ":".join(group["source_group"]).encode("ascii")
                    if observed[key] != group["source_read_count"]:
                        raise ValueError(
                            f"Read count changed for {tuple(group['source_group'])}: "
                            f"discovered {group['source_read_count']}, "
                            f"observed {observed[key]}"
                        )
            except BaseException:
                splitter.kill()
                raise
            finally:
                try:
                    splitter.stdin.close()
                except BrokenPipeError:
                    pass
                status = splitter.wait()
            if status:
                errors.seek(0)
                raise RuntimeError(
                    f"samtools split exited {status}: "
                    f"{errors.read().decode('utf-8', 'replace').strip()}"
                )
        for group in groups:
            name = f"{sample}.{group['info']['ID']}.{extension}"
            source = Path(work) / name
            if not source.is_file():
                raise RuntimeError(f"samtools split did not produce {name}")
        for group in groups:
            name = f"{sample}.{group['info']['ID']}.{extension}"
            os.replace(Path(work) / name, output_path / name)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("split", choices=["split"])
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--groups-json", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--output-fmt", required=True)
    parser.add_argument("--extension", choices=("cram", "ucram"), required=True)
    parser.add_argument("--threads", type=int, default=0)
    args = parser.parse_args()
    split_rescued_cram(
        args.input, args.output_dir, args.sample, json.loads(args.groups_json),
        args.reference, args.output_fmt, args.extension, args.threads,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
