#!/usr/bin/env python3
"""Repro for issue #620: reads are lost when an empty read, or the \\r\\n of a
Windows style file, meets the end of the 8 MiB read buffer.

Usage: python3 scripts/test_issue_620_buffer_boundary.py [path/to/fastp]
"""
import gzip
import os
import subprocess
import sys
import tempfile

FASTP = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "./fastp")
BUF = 1 << 23  # FQ_BUF_SIZE
KEEP_ALL = ["-A", "-G", "-Q", "-L", "-w", "1", "-j", os.devnull, "-h", os.devnull]


def record(name, length):
    return "@%s\n%s\n+\n%s\n" % (name, "ACGT" * (length // 4), "I" * length)


def make_input(probe, cut, newline):
    """Place `probe` so that the first buffer ends after `cut` bytes of it."""
    def size(text):
        return len(text) + (text.count("\n") if newline == "\r\n" else 0)

    filler = record("filler", 100)
    count, rest = divmod(BUF - cut, size(filler))
    # make up the rest with longer names
    parts = [filler] * (count - 1)
    parts.append(filler.replace("@filler", "@filler" + "x" * rest))
    parts += [probe, record("after", 100) * 10]
    return "".join(parts)


def run(args, cwd):
    subprocess.run([FASTP] + args + KEEP_ALL, cwd=cwd, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


failed = total = 0
with tempfile.TemporaryDirectory() as tmp:
    def read(name):
        with open(os.path.join(tmp, name), newline="") as handle:
            return handle.read()

    for label, probe, newline in (
        ("empty read", "@r\n\n+\n\n", "\n"),
        ("empty read, CRLF", "@r\n\n+\n\n", "\r\n"),
        ("8 base read, CRLF", record("r", 8), "\r\n"),
    ):
        on_disk = probe.replace("\n", newline)
        for cut in range(len(on_disk) + 1):
            text = make_input(probe, cut, newline)
            data = text.replace("\n", newline).encode()
            assert data[BUF - cut:].startswith(on_disk.encode())
            with open(os.path.join(tmp, "in.fq"), "wb") as handle:
                handle.write(data)
            with gzip.open(os.path.join(tmp, "in.fq.gz"), "wb", 1) as handle:
                handle.write(data)

            # fastp always drops reads without bases, every other read must be kept
            expected = text.replace("@r\n\n+\n\n", "")
            run(["-i", "in.fq", "-o", "se.fq"], tmp)
            run(["-i", "in.fq.gz", "-o", "gz.fq"], tmp)
            run(["-i", "in.fq", "-I", "in.fq", "-o", "pe1.fq", "-O", "pe2.fq"], tmp)
            for out in ("se.fq", "gz.fq", "pe1.fq", "pe2.fq"):
                total += 1
                if read(out) != expected:
                    failed += 1
                    print("FAIL: %s, buffer ends after %d bytes of it, %s: wrote %d of %d reads"
                          % (label, cut, out, read(out).count("@"), expected.count("@")))

if failed:
    sys.exit("FAIL: %d of %d outputs differ from the input" % (failed, total))
print("PASS: all %d outputs are identical to the input" % total)
