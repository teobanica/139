#!/usr/bin/env python3
"""Replay all finite checks and compare their output with the stored logs."""
from difflib import unified_diff
from pathlib import Path
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent
    jobs = [
        ("check", "expected"),
        ("verify16", "expected16"),
        ("census", "expected_census"),
        ("verify_counts", "expected_counts"),
        ("linear", "expected_linear"),
        ("verify81", "expected81"),
        ("verify_odd", "expected_odd"),
    ]
    for program, reference in jobs:
        path = program + ".py"
        expected = (directory / (reference + ".txt")).read_text(encoding="utf-8")
        actual = subprocess.check_output(
            [sys.executable, "-B", path], cwd=str(directory), text=True
        )
        if expected != actual:
            print("".join(unified_diff(expected.splitlines(True), actual.splitlines(True),
                                       reference + ".txt", path)))
            raise SystemExit("Output mismatch for " + path)
        print(path + " passed", flush=True)
    print("All seven computations reproduced the stored output.")


if __name__ == "__main__":
    main()

