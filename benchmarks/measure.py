#!/usr/bin/env python3
"""Measure one command in an isolated interpreter for per-command child RSS."""

import json
import pathlib
import resource
import subprocess
import sys
import time


def main():
    stdout_path = pathlib.Path(sys.argv[1])
    stderr_path = pathlib.Path(sys.argv[2])
    command = sys.argv[3:]
    start = time.perf_counter()
    with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
        result = subprocess.run(command, stdout=stdout, stderr=stderr)
    elapsed = time.perf_counter() - start
    maxrss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    # Darwin reports bytes; Linux reports KiB.
    rss_bytes = maxrss if sys.platform == "darwin" else maxrss * 1024
    print(json.dumps({"command": command, "exit_code": result.returncode,
                      "elapsed_seconds": elapsed, "peak_rss_bytes": rss_bytes}))
    return result.returncode


if __name__ == "__main__":
    sys.exit(main())
