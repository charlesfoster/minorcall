"""Shell helpers shared by the callers, the aligners and the downloaders."""
import hashlib
import pathlib
import re
import shlex
import subprocess
import sys
import time

FLAG = "-l" if sys.platform == "darwin" else "-v"   # BSD time vs GNU time, both report peak RSS


def log(message):
    print(f"[minorbench] {message}", file=sys.stderr, flush=True)


def sh(cmd, cmds=None, timed=False, stdout=None):
    """Run `cmd` through bash with pipefail. Appends it to `cmds` (provenance). With `timed`,
    return {'wall_s', 'max_rss_mb'}; otherwise the completed process."""
    if cmds is not None:
        cmds.append(cmd)
    full = f"/usr/bin/time {FLAG} bash -o pipefail -c {shlex.quote(cmd)}" if timed else cmd
    start = time.perf_counter()
    proc = subprocess.run(["bash", "-o", "pipefail", "-c", full], stdout=stdout,
                          stderr=subprocess.PIPE, text=True)
    wall = time.perf_counter() - start
    if proc.returncode:
        raise RuntimeError(f"command failed ({proc.returncode}): {cmd}\n{proc.stderr[-2000:]}")
    if not timed:
        return proc
    rss = None
    m = re.search(r"(\d+)\s+maximum resident set size", proc.stderr)       # bytes on macOS
    if m:
        rss = int(m.group(1)) / 1e6
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", proc.stderr)   # KiB on Linux
    if m:
        rss = int(m.group(1)) / 1e3
    return {"wall_s": round(wall, 1), "max_rss_mb": rss}


def version(cmd):
    """First non-empty line of a tool's version output ('' if it cannot be run)."""
    proc = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    lines = [l.strip() for l in (proc.stdout + proc.stderr).splitlines() if l.strip()]
    return lines[0] if lines else ""


def read_fasta(path):
    seqs, name = {}, None
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def write_fasta(path, seqs, width=70):
    with open(path, "w") as h:
        for name, seq in seqs.items():
            h.write(f">{name}\n")
            for i in range(0, len(seq), width):
                h.write(seq[i:i + width] + "\n")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def index_reference(ref):
    ref = pathlib.Path(ref)
    if not ref.with_name(ref.name + ".bwt").exists():
        sh(f"bwa index {ref} 2>/dev/null")
    if not ref.with_name(ref.name + ".fai").exists():
        sh(f"samtools faidx {ref}")
