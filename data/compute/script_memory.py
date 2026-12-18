"""Run a command; record the peak memory of each kind of process it starts (Linux).

    python data/compute/script_memory.py OUT.tsv COMMAND [ARGS...]

``monitor.py`` records the peak memory of a whole run and of its largest process, but not which rule that
process belonged to. Sharding ``treeset_diversity`` by replicate (#152) needs the memory of one of its jobs, so
this wrapper polls /proc once a second and keeps, per kind of process, the largest peak resident set
(``VmHWM``, the kernel's high-water mark for the process, so a peak between polls is not missed, as long as the
process lives through one poll). A Snakemake script job counts under the name of its script
(``.snakemake/scripts/tmpXXXX.treeset_diversity.py`` as ``treeset_diversity``); the external tools of the
workflow under their own names. Writes ``name``, ``processes`` (distinct processes seen) and ``peak_mb``.
Wraps the command as ``monitor.py`` does, and can itself be wrapped by it.
"""
import csv
import os
import re
import subprocess
import sys
import time

INTERVAL = 1.0
SCRIPT = re.compile(r"\.snakemake/scripts/tmp[^/\s]*?\.(\w+)\.py")
TOOLS = {"mafft", "vsearch", "iqtree2", "iqtree3", "ITSx", "hmmsearch", "disttbfast", "tbfast", "dvtditr"}


def kind(cmdline: list[str], comm: str) -> str | None:
    """The name a process is counted under: its Snakemake script, or a tool of the workflow, or None."""
    for arg in cmdline:
        m = SCRIPT.search(arg)
        if m:
            return m.group(1)
    if comm in TOOLS:
        return comm
    base = os.path.basename(cmdline[0]) if cmdline else ""
    return base if base in TOOLS else None


def high_water_mb(pid: str) -> float | None:
    try:
        with open(f"/proc/{pid}/status") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1024
    except OSError:
        pass
    return None


def poll(peaks: dict, seen: dict) -> None:
    me = str(os.getpid())
    for pid in filter(str.isdigit, os.listdir("/proc")):
        if pid == me:
            continue
        try:
            with open(f"/proc/{pid}/cmdline", "rb") as fh:
                cmdline = [a.decode(errors="replace") for a in fh.read().split(b"\0") if a]
            with open(f"/proc/{pid}/comm") as fh:
                comm = fh.read().strip()
        except OSError:
            continue
        name = kind(cmdline, comm)
        if name is None:
            continue
        mb = high_water_mb(pid)
        if mb is None:
            continue
        peaks[name] = max(peaks.get(name, 0.0), mb)
        seen.setdefault(name, set()).add(pid)


def write(out: str, peaks: dict, seen: dict) -> None:
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["name", "processes", "peak_mb"])
        for name in sorted(peaks, key=lambda n: -peaks[n]):
            w.writerow([name, len(seen[name]), f"{peaks[name]:.0f}"])


def main():
    if not os.path.isdir("/proc"):
        sys.exit("script_memory.py needs /proc (Linux)")
    out, cmd = sys.argv[1], sys.argv[2:]
    peaks, seen = {}, {}
    proc = subprocess.Popen(cmd)
    last = 0.0
    while proc.poll() is None:
        poll(peaks, seen)
        if time.time() - last > 60:  # keep what has been seen if the run is stopped
            write(out, peaks, seen)
            last = time.time()
        time.sleep(INTERVAL)
    write(out, peaks, seen)
    return proc.returncode


if __name__ == "__main__":
    sys.exit(main())
