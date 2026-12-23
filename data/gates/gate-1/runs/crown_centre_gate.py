"""Gate 1, metric 2c (ii): the verdict of ``crown_centre.py`` for the frozen crown distribution (#147).

Usage, from the repository root:

    python data/gates/gate-1/runs/crown_centre_gate.py PROVENANCE [DRAWS]

Runs ``data/iberia/consistency/tree-sets/crown_centre.py`` (which reads ``config/config.yaml`` with
``config/iberia.yaml`` and the Iberian crown table, so it is for the Iberian run only), with 4,000 draws by
default, and judges the line of the distribution the frozen configuration uses
(``replicates.crown_distribution``): at least one genus drawn, the sd of the scores between 0.9 and 1.1, and
no score beyond 4. Exits 1 unless it passes, or if the script fails or its output cannot be read.
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[4]
SCRIPT = ROOT / "data/iberia/consistency/tree-sets/crown_centre.py"


def main(argv: list[str]) -> int:
    if not 1 <= len(argv) <= 2:
        print(__doc__, file=sys.stderr)
        return 2
    frozen = ((yaml.safe_load(open(ROOT / "config/iberia.yaml")) or {}).get("replicates") or {}).get(
        "crown_distribution") or yaml.safe_load(open(ROOT / "config/config.yaml"))["replicates"]["crown_distribution"]
    p = subprocess.run([sys.executable, str(SCRIPT), argv[0], argv[1] if len(argv) > 1 else "4000"],
                       capture_output=True, text=True)
    sys.stdout.write(p.stdout)
    if p.returncode != 0:
        sys.stdout.write(p.stderr)
        print(f"FAIL  crown_centre.py exited {p.returncode}\nverdict: fail")
        return 1
    line = next((l for l in p.stdout.splitlines() if l.split(" ", 1)[0] == frozen), None)
    m = line and re.search(r"genera drawn (\d+) of \d+ \| \|z\| > 3: \d+ \| \|z\| > 4: (\d+) \| sd of z ([0-9.]+)", line)
    if not m:
        print(f"FAIL  no readable line for the frozen distribution {frozen}\nverdict: fail")
        return 1
    drawn, beyond4, sd = int(m.group(1)), int(m.group(2)), float(m.group(3))
    ok = drawn > 0 and beyond4 == 0 and 0.9 <= sd <= 1.1
    print(f"{'ok  ' if ok else 'FAIL'}  {frozen}: {drawn} genera drawn, sd of z {sd} (0.9 to 1.1), "
          f"{beyond4} beyond 4 (none allowed)")
    print("verdict:", "pass" if ok else "fail")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
