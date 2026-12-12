"""Rebuild every table from data/raw/, then the catalog, figures and validation.

    python scripts/build.py                 # marker tables only; LD tables are kept as committed
    python scripts/build.py --no-plots      # skip figures
    python scripts/build.py --hmp PATH      # also recompute LD and cross-species segments from the SoyBase SoySNP50K HapMap
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(script: str, *args: str) -> None:
    print(f"== {script} {' '.join(args)}")
    subprocess.run([sys.executable, str(HERE / script), *args], check=True)


if __name__ == "__main__":
    run("build_markers.py")
    if "--hmp" in sys.argv:
        hmp = sys.argv[sys.argv.index("--hmp") + 1]
        run("ld_decay.py", "--hmp", hmp)
        run("cross_species.py", "--hmp", hmp)
    run("build_catalog.py")
    if "--no-plots" not in sys.argv:
        run("plot_ld.py")
    run("validate.py")
