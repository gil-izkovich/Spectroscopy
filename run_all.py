"""Runs every analysis script in report order. Results go to results/ (text) and results/figures/."""
import runpy
import sys
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent
for script in sorted(CODE_DIR.glob("0*/*.py")):
    print(f"\n===== {script.relative_to(CODE_DIR)} =====")
    sys.argv = [str(script)]
    runpy.run_path(str(script), run_name="__main__")
