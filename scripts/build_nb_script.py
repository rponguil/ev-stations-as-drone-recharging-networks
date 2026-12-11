"""Build a standalone script from 01_coverage_analysis.ipynb.

Same rationale as the paper-4 build scripts: `nbconvert --execute` is all-or-nothing,
and on a timeout it leaves the notebook holding its previous outputs, which look
valid. The cells are extracted from the notebook JSON rather than re-typed, so the
script cannot drift from the notebook it claims to run.
Run from the repository root:  python3 scripts/build_nb_script.py
"""
import json

nb = json.load(open("notebooks/01_coverage_analysis.ipynb"))
parts = ["import os\nos.chdir('notebooks')\nimport matplotlib\nmatplotlib.use('Agg')\n"]
for c in nb["cells"]:
    if c["cell_type"] == "code":
        parts.append("".join(c["source"]))
parts.append("\nprint('COVERAGE_NB_DONE', flush=True)\n")
open("scripts/run_coverage_nb.py", "w").write("\n\n".join(parts))
print("wrote scripts/run_coverage_nb.py")
