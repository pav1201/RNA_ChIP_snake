"""Keep the standalone Colab cells in sync with the workflow source."""
import json
import sys
from pathlib import Path
from pprint import pformat

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pairwise_design import DESIGN, condition_label

groups = {cohort: [condition_label(c) for c in spec] for cohort, spec in DESIGN.items()}
years = {cohort: {condition_label(c): year for c, (_, year) in spec.items()}
         for cohort, spec in DESIGN.items()}
design_code = f"""# Generated from pairwise_design.py by script/sync_notebook.py.
GROUPS = {pformat(groups, sort_dicts=False)}
YEARS = {pformat(years, sort_dicts=False)}
COLLECTIONS = ['all_' + cohort for cohort in GROUPS] + ['Caki_DKO_vs_TRIM_KO']
from itertools import combinations
DESIGN = {{c: {{f'{{c}}_{{num}}_vs_{{den}}': (num, den) for den, num in combinations(groups, 2)}}
          for c, groups in GROUPS.items()}}
"""
# The notebook needs only the export functions, not the Snakemake or CLI entry points.
export_code = "# Generated from script/pairwise_excel.py by script/sync_notebook.py.\n"
export_code += (ROOT / "script/pairwise_excel.py").read_text().split('if "snakemake" in globals():')[0]
sources = {"generated-design": design_code, "generated-export": export_code}
path = ROOT / "notebooks/RNA_pairwise_GO_KEGG.ipynb"
notebook = json.loads(path.read_text())
for cell in notebook["cells"]:
    for tag in cell.get("metadata", {}).get("tags", []):
        if tag in sources:
            code = sources.pop(tag).strip().splitlines(keepends=True)
            if "--check" in sys.argv and cell["source"] != code:
                raise SystemExit(f"Out-of-date cell: {tag}. Run python script/sync_notebook.py")
            cell["source"] = code
if sources:
    raise SystemExit(f"Missing generated cells: {list(sources)}")
if "--check" not in sys.argv:
    path.write_text(json.dumps(notebook, ensure_ascii=False, indent=1) + "\n")
