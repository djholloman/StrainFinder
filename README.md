# StrainFinder 1.3.0
Strain search (Kaggle + SeedFinder) combined with Cannlytics lab results.

## Add lab data
On GitHub: Actions > Update lab data > Run workflow.
Locally (Python 3.11+, from this folder):

    pip install -r requirements.txt
    python build_lab.py --states co ct

Your own COA PDFs: `python build_lab.py --states co --coa-dir coas`
(only labs with a built-in Cannlytics parser).

Each run replaces lab.json, so include every source in one command.

## Credits
`cannlytics-1.0.5-py3-none-any.whl` is Cannlytics (MIT, license inside the file). Lab data: Cannlytics, CC BY 4.0.
SeedFinder growing details: CC BY-NC-SA 3.0 (non-commercial).
