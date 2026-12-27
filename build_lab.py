"""Build lab.json for StrainFinder using Cannlytics.

  python build_lab.py --states ca co           # download published results
  python build_lab.py --files results.csv      # local result files
  python build_lab.py --coa-dir coas/          # your own COA PDFs
Options combine. Data: Cannlytics, CC BY 4.0.
"""
import argparse, ast, json, re
from collections import defaultdict
from pathlib import Path
import pandas as pd
from cannlytics.constants import normalize_analyte_key
from cannlytics.stats import calc_chemotype

MIN_SAMPLES = 5
REPO = "cannlytics/cannabis_results"

def norm(name):
    return re.sub(r"[-_\s]+", " ", str(name).lower()).strip()

def read(path):
    return pd.read_excel(path) if str(path).endswith(".xlsx") else pd.read_csv(path, low_memory=False)

def number(value, top):
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return x if 0 <= x <= top else None

def as_list(value):
    if isinstance(value, list):
        return value
    for loader in (json.loads, ast.literal_eval):
        try:
            return loader(value)
        except (ValueError, SyntaxError, TypeError):
            pass
    return []

def wanted_names():
    names = set()
    for path, col in (("cannabis_dataset_kaggle.csv", "Strain"), ("strainquad_output02.xlsx", "Strain Name")):
        names |= {norm(n) for n in read(path)[col].dropna()}
    return names

def download(states):
    if not states:
        return
    from huggingface_hub import hf_hub_download, list_repo_files
    files = list_repo_files(REPO, repo_type="dataset")
    for st in states:
        st = st.lower()
        for ext in ("csv", "xlsx"):
            name = f"data/{st}/{st}-results-latest.{ext}"
            if name in files:
                yield hf_hub_download(REPO, name, repo_type="dataset")
                break
        else:
            print(f"No published results file for {st}")

def coa_rows(folder):
    from cannlytics.data.coas import COAdoc
    parser = COAdoc(method="algorithm")  # free; supported labs only
    seen = set()
    for pdf in sorted(Path(folder).glob("*.pdf")):
        coa = parser.parse(str(pdf))
        if "error" in coa:
            print(f"Skipped {pdf.name}: {coa['error']}")
            continue
        meta, analyses = coa["metadata"], coa["analyses"]
        key = meta.get("pdf_hash") or pdf.name
        if key in seen:
            continue
        seen.add(key)
        results = [{**r, "analysis": a} for a, block in analyses.items() for r in block.get("results", [])]
        yield {**meta, "results": results}

def summary(values):
    s = pd.Series(values)
    return [round(float(s.quantile(q)), 2) for q in (0.1, 0.5, 0.9)]

def add(data, wanted, rows):
    for row in rows:
        kind = row.get("product_type")
        if isinstance(kind, str) and "flower" not in kind.lower():
            continue
        # Fall back to an exact product-name match when the strain field is blank.
        key = next((norm(v) for v in (row.get("strain_name"), row.get("product_name"))
                    if isinstance(v, str) and norm(v) in wanted), None)
        if key is None:
            continue
        e = data[key]
        e["n"] += 1
        for field in ("thc", "cbd"):
            x = number(row.get(f"total_{field}"), 45)
            if x is not None:
                e[field].append(x)
        for r in as_list(row.get("results")):
            if isinstance(r, dict) and r.get("analysis") == "terpenes":
                x = number(r.get("value"), 10)
                label = r.get("key") or r.get("name")
                if x and label:
                    e["terps"][normalize_analyte_key(label)].append(x)

def finish(data):
    out = {}
    for key, e in data.items():
        if e["n"] < MIN_SAMPLES:
            continue
        item = {"n": e["n"]}
        for f in ("thc", "cbd"):
            if len(e[f]) >= MIN_SAMPLES:
                item[f] = {"r": summary(e[f]), "n": len(e[f])}
        if "thc" in item and "cbd" in item:
            thc, cbd = item["thc"]["r"][1], item["cbd"]["r"][1]
            item["type"] = "Type I" if thc and not cbd else calc_chemotype(thc, cbd)
        terps = [(t.replace("_", " "), summary(v)[1], len(v)) for t, v in e["terps"].items() if len(v) >= MIN_SAMPLES]
        item["terps"] = sorted(terps, key=lambda t: -t[1])[:3]
        out[key] = item
    return out

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--states", nargs="*", default=[])
    ap.add_argument("--files", nargs="*", default=[])
    ap.add_argument("--coa-dir")
    args = ap.parse_args()
    if not (args.states or args.files or args.coa_dir):
        ap.error("give --states, --files or --coa-dir")
    wanted = wanted_names()
    data = defaultdict(lambda: {"n": 0, "thc": [], "cbd": [], "terps": defaultdict(list)})
    for path in [*args.files, *download(args.states)]:
        add(data, wanted, read(path).to_dict("records"))
    if args.coa_dir:
        add(data, wanted, coa_rows(args.coa_dir))
    out = finish(data)
    if not out:
        raise SystemExit("No strain reached the sample minimum; lab.json was not changed.")
    Path("lab.json").write_text(json.dumps(out, separators=(",", ":")), encoding="utf-8")
    print(f"Wrote {len(out)} strains from {len(wanted)} names")

if __name__ == "__main__":
    main()
