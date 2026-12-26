"""Summarize Cannlytics lab results into lab.json for StrainFinder.

Usage: python build_lab.py cannabis_dataset_kaggle.csv results_ca.csv [more.csv or .xlsx]
Needs pandas (and openpyxl for .xlsx). Data: Cannlytics, CC BY 4.0.
"""
import ast, json, re, sys
from collections import defaultdict
import pandas as pd

MIN_SAMPLES = 5  # fewer than this is too thin to summarize

def norm(name):
    return re.sub(r"[-_\s]+", " ", str(name).lower()).strip()

def read(path):
    return pd.read_excel(path) if path.endswith(".xlsx") else pd.read_csv(path, low_memory=False)

def number(value, top):
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return x if 0 <= x <= top else None

def parse(results):
    for loader in (json.loads, ast.literal_eval):
        try:
            return loader(results)
        except (ValueError, SyntaxError, TypeError):
            pass
    return []

def summary(values):
    s = pd.Series(values)
    return [round(float(s.quantile(q)), 2) for q in (0.1, 0.5, 0.9)]

def main(names_file, lab_files):
    wanted = {norm(n) for n in read(names_file)["Strain"].dropna()}
    data = defaultdict(lambda: {"n": 0, "thc": [], "cbd": [], "terps": defaultdict(list)})
    for path in lab_files:
        frame = read(path)
        if "strain_name" not in frame:
            print(f"Skipped {path}: no strain_name column")
            continue
        if "product_type" in frame:  # concentrates would inflate potency
            frame = frame[frame["product_type"].astype(str).str.contains("flower", case=False)]
        for row in frame.to_dict("records"):
            key = norm(row.get("strain_name"))
            if key not in wanted:
                continue
            entry = data[key]
            entry["n"] += 1
            for field, col in (("thc", "total_thc"), ("cbd", "total_cbd")):
                x = number(row.get(col), 45)  # flower percentages only
                if x is not None:
                    entry[field].append(x)
            for r in parse(row.get("results")):
                if isinstance(r, dict) and r.get("analysis") == "terpenes":
                    x = number(r.get("value"), 10)
                    if x:
                        entry["terps"][r.get("name") or r.get("key")].append(x)
    out = {}
    for key, e in data.items():
        if e["n"] < MIN_SAMPLES:
            continue
        terps = [(name, summary(v)[1], len(v)) for name, v in e["terps"].items() if len(v) >= MIN_SAMPLES]
        out[key] = {"n": e["n"],
                    **{f: {"r": summary(e[f]), "n": len(e[f])} for f in ("thc", "cbd") if len(e[f]) >= MIN_SAMPLES},
                    "terps": sorted(terps, key=lambda t: -t[1])[:3]}
    with open("lab.json", "w", encoding="utf-8") as f:
        json.dump(out, f, separators=(",", ":"))
    print(f"Matched {len(out)} of {len(wanted)} strain names (at least {MIN_SAMPLES} flower samples each)")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
