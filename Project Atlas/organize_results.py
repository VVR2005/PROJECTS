#!/usr/bin/env python3
"""Combine every CSV in a run directory into one multi-sheet Excel workbook.

Usage:
  python organize_results.py --run runs/run_20261114_... [--out combined.xlsx]
"""
import argparse
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True, help="run directory")
    ap.add_argument("--out", help="output xlsx (default: <run>/combined_results.xlsx)")
    args = ap.parse_args()

    run = Path(args.run)
    if not run.is_dir():
        raise SystemExit(f"not a directory: {run}")

    csvs = sorted(run.rglob("*.csv"))
    if not csvs:
        raise SystemExit(f"no CSV files under {run}")

    out = Path(args.out) if args.out else run / "combined_results.xlsx"
    out.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(out, engine="openpyxl") as w:
        for c in csvs:
            try:
                df = pd.read_csv(c)
            except Exception as e:
                print(f"skip {c}: {e}")
                continue
            # sheet name = relative path without .csv, <=31 chars
            rel = c.relative_to(run).with_suffix("")
            name = str(rel).replace("/", "_")[:31]
            # ensure uniqueness
            base = name
            i = 2
            while name in w.sheets:
                name = f"{base[:28]}_{i}"
                i += 1
            df.to_excel(w, sheet_name=name, index=False)
            print(f"  added sheet: {name}  ({len(df)} rows, {len(df.columns)} cols)  <- {c.relative_to(run)}")

    # Organize: ensure subfolders exist for cleanliness
    for sub in ("docking", "prepared", "interactions", "reports"):
        (run / sub).mkdir(exist_ok=True)

    print(f"\nWrote {out}  ({len(csvs)} CSV(s) considered)")


if __name__ == "__main__":
    main()