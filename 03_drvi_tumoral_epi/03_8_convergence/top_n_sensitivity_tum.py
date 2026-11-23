#!/usr/bin/env python3
"""03_8 sensitivity: compare the naming at top N decoder genes against the production top 200.

Reads the production tables (repo) and the runs of top_n_sensitivity.sh (one OUT_ROOT per N)
and writes two tables in tables/03_8_convergence/sensitivity_top_n/:
  top_n_summary_<run>.csv          one row per N: Route B hits and verdicts per collection,
                                   directions and programs named
  top_n_program_directions_<run>.csv  one row per program x N: its directions, and the change
                                   against top 200
  top_n_direction_names_<run>.csv  one row per direction: its programs (and families) at each N,
                                   so a relabel within a family is not read as a gain or a loss

Usage:
    export DATA_DIR=<data root>
    python3 top_n_sensitivity_tum.py --root $DATA_DIR/03_tum/sensitivity/top_n
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "utils"))
import signature_common as C  # noqa: E402
import sig_collections as SC  # noqa: E402

STEP = "03_8_convergence"
PROD_N = 200
COLLECTIONS = ("scie", "emt", "gavish_tnbc")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", required=True, help="folder holding one topN/ per sensitivity run")
    return p.parse_args()


def family_of() -> dict[str, str]:
    out = {}
    for c in (SC.get("scie"), SC.get("emt"), SC.GAVISH_TNBC):
        out.update(c.axis_of)
    return out


def read_run(table_root: Path) -> dict:
    t = table_root / STEP
    prog = pd.read_csv(t / f"program_dimensions_consensus_{C.RUN_ID}.csv", comment="#")
    prog["dirs"] = prog["dimensions"].str.split(", ")
    conv = {c: pd.read_csv(t / f"convergence_{c}_{C.RUN_ID}.csv", comment="#") for c in COLLECTIONS}
    return {"prog": prog, "conv": conv}


def summary_row(n: int, r: dict) -> dict:
    prog = r["prog"]
    dirs = {d for ds in prog["dirs"] for d in ds}
    row = {"n_top_genes": n, "programs_named": len(prog),
           "directions_named": len(dirs),
           "dimensions_named": len({re.sub(r"[+-]$", "", d) for d in dirs})}
    for c, df in r["conv"].items():
        row[f"{c}_B_significant"] = int(df["B_significant"].sum())
        row[f"{c}_convergent"] = int((df["verdict"] == "convergent").sum())
    row["programs"] = ", ".join(prog["program"])
    return row


def main():
    args = parse_args()
    root = Path(args.root)
    runs = {PROD_N: read_run(C.TABLE_DIR)}
    for d in sorted(root.glob("top*"), key=lambda p: int(p.name[3:])):
        runs[int(d.name[3:])] = read_run(d / "tables")
    if len(runs) == 1:
        sys.exit(f"no topN/ runs under {root}: run top_n_sensitivity.sh first")
    runs = dict(sorted(runs.items()))

    summ = pd.DataFrame([summary_row(n, r) for n, r in runs.items()]).set_index("n_top_genes")

    base = runs[PROD_N]["prog"].set_index("program")["dirs"].map(set)
    rows = []
    for n, r in runs.items():
        cur = r["prog"].set_index("program")["dirs"].map(set)
        for p in sorted(set(base.index) | set(cur.index)):
            now, ref = cur.get(p, set()), base.get(p, set())
            rows.append({"program": p, "n_top_genes": n,
                         "directions": ", ".join(sorted(now, key=C.dim_sort_key)),
                         "gained_vs_200": ", ".join(sorted(now - ref, key=C.dim_sort_key)),
                         "lost_vs_200": ", ".join(sorted(ref - now, key=C.dim_sort_key)),
                         "named": bool(now)})
    long = pd.DataFrame(rows)

    # Per direction: which programs (families) name it at each N.
    fam = family_of()
    per_dir = {}
    for n, r in runs.items():
        for _, row in r["prog"].iterrows():
            for d in row["dirs"]:
                per_dir.setdefault(d, {}).setdefault(n, []).append(row["program"])
    drows = []
    for d in sorted(per_dir, key=C.dim_sort_key):
        row = {"direction": d}
        for n in runs:
            progs = sorted(per_dir[d].get(n, []))
            row[f"programs_top{n}"] = ", ".join(progs)
            row[f"families_top{n}"] = ", ".join(sorted({fam.get(p, p) for p in progs}))
        fams = [row[f"families_top{n}"] for n in runs]
        row["status"] = ("stable" if len(set(fams)) == 1 else
                         "gained" if not row[f"families_top{PROD_N}"] else
                         "lost at some N" if "" in fams else "family changes")
        drows.append(row)
    dirs = pd.DataFrame(drows)

    out = C.table_dir(f"{STEP}/sensitivity_top_n")
    summ.to_csv(out / f"top_n_summary_{C.RUN_ID}.csv")
    long.to_csv(out / f"top_n_program_directions_{C.RUN_ID}.csv", index=False)
    dirs.to_csv(out / f"top_n_direction_names_{C.RUN_ID}.csv", index=False)
    print(f"[table] {out / f'top_n_direction_names_{C.RUN_ID}.csv'}")
    print(f"[table] {out / f'top_n_summary_{C.RUN_ID}.csv'}")
    print(f"[table] {out / f'top_n_program_directions_{C.RUN_ID}.csv'}")

    with pd.option_context("display.width", 220):
        print(summ.drop(columns=["programs"]).to_string())
    print("\ndirections whose naming changes with N:")
    print(dirs[dirs["status"] != "stable"][["direction", "status"] + [c for c in dirs if c.startswith("families_")]]
          .to_string(index=False))
    changed = long[(long["gained_vs_200"] != "") | (long["lost_vs_200"] != "")]
    print("\nchanges against top 200:")
    print(changed.to_string(index=False) if len(changed) else "none")


if __name__ == "__main__":
    main()
