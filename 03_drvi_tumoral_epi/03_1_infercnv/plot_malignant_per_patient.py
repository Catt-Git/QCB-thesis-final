#!/usr/bin/env python3
"""03_1, malignant_per_patient.png: the call per patient, from the tables of call_malignant.ipynb.

Top: status shares of each patient's epithelium (100%). Bottom: malignant cells on a log scale,
with the 100-cell entry to the tumor subset. Patients ordered by outcome (kept, excluded, no
detectable tumor, not run), then by malignant cells. Called by the notebook after it writes
per_cohort_call.csv, or on its own.

Usage:
    python3 plot_malignant_per_patient.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

PHASE_DIR = Path(__file__).resolve().parent.parent
TABLE_DIR = PHASE_DIR / "tables" / "03_1_infercnv"
FIG_DIR = PHASE_DIR / "figures" / "03_1_infercnv"

# MIN_CELLS_PER_COHORT of utils/cell_set.py: a patient's cells enter the tumor subset.
MIN_MAL = 100

STATUS_ORDER = ["malignant", "borderline", "non_malignant", "not_tested"]
STATUS_COLORS = {"malignant": "#2ca02c", # tab:green, as in the 03_2 figures
                 "borderline": "#e0a84f",
                 "non_malignant": "#5f7fb0", "not_tested": "#cfcfcf"}
EXCLUDED_COLOR = "#9a9a9a"
OUTCOMES = ["kept", "excluded", "no_tumor", "not_run"]
INK = "#222222"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dpi", type=int, default=300)
    return p.parse_args()


def load() -> pd.DataFrame:
    """One row per patient: status counts and outcome, in plotting order."""
    c = pd.read_csv(TABLE_DIR / "per_cohort_call.csv", index_col=0)
    g = pd.read_csv(TABLE_DIR / "cohort_gate.csv", index_col=0)
    c["n_epi"] = c[STATUS_ORDER].sum(axis=1)
    gate = g["pass"].reindex(c.index)
    # kept_03_2 is the >= 100 rule; a failed gate leaves no call; Patient06 was never run.
    c["outcome"] = np.select(
        [c["kept_03_2"].astype(bool), gate.eq(True), gate.eq(False)],
        ["kept", "excluded", "no_tumor"], default="not_run")
    assert (c["kept_03_2"] == (c["malignant"] >= MIN_MAL)).all(), "kept_03_2 disagrees with MIN_MAL"
    c["_o"] = c["outcome"].map({o: i for i, o in enumerate(OUTCOMES)})
    return c.sort_values(["_o", "malignant", "n_epi"], ascending=[True, False, False]).drop(columns="_o")


def block_separators(ax, d: pd.DataFrame) -> None:
    edges = np.flatnonzero(d["outcome"].to_numpy()[1:] != d["outcome"].to_numpy()[:-1])
    for e in edges:
        ax.axvline(e + 0.5, color="0.7", lw=0.6, ls=(0, (2, 2)))


def draw(d: pd.DataFrame, dpi: int = 300) -> Path:
    # Light grid behind the bars, as in the 01 figures
    plt.rcParams.update({"axes.grid": True, "grid.color": ".8", "axes.axisbelow": True})
    fig, (top, bot) = plt.subplots(2, 1, figsize=(11, 6.2), sharex=True,
                                   gridspec_kw={"height_ratios": [1.5, 1], "hspace": 0.08})
    x = np.arange(len(d))

    # Status shares; the malignant segment is grey where the patient is not kept.
    shares = d[STATUS_ORDER].div(d["n_epi"], axis=0)
    bottom = np.zeros(len(d))
    for s in STATUS_ORDER:
        colors = [EXCLUDED_COLOR if s == "malignant" and o != "kept" else STATUS_COLORS[s]
                  for o in d["outcome"]]
        top.bar(x, shares[s], bottom=bottom, color=colors, width=0.8, edgecolor="white",
                linewidth=0.4, hatch="////" if s == "not_tested" else None)
        bottom += shares[s].to_numpy()
    top.set_ylim(0, 1)
    top.set_ylabel("share of epithelial cells")
    top.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))

    # log scale: a patient with no malignant cell has no bar, only a "0".
    m = d["malignant"].to_numpy()
    colors = np.array([STATUS_COLORS["malignant"] if o == "kept" else EXCLUDED_COLOR
                       for o in d["outcome"]])
    bot.bar(x[m > 0], m[m > 0], color=colors[m > 0], width=0.8)
    for xi in x[m == 0]:
        bot.text(xi, 1.25, "0", ha="center", va="bottom", fontsize=7, color="0.5")
    bot.set_yscale("log")
    bot.set_ylim(1, 2e4)
    bot.axhline(MIN_MAL, color=INK, lw=0.8, ls=(0, (4, 3)))
    bot.text(len(d) - 0.5, MIN_MAL * 1.15, f"{MIN_MAL} cells: entry to the tumor subset",
             ha="right", va="bottom", fontsize=7, color=INK)
    bot.set_ylabel("malignant cells (log)")

    bot.set_xticks(x)
    bot.set_xticklabels([p.replace("Patient", "P") for p in d.index], rotation=90, fontsize=7.5)
    for lab, o in zip(bot.get_xticklabels(), d["outcome"]):
        if o != "kept":
            lab.set_color("0.5")
    bot.set_xlim(-0.6, len(d) - 0.4)
    bot.tick_params(axis="x", length=0)
    for ax in (top, bot):
        block_separators(ax, d)
        ax.spines[["top", "right"]].set_visible(False)

    kept = d[d["outcome"] == "kept"]
    top.set_title(f"{len(kept)} patients with at least {MIN_MAL} malignant cells "
                  f"({kept['malignant'].sum():,} cells); bars total the patient's epithelial cells",
                  fontsize=9.5, loc="left")
    top.legend(handles=[
        Patch(color=STATUS_COLORS["malignant"], label=f"malignant (kept, >= {MIN_MAL})"),
        Patch(color=EXCLUDED_COLOR, label=f"malignant (excluded, < {MIN_MAL})"),
        Patch(color=STATUS_COLORS["borderline"], label="borderline"),
        Patch(color=STATUS_COLORS["non_malignant"], label="non-malignant"),
        Patch(facecolor=STATUS_COLORS["not_tested"], hatch="////", edgecolor="white",
              label="not tested")],
        frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.0, 1.0))

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    path = FIG_DIR / "malignant_per_patient.png"
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] {path}")
    return path


def main():
    # Headless only when run as a script: the notebook keeps its inline backend.
    matplotlib.use("Agg")
    args = parse_args()
    d = load()
    print(f"{len(d)} patients: " + ", ".join(
        f"{o} {n}" for o, n in d["outcome"].value_counts().reindex(OUTCOMES, fill_value=0).items()))
    draw(d, args.dpi)


if __name__ == "__main__":
    main()
