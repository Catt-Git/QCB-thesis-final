#!/usr/bin/env python3
"""03_9: frac_high per program and contrast, paired within the patient. Descriptive only.

frac_high is the share of a biopsy's malignant cells whose program readout is above 1 sd
(HIGH_Z of treatment_programs_tum.py), already in treatment_pseudobulk_*. Here, per program and
contrast, over the patients with both biopsies: the median share at each timepoint, the median
paired change and how many patients go up or down. No test.

Usage:
    export DATA_DIR=<data root>
    python3 frac_high_summary_tum.py
"""

from __future__ import annotations

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

import treatment_common as T
from treatment_common import C


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dpi", type=int, default=300)
    return p.parse_args()


def summarise(pb: pd.DataFrame, order: list[str]) -> pd.DataFrame:
    """One row per program x contrast: paired medians of frac_high (shares, 0-1)."""
    a_priori = set(zip(T.HYPOTHESES["program"], T.HYPOTHESES["contrast"]))
    rows = []
    for prog in order:
        d = pb[pb["readout"] == prog]
        for later, earlier in T.CONTRASTS:
            a = d[d["treatment"] == later].set_index("cohort")["frac_high"]
            b = d[d["treatment"] == earlier].set_index("cohort")["frac_high"]
            # Only patients with both biopsies, as the paired tests.
            common = a.index.intersection(b.index)
            delta = a.loc[common] - b.loc[common]
            name = T.contrast_name(later, earlier)
            rows.append({
                "readout": prog, "contrast": name, "n_pairs": len(common),
                "median_frac_high_earlier": float(b.loc[common].median()),
                "median_frac_high_later": float(a.loc[common].median()),
                "median_delta": float(delta.median()),
                "n_up": int((delta > 0).sum()), "n_down": int((delta < 0).sum()),
                "n_equal": int((delta == 0).sum()),
                "family": "a_priori" if (prog, name) in a_priori else "exploratory",
            })
    return pd.DataFrame(rows)


def fig_heatmap(s: pd.DataFrame, dpi: int) -> None:
    order = list(dict.fromkeys(s["readout"]))

    def grid(col):
        return s.pivot(index="readout", columns="contrast", values=col) \
            .reindex(index=order, columns=list(T.CONTRAST_NAMES))

    M = grid("median_delta") * 100     # percentage points
    E, L = grid("median_frac_high_earlier") * 100, grid("median_frac_high_later") * 100
    A, U, N = grid("family"), grid("n_up"), grid("n_pairs")
    lim = float(np.nanmax(np.abs(M.to_numpy())))

    # Same layout as paired_delta_programs, with wider cells for the two-line text.
    cell_w, cell_h = 1.25, 0.36
    label_w = 0.058 * max(map(len, order)) + 0.2
    heat_w, heat_h = cell_w * M.shape[1], cell_h * M.shape[0]
    top, bottom, cbar = 1.05, 0.6, 1.0
    fw, fh = label_w + heat_w + cbar, heat_h + top + bottom
    fig = plt.figure(figsize=(fw, fh))
    ax = fig.add_axes([label_w / fw, bottom / fh, heat_w / fw, heat_h / fh])
    cax = fig.add_axes([(label_w + heat_w + 0.2) / fw, bottom / fh,
                        0.12 / fw, min(heat_h, 2.5) / fh])
    im = ax.imshow(M.to_numpy(float), cmap=T.diverging_cmap(), vmin=-lim, vmax=lim,
                   aspect="auto")
    ax.grid(False)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.iat[i, j]
            ax.text(j, i, f"{v:+.1f}  ({E.iat[i, j]:.0f}→{L.iat[i, j]:.0f}%, "
                          f"{U.iat[i, j]:.0f}/{N.iat[i, j]:.0f} up)",
                    ha="center", va="center", fontsize=6.2,
                    color="white" if abs(v) > 0.6 * lim else "0.15")
            if A.iat[i, j] == "a_priori":
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="0.1", lw=1.4))
    n_pairs = N.max(axis=0).astype(int)
    ax.set_xticks(range(M.shape[1]), [f"{c.replace('_vs_', ' vs ')}\n{n_pairs[c]} pairs"
                                      for c in M.columns], fontsize=7.5)
    ax.set_yticks(range(M.shape[0]), M.index, fontsize=7)
    ax.tick_params(length=0)
    ax.xaxis.tick_top()
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("median paired change\n(percentage points)", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    cb.outline.set_visible(False)
    fig.text(0.01, 1 - 0.15 / fh, "Share of malignant cells above 1 sd, per biopsy: paired "
             "change per program (later minus earlier biopsy)", fontsize=9.5, ha="left", va="top")
    fig.text(0.01, 0.1 / fh,
             "Cell: median paired change in percentage points (median share earlier → later; "
             "patients up / pairs). Outlined: hypothesis fixed in advance. Descriptive, no test; "
             f"biopsies with >= {T.MIN_CELLS_PER_SAMPLE} malignant cells.",
             fontsize=6.3, color="0.35", ha="left", va="bottom", wrap=True)
    C.savefig("frac_high_paired_programs", T.STEP, T.CONSENSUS, fig=fig, dpi=dpi)
    plt.close(fig)


def main():
    args = parse_args()
    C.banner("03_9 - frac_high per program and contrast (descriptive)")
    pb = C.read_table("treatment_pseudobulk", T.CONSENSUS).reset_index()
    pb = pb[pb["kind"] == "program"]
    # Row order of paired_delta_programs, so the two figures read side by side.
    tests = C.read_table("treatment_paired_tests", T.CONSENSUS).reset_index()
    order = list(dict.fromkeys(tests.loc[tests["kind"] == "program", "readout"]))
    print(f"{pb['sample'].nunique()} biopsies, {len(order)} programs")

    s = summarise(pb, order)
    C.write_table(s, "treatment_frac_high_summary", T.CONSENSUS, index=False)
    ap = s[s["family"] == "a_priori"]
    print(ap.to_string(index=False, float_format="%.3f"))
    fig_heatmap(s, args.dpi)


if __name__ == "__main__":
    main()
