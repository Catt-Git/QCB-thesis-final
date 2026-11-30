#!/usr/bin/env python3
"""03_9: four extra treatment analyses, and the thesis-style figures (no DRVI retraining).

Exploratory additions to treatment_programs_tum.py, chosen after its results were seen;
they read its tables and do not modify them. Run after it.

1. abundance  - share of malignant cells among the CD45- cells of each biopsy (inferCNV calls of
                03_1, all biopsies, no 20-cell floor), paired within patient over the three
                contrasts. Patients: the 26 whose epithelium passed the 10% gate (any malignant
                cell); also the 20 of the malignant subset.
2. global     - one sign-flip permutation test of the six a priori hypotheses together:
                statistic = mean over the six of the median paired change oriented by its
                expected sign; each patient's changes are sign-flipped together (keeps the
                correlation between programs). Also the PD1 pair and the four RT hypotheses.
3. phase      - share of S, G2M and cycling (S+G2M) malignant cells per biopsy (phase of 03_2,
                gene-based, independent of DRVI and of the signature lists), paired within
                patient, biopsies with >= 20 malignant cells as in 03_9.
4. family     - the 03_9 exploratory tests on the 22 programs only (60 tests, directions left
                out), BH over the 60 and BH per contrast.

Usage:
    export DATA_DIR=<data root>      # the folder holding shiao.h5ad and 03_tum/
    python3 treatment_extra_tum.py
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

STEP = "03_9_treatment"
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                                   # 03_drvi_tumoral_epi
sys.path.insert(0, str(HERE))
import treatment_common as T                         # noqa: E402  (contrasts, hypotheses, colors)

DATA = Path(os.environ.get("DATA_DIR", ROOT.parent / "datasets"))
TAB_IN = ROOT / "tables" / STEP              # the treatment_* tables of treatment_programs_tum.py
TAB_OUT = ROOT / "tables" / STEP
FIG_OUT = ROOT / "figures" / STEP
SUFFIX = "consensus_drvi_tum_64_nomt"
N_PERM = 100_000
SEED = 0
MIN_CD45NEG = 50          # biopsies with fewer CD45- cells give no malignant share


def paired(df: pd.DataFrame, value: str, later: str, earlier: str) -> pd.DataFrame:
    w = df.pivot_table(index=["cohort", "response"], columns="treatment", values=value)
    if later not in w or earlier not in w:
        return pd.DataFrame()
    d = (w[later] - w[earlier]).dropna().rename("delta").reset_index()
    return d


def wilcoxon_row(d: pd.DataFrame, name: str, contrast: str) -> dict:
    rec = {"readout": name, "contrast": contrast, "n_pairs": len(d)}
    if len(d) < T.MIN_PAIRS:
        return rec
    x = d["delta"].to_numpy(float)
    rec.update(median_delta=float(np.median(x)), n_up=int((x > 0).sum()),
               n_down=int((x < 0).sum()),
               p=float(wilcoxon(x).pvalue) if np.any(x != 0) else 1.0)
    for g in T.RESPONSES:
        xs = d.loc[d["response"] == g, "delta"]
        rec[f"n_{g}"] = len(xs)
        rec[f"median_delta_{g}"] = float(xs.median()) if len(xs) else np.nan
    return rec


def bh(p: pd.Series) -> np.ndarray:
    ok = p.notna()
    out = np.full(len(p), np.nan)
    out[ok.to_numpy()] = multipletests(p[ok], method="fdr_bh")[1]
    return out


def save(df: pd.DataFrame, name: str, note: str) -> None:
    TAB_OUT.mkdir(parents=True, exist_ok=True)
    path = TAB_OUT / f"{name}_{SUFFIX}.csv"
    with open(path, "w") as fh:
        fh.write(f"# {name} | {note}\n")
        df.to_csv(fh, index=False)
    print(f"[table] {path}")


def trajectories(df: pd.DataFrame, value: str, ylabel: str, fname: str, panels=None) -> None:
    """One thin line per patient, bold median per response group (the layout of Figure 19)."""
    panels = panels or [(None, value)]
    fig, axes = plt.subplots(1, len(panels), figsize=(4.2 * len(panels), 3.6), squeeze=False)
    x = {t: i for i, t in enumerate(T.TREATMENTS)}
    for ax, (title, col) in zip(axes[0], panels):
        for (pat, resp), g in df.groupby(["cohort", "response"]):
            g = g.set_index("treatment").reindex(T.TREATMENTS)[col].dropna()
            ax.plot([x[t] for t in g.index], g.values, color=T.RESPONSE_COLORS[resp],
                    alpha=0.35, lw=0.9, marker="o", ms=2.5)
        for resp, g in df.groupby("response"):
            med = g.groupby("treatment")[col].median().reindex(T.TREATMENTS)
            n = g["cohort"].nunique()
            ax.plot(range(3), med.values, color=T.RESPONSE_COLORS[resp], lw=2.6, marker="o",
                    ms=5, label=f"{resp} (n = {n})")
        ax.set_xticks(range(3), T.TREATMENTS)
        ax.set_ylabel(ylabel)
        if title:
            ax.set_title(title, fontsize=10, loc="left")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0][-1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    fig.tight_layout()
    FIG_OUT.mkdir(parents=True, exist_ok=True)
    path = FIG_OUT / f"{fname}_{SUFFIX}.png"
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] {path}")


# 1. abundance of malignant cells
def abundance() -> None:
    print("\n== 1. malignant share of the CD45- cells per biopsy")
    full = ad.read_h5ad(DATA / "shiao.h5ad", backed="r")
    obs = full.obs[["cohort", "treatment", "response", "fraction"]].copy()
    full.file.close()
    cnv = pd.read_csv(DATA / "03_tum" / "cnv_status.csv", usecols=["cell", "cnv_status"],
                      index_col=0)
    obs["malignant"] = cnv.reindex(obs.index)["cnv_status"].eq("malignant").to_numpy()
    neg = obs[obs["fraction"].astype(str) == "non_imm"]
    per = (neg.groupby(["cohort", "treatment", "response"], observed=True)
              .agg(n_cd45neg=("malignant", "size"), n_malignant=("malignant", "sum"))
              .reset_index())
    per["share"] = per["n_malignant"] / per["n_cd45neg"]
    gate = set(obs.loc[obs["malignant"], "cohort"].astype(str))
    counts = pd.read_csv(TAB_IN / f"treatment_cell_counts_{SUFFIX}.csv", comment="#")
    subset = set(counts["cohort"])
    per["cohort"] = per["cohort"].astype(str)
    per["treatment"] = per["treatment"].astype(str)
    per["response"] = per["response"].astype(str)
    per["gate_passed"] = per["cohort"].isin(gate)
    per["in_malignant_subset"] = per["cohort"].isin(subset)
    per["used"] = per["gate_passed"] & (per["n_cd45neg"] >= MIN_CD45NEG)
    save(per, "abundance_per_biopsy", "malignant cells / CD45- cells, every biopsy")
    rows = []
    for label, keep in (("gate_26", per["used"]),
                        ("subset_20", per["used"] & per["in_malignant_subset"])):
        sub = per[keep]
        print(f"  {label}: {sub['cohort'].nunique()} patients, {len(sub)} biopsies")
        for later, earlier in T.CONTRASTS:
            c = T.contrast_name(later, earlier)
            r = wilcoxon_row(paired(sub, "share", later, earlier), "malignant_share", c)
            r["patients"] = label
            rows.append(r)
    res = pd.DataFrame(rows)
    res["fdr"] = np.nan
    for label in res["patients"].unique():
        m = res["patients"] == label
        res.loc[m, "fdr"] = bh(res.loc[m, "p"])
    save(res, "abundance_paired_tests", "paired Wilcoxon of the malignant share, BH per patient set")
    print(res[["patients", "contrast", "n_pairs", "median_delta", "n_up", "n_down", "p", "fdr",
               "median_delta_NR", "median_delta_R1", "median_delta_R2"]]
          .round(3).to_string(index=False))
    med = (per[per["used"]].groupby(["response", "treatment"])["share"].median()
           .unstack().reindex(columns=T.TREATMENTS))
    print("  median share by group and timepoint:\n" + med.round(3).to_string())
    trajectories(per[per["used"]], "share", "malignant share of CD45- cells",
                 "abundance_trajectories")
    # who keeps a biopsy with >= 20 malignant cells at RTPD1 (the 03_9 floor)
    cc = counts.copy()
    cc["rtpd1_ge20"] = cc["RTPD1"] >= T.MIN_CELLS_PER_SAMPLE
    print("  malignant-subset patients with >= 20 malignant cells at RTPD1, by group:\n"
          + cc.groupby("response")["rtpd1_ge20"].agg(["sum", "size"]).to_string())


# 2. global test of the six a priori hypotheses
def global_test() -> None:
    print("\n== 2. sign-flip test of the a priori hypotheses together")
    pb = pd.read_csv(TAB_IN / f"treatment_pseudobulk_{SUFFIX}.csv", comment="#")
    pb = pb[(pb["kind"] == "program") & (pb["n_cells"] >= T.MIN_CELLS_PER_SAMPLE)]
    deltas = []
    for h in T.HYPOTHESES.itertuples():
        later, earlier = h.contrast.split("_vs_")
        d = paired(pb[pb["readout"] == h.program], "mean", later, earlier)
        d["oriented"] = d["delta"] * h.expected_sign
        d["program"] = h.program
        d["contrast"] = h.contrast
        deltas.append(d)
    D = pd.concat(deltas, ignore_index=True)
    pats = sorted(D["cohort"].unique())
    pid = D["cohort"].map({p: i for i, p in enumerate(pats)}).to_numpy()
    rng = np.random.default_rng(SEED)
    flips = rng.choice([-1.0, 1.0], size=(N_PERM, len(pats)))
    sets = {"all_six": list(T.HYPOTHESES["program"]),
            "pd1_two": ["HALLMARK_IFNG", "MP17_INTERFERON_MHC_II_1"],
            "rt_four": ["HALLMARK_IFNA", "MP19_EPITHELIAL_SENESCENCE",
                        "MP1_CELL_CYCLE_G2_M", "MP2_CELL_CYCLE_G1_S"],
            "rt_without_cycle": ["HALLMARK_IFNA", "MP19_EPITHELIAL_SENESCENCE"],
            "four_without_cycle": ["HALLMARK_IFNG", "MP17_INTERFERON_MHC_II_1",
                                   "HALLMARK_IFNA", "MP19_EPITHELIAL_SENESCENCE"]}
    rows = []
    for name, progs in sets.items():
        idx = [np.flatnonzero(D["program"].to_numpy() == p) for p in progs]
        vals = D["oriented"].to_numpy()

        def stat(sign_per_cell):
            return np.mean([np.median(vals[i] * sign_per_cell[..., i], axis=-1) for i in idx],
                           axis=0)

        obs = float(stat(np.ones(len(D))))
        null = stat(flips[:, pid])
        rows.append({"set": name, "n_hypotheses": len(progs),
                     "n_patients": D.loc[D["program"].isin(progs), "cohort"].nunique(),
                     "statistic_sd": obs,
                     "p_one_sided": (np.sum(null >= obs) + 1) / (N_PERM + 1),
                     "p_two_sided": (np.sum(np.abs(null) >= abs(obs)) + 1) / (N_PERM + 1)})
    res = pd.DataFrame(rows)
    save(res, "global_sign_flip", f"{N_PERM} patient-wise sign flips, seed {SEED}; statistic = "
         "mean of the median oriented paired changes (sd)")
    print(res.round(4).to_string(index=False))


# 3. cell cycle phase of the malignant cells
def phase() -> None:
    print("\n== 3. share of cycling malignant cells per biopsy")
    e = ad.read_h5ad(DATA / "03_tum" / "embed_drvi_tum_64_nomt.h5ad", backed="r")
    o = e.obs[["cohort", "treatment", "response", "phase"]].astype(str)
    e.file.close()
    per = (o.groupby(["cohort", "treatment", "response"])
             .agg(n=("phase", "size"), S=("phase", lambda s: (s == "S").mean()),
                  G2M=("phase", lambda s: (s == "G2M").mean()))
             .reset_index())
    per["cycling"] = per["S"] + per["G2M"]
    per = per[per["n"] >= T.MIN_CELLS_PER_SAMPLE]
    save(per, "phase_per_biopsy", "share of S, G2M and S+G2M malignant cells, biopsies >= 20 cells")
    rows = []
    for col in ("S", "G2M", "cycling"):
        for later, earlier in T.CONTRASTS:
            rows.append(wilcoxon_row(paired(per, col, later, earlier), f"share_{col}",
                                     T.contrast_name(later, earlier)))
    res = pd.DataFrame(rows)
    res["fdr"] = bh(res["p"])
    save(res, "phase_paired_tests", "paired Wilcoxon, BH over the 9 tests")
    print(res[["readout", "contrast", "n_pairs", "median_delta", "n_up", "n_down", "p", "fdr",
               "median_delta_NR", "median_delta_R1", "median_delta_R2"]]
          .round(3).to_string(index=False))
    trajectories(per, None, "share of malignant cells", "phase_trajectories",
                 panels=[("S phase", "S"), ("G2/M phase", "G2M"), ("S + G2/M", "cycling")])


# 4. the exploratory family on the programs only
def family() -> None:
    print("\n== 4. exploratory tests on the 22 programs only")
    d = pd.read_csv(TAB_IN / f"treatment_paired_tests_{SUFFIX}.csv", comment="#")
    e = d[(d["family"] == "exploratory") & (d["kind"] == "program")].copy()
    e["fdr_programs"] = bh(e["p"])
    e["fdr_programs_per_contrast"] = np.nan
    for c, g in e.groupby("contrast"):
        e.loc[g.index, "fdr_programs_per_contrast"] = bh(g["p"])
    cols = ["readout", "contrast", "n_pairs", "median_delta", "n_up", "p", "fdr",
            "fdr_programs", "fdr_programs_per_contrast"]
    save(e[cols], "programs_only_family", "03_9 exploratory program tests, BH over 60 and per contrast")
    print(f"  {len(e)} tests; min FDR over 60 = {e['fdr_programs'].min():.3f}; "
          f"FDR < 0.10: {(e['fdr_programs'] < 0.10).sum()}")
    top = e.sort_values("fdr_programs").head(8)[cols]
    print(top.round(3).to_string(index=False))
    print("  per contrast, FDR < 0.05:")
    print(e[e["fdr_programs_per_contrast"] < 0.05][cols].round(3).to_string(index=False))


# 5. figures in thesis style (no internal titles, no uncorrected p, letters A, B, ...)
LABELS = {"HALLMARK_IFNG": "IFN-γ response", "MP17_INTERFERON_MHC_II_1": "MP17 interferon/MHC-II",
          "HALLMARK_IFNA": "IFN-α response", "MP19_EPITHELIAL_SENESCENCE": "MP19 epithelial senescence",
          "MP1_CELL_CYCLE_G2_M": "MP1 G2/M", "MP2_CELL_CYCLE_G1_S": "MP2 G1/S"}


def thesis_axis(ax, df: pd.DataFrame, col: str, zero_line: bool, medians: bool = True) -> None:
    """Thin line per patient, bold cross-sectional median per response group (as Figure 19)."""
    from matplotlib.ticker import MaxNLocator
    x_of = {t: i for i, t in enumerate(T.TREATMENTS)}
    for _, g in df.groupby("cohort"):
        g = g.assign(x=g["treatment"].map(x_of)).sort_values("x")
        ax.plot(g["x"], g[col], color=T.RESPONSE_COLORS[g["response"].iloc[0]],
                lw=0.8, alpha=0.35, marker="o", ms=2.5, zorder=1)
    for k, resp in enumerate(T.RESPONSES if medians else ()):
        med = df[df["response"] == resp].groupby("treatment")[col].median().reindex(T.TREATMENTS)
        ax.plot(np.arange(3) + (k - 1) * 0.07, med.values, color=T.RESPONSE_COLORS[resp],
                lw=2.2, marker="o", ms=5.5, mec="white", mew=1.0, zorder=3)
    if zero_line:
        ax.axhline(0, color="0.75", lw=0.8, zorder=0)
    ax.set_xticks(range(3), T.TREATMENTS, fontsize=8)
    ax.set_xlim(-0.3, 2.3)
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.tick_params(axis="y", labelsize=7.5)
    ax.grid(axis="x", visible=False)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("0.6")


def thesis_legend(fig, df: pd.DataFrame, y: float) -> None:
    from matplotlib.lines import Line2D
    n = df.drop_duplicates("cohort")["response"].value_counts()
    h = [Line2D([], [], color=T.RESPONSE_COLORS[r], lw=2.2, marker="o", ms=5, mec="white",
                label=f"{r} (n = {n.get(r, 0)})") for r in T.RESPONSES]
    h.append(Line2D([], [], color="0.5", lw=0.8, alpha=0.6, marker="o", ms=2.5, label="one patient"))
    fig.legend(handles=h, loc="upper center", ncol=4, fontsize=8, frameon=False,
               bbox_to_anchor=(0.5, y), handlelength=2.2, columnspacing=1.6)


def letter(ax, s: str, label: str = "", y: float = 1.10) -> None:
    ax.text(-0.16, y, s, transform=ax.transAxes, fontsize=12, fontweight="bold", va="top")
    if label:
        ax.text(-0.02, y, label, transform=ax.transAxes, fontsize=8.5, va="top", color="0.15")


def save_thesis(fig, name: str) -> None:
    FIG_OUT.mkdir(parents=True, exist_ok=True)
    path = FIG_OUT / f"{name}_{SUFFIX}.png"
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[fig] {path}")


def thesis_figures() -> None:
    print("\n== 5. thesis figures")
    # Figure 18: malignant share, one panel
    ab = pd.read_csv(TAB_OUT / f"abundance_per_biopsy_{SUFFIX}.csv", comment="#")
    ab = ab[ab["used"]]
    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    thesis_axis(ax, ab, "share", zero_line=False)
    ax.set_ylim(-0.02, 1.0)
    ax.set_ylabel("malignant share of CD45- cells", fontsize=8.5)
    thesis_legend(fig, ab, y=1.06)
    fig.tight_layout()
    save_thesis(fig, "malignant_share_per_biopsy")

    # Cell cycle phases, three panels (not a thesis figure)
    ph = pd.read_csv(TAB_OUT / f"phase_per_biopsy_{SUFFIX}.csv", comment="#")
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4))
    for ax, (s, col, lab) in zip(axes, [("A", "S", "S phase"), ("B", "G2M", "G2/M phase"),
                                        ("C", "cycling", "S or G2/M phase")]):
        thesis_axis(ax, ph, col, zero_line=False)
        ax.set_ylabel("share of malignant cells", fontsize=8.5)
        letter(ax, s, lab)
    thesis_legend(fig, ph, y=1.09)
    fig.tight_layout(w_pad=2.5)
    save_thesis(fig, "cell_cycle_phase_share_per_biopsy")

    # Figure 19: the six a priori programs, FDR only
    pb = pd.read_csv(TAB_IN / f"treatment_pseudobulk_{SUFFIX}.csv", comment="#")
    pb = pb[(pb["kind"] == "program") & (pb["n_cells"] >= T.MIN_CELLS_PER_SAMPLE)]
    tests = pd.read_csv(TAB_IN / f"treatment_paired_tests_{SUFFIX}.csv", comment="#")
    def program_axis(ax, h) -> None:
        d = pb[pb["readout"] == h.program]
        thesis_axis(ax, d, "mean", zero_line=True)
        r = tests[(tests["readout"] == h.program) & (tests["contrast"] == h.contrast)].iloc[0]
        arrow = "↑" if h.expected_sign > 0 else "↓"
        # program name and hypothesis centred over the panel, no panel letter
        ax.text(0.5, 1.17, LABELS[h.program], transform=ax.transAxes, fontsize=8.5,
                va="top", ha="center", color="0.15")
        ax.text(0.5, 1.06, f"{h.contrast.replace('_vs_', ' vs ')}: expected {arrow}, "
                f"FDR = {r['fdr']:.2g}", transform=ax.transAxes, fontsize=7.5, va="top",
                ha="center", color="0.35")
        ax.set_ylabel("biopsy mean (sd)", fontsize=8.5)

    # all six together, without panel letters (the letters are added in the thesis)
    fig, axes = plt.subplots(2, 3, figsize=(10.5, 6.6))
    for ax, h in zip(axes.flat, T.HYPOTHESES.itertuples()):
        program_axis(ax, h)
    thesis_legend(fig, pb, y=1.05)
    fig.tight_layout(h_pad=3.6, w_pad=2.5)
    save_thesis(fig, "a_priori_programs_per_biopsy")

    # one figure per program, same panel size and legend
    for h in T.HYPOTHESES.itertuples():
        fig, ax = plt.subplots(figsize=(3.8, 3.4))
        program_axis(ax, h)
        thesis_legend(fig, pb, y=1.12)
        fig.tight_layout()
        save_thesis(fig, f"a_priori_program_per_biopsy_{h.program}")


ROW_LABELS = {"MP23_SECRETED_2": "MP23 secreted II", "HALLMARK_IFNG": "IFN-\u03b3 response",
              "MP17_INTERFERON_MHC_II_1": "MP17 interferon/MHC-II",
              "MP19_EPITHELIAL_SENESCENCE": "MP19 epithelial senescence", "MP13_EMT_2": "MP13 EMT-II",
              "LIM_STEM": "LIM_STEM", "MP5_STRESS": "MP5 stress", "HALLMARK_IFNA": "IFN-\u03b1 response",
              "MP8_PROTEASOMAL_DEGRADATION": "MP8 proteasomal degradation", "ESC_WONG": "ESC_WONG",
              "MP12_EMT_1": "MP12 EMT-I", "MP1_CELL_CYCLE_G2_M": "MP1 G2/M",
              "MP2_CELL_CYCLE_G1_S": "MP2 G1/S", "MP6_HYPOXIA": "MP6 hypoxia", "MP14_EMT_3": "MP14 EMT-III",
              "MP7_STRESS_IN_VITRO": "MP7 stress (in vitro)", "MP39_METAL_RESPONSE": "MP39 metal response",
              "MP22_SECRETED_1": "MP22 secreted I", "MP21_RESPIRATION": "MP21 respiration",
              "KEGG_APM": "KEGG_APM", "ESC_ASSOU": "ESC_ASSOU", "FMASC": "FMASC"}


def thesis_paired_heatmap() -> None:
    """Supplementary heatmap of the median paired change of the 22 programs: FDR marks only."""
    from matplotlib.patches import Rectangle
    res = pd.read_csv(TAB_IN / f"treatment_paired_tests_{SUFFIX}.csv", comment="#")
    d = res[res["kind"] == "program"]
    order = list(dict.fromkeys(d["readout"]))
    cols = ["PD1_vs_BASE", "RTPD1_vs_PD1", "RTPD1_vs_BASE"]

    def grid(c):
        return d.pivot(index="readout", columns="contrast", values=c).reindex(index=order, columns=cols)

    M, F, A = grid("median_delta"), grid("fdr"), grid("family")
    lim = float(np.nanmax(np.abs(M.to_numpy())))
    cell_w, cell_h, label_w = 0.95, 0.30, 2.0
    heat_w, heat_h = cell_w * 3, cell_h * len(order)
    top, bottom, cbar = 0.75, 0.15, 1.0
    fw, fh = label_w + heat_w + cbar, heat_h + top + bottom
    fig = plt.figure(figsize=(fw, fh))
    ax = fig.add_axes([label_w / fw, bottom / fh, heat_w / fw, heat_h / fh])
    cax = fig.add_axes([(label_w + heat_w + 0.25) / fw, bottom / fh, 0.13 / fw, min(heat_h, 2.6) / fh])
    im = ax.imshow(M.to_numpy(float), cmap=T.diverging_cmap(), vmin=-lim, vmax=lim, aspect="auto")
    ax.grid(False)
    for i in range(M.shape[0]):
        for j in range(3):
            v, f = M.iat[i, j], F.iat[i, j]
            mark = "*" if (not np.isnan(f) and f < 0.05) else ""
            v = 0.0 if abs(v) < 0.005 else v      # no "-0.00"
            ax.text(j, i, f"{v:+.2f}{mark}", ha="center", va="center", fontsize=7.5,
                    color="white" if abs(v) > 0.6 * lim else "0.15")
            if A.iat[i, j] == "a_priori":
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="0.1", lw=1.5))
    ax.set_xticks(range(3), [c.replace("_vs_", "\nvs ") for c in cols], fontsize=8)
    ax.set_yticks(range(len(order)), [ROW_LABELS.get(r, r) for r in order], fontsize=8)
    ax.tick_params(length=0)
    ax.xaxis.tick_top()
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("median paired change (sd)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    cb.outline.set_visible(False)
    save_thesis(fig, "paired_change_named_programs")


if __name__ == "__main__":
    if "--figures" in sys.argv:
        thesis_figures()
        thesis_paired_heatmap()
        sys.exit(0)
    abundance()
    global_test()
    phase()
    family()
    thesis_figures()
    thesis_paired_heatmap()
