#!/usr/bin/env python3
"""03_8, the SMI clusters against the named programs, and one profile row per cluster.

For the STATE_PICKS clusters (one to one with a DR direction, SMI >= 0.7): the mean
within-patient z of each named program (03_6's z_ columns), as a heatmap, and a table with the
patient entropy, timepoint shares, top markers and ORA hits by family (from --states-de).
Descriptive and circular, as the rest of the cluster step: no test, no new annotation.

Outputs:
  figures/03_8_convergence/state_de_drvi_leiden_<res>/cluster_named_program_heatmap_*.png
  tables/03_8_convergence/state_cluster_profile_drvi_leiden_<res>_<run>.csv
  tables/03_8_convergence/state_program_means_drvi_leiden_<res>_<run>.csv

Usage:
    export DATA_DIR=<data root>
    python3 state_programs_tum.py
"""

from __future__ import annotations

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "utils"))
sys.path.insert(0, HERE)
import signature_common as C  # noqa: E402
import sig_collections as SC  # noqa: E402
from dr_naming_tum import STATE_PICKS  # noqa: E402
from leiden_smi_tum import load_partitions  # noqa: E402

CS = C.CS
STEP = "03_8_convergence"
N_MARKERS = 10       # as top_markers in state_cluster_summary
COLLECTIONS = ("scie", "emt", "gavish_tnbc")

# Family order of the columns: Gavish registry order, then the lab's two axes.
FAMILY_ORDER = ("cell_cycle", "chromatin", "stress", "proteostasis", "emt", "immune",
                "senescence", "metabolic", "detoxification", "secreted", "stemness",
                "epithelial", "hybrid", "mesenchymal", "emt_score")

# The 03_9 diverging ramp: blue <-> red, grey midpoint at z = 0.
DIVERGING = ("#184f95", "#6da7ec", "#f0efec", "#e98584", "#b02a29")
INK = "#222222"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--smi-resolution", type=float, default=CS.LEIDEN_RESOLUTION)
    p.add_argument("--dpi", type=int, default=300)
    return p.parse_args()


def family_of() -> dict[str, str]:
    """Signature -> family (the collection's axis), across the three collections."""
    out = {}
    for name in COLLECTIONS:
        coll = SC.GAVISH_TNBC if name == "gavish_tnbc" else SC.get(name)
        out.update(coll.axis_of)
    return out


def read_named_programs() -> list[str]:
    prog = pd.read_csv(C.table_dir(STEP) / f"program_dimensions_consensus_{C.RUN_ID}.csv",
                       comment="#")
    return prog["program"].tolist()


def read_z(programs: list[str]) -> pd.DataFrame:
    """Within-patient z of each named program, cells x programs (03_6's z_ columns)."""
    parts = []
    for name in COLLECTIONS:
        path = C.TUM_DIR / f"signature_scores_{name}_{C.RUN_ID}.csv"
        cols = pd.read_csv(path, nrows=0).columns
        want = [f"z_{p}" for p in programs if f"z_{p}" in cols]
        if want:
            parts.append(pd.read_csv(path, index_col=0, usecols=[cols[0], *want]))
    z = pd.concat(parts, axis=1)
    z.columns = [c[2:] for c in z.columns]
    missing = sorted(set(programs) - set(z.columns))
    if missing:
        sys.exit(f"no within-patient z for: {', '.join(missing)}")
    return z[programs]


def read_obs() -> pd.DataFrame:
    import h5py
    from anndata.io import read_elem
    # obs only, as leiden_smi_tum.load_partitions.
    with h5py.File(C.TUM_DIR / f"embed_{C.RUN_ID}.h5ad", "r") as f:
        obs = read_elem(f["obs"])
    obs.index = obs.index.astype(str)
    return obs[["cohort", "treatment"]].astype(str)


def entropy(shares: pd.Series, n_total: int) -> tuple[float, float]:
    """Shannon entropy of the patient shares, normalised by log(n patients), and exp(H)."""
    p = shares[shares > 0].to_numpy()
    h = float(-(p * np.log(p)).sum())
    return h / np.log(n_total), float(np.exp(h))


def ora_by_family(ora: pd.DataFrame, cl: str, fam: dict[str, str]) -> tuple[str, str]:
    hits = ora[(ora["gene_list"].astype(str) == cl) & ora["significant"]].sort_values("fdr_bh")
    if hits.empty:
        return "", ""
    hits = hits.assign(family=hits["Term"].map(fam).fillna("other"))
    fams = list(dict.fromkeys(hits["family"]))
    terms = "; ".join(f"{f}: " + ", ".join(hits.loc[hits["family"] == f, "Term"]) for f in fams)
    return ", ".join(fams), terms


def main():
    args = parse_args()
    res = args.smi_resolution
    key = f"drvi_leiden_{res}"
    tdir = C.table_dir(STEP)
    fdir = C.fig_dir(f"{STEP}/state_de_{key}")
    C.banner(f"03_8 - SMI clusters x named programs ({key})")

    lab = load_partitions(C.RUN_ID)[str(res)].astype(int).astype(str)
    obs = read_obs().reindex(lab.index)
    programs = read_named_programs()
    z = read_z(programs)
    common = lab.index.intersection(z.index)
    if len(common) != len(lab):
        sys.exit(f"scores cover {len(common):,} of {len(lab):,} cells: re-run 03_6")
    z = z.loc[lab.index]
    picks = list(STATE_PICKS)
    smi = pd.read_csv(tdir / f"smi_matches_{key}_{C.RUN_ID}.csv")
    smi = smi.assign(cluster=smi["cluster"].astype(str)).set_index("cluster")
    markers = pd.read_csv(tdir / f"state_markers_{key}_{C.RUN_ID}.csv")
    markers["cluster"] = markers["cluster"].astype(str)
    ora = pd.read_csv(tdir / f"state_ora_{key}_{C.RUN_ID}.csv")
    fam = family_of()
    n_patients = obs["cohort"].nunique()
    print(f"{len(lab):,} cells, {n_patients} patients, {len(picks)} SMI clusters, "
          f"{len(programs)} named programs")

    # profile table
    def tp_shares(m) -> dict:
        s = obs.loc[m, "treatment"].value_counts(normalize=True)
        return {f"share_{t}": float(s.get(t, 0.0)) for t in ("BASE", "PD1", "RTPD1")}

    rows = []
    for cl in picks:
        m = (lab == cl).to_numpy()
        pat = obs.loc[m, "cohort"].value_counts(normalize=True)
        h_norm, n_eff = entropy(pat, n_patients)
        mk = markers[markers["cluster"] == cl]
        fams, terms = ora_by_family(ora, cl, fam)
        rows.append({
            "cluster": cl, "direction": ", ".join(STATE_PICKS[cl]),
            "smi": float(smi.loc[cl, "smi"]) if cl in smi.index else np.nan,
            "n_cells": int(m.sum()), "n_patients": int((pat > 0).sum()),
            "top_patient": pat.index[0], "top_patient_share": float(pat.iloc[0]),
            "patient_entropy_norm": h_norm, "effective_patients": n_eff,
            **tp_shares(m),
            "n_up_markers": len(mk),
            "top_markers": ", ".join(mk["gene"].head(N_MARKERS)),
            "top_markers_share_patients_up": ", ".join(
                f"{v:.2f}" for v in mk["share_patients_up"].head(N_MARKERS)),
            "ora_families": fams, "ora_terms": terms,
        })
    # Reference row: the whole subset, so entropy and timepoint shares have a scale.
    pat_all = obs["cohort"].value_counts(normalize=True)
    h_all, n_eff_all = entropy(pat_all, n_patients)
    rows.append({"cluster": "all", "direction": "", "smi": np.nan, "n_cells": len(lab),
                 "n_patients": n_patients, "top_patient": pat_all.index[0],
                 "top_patient_share": float(pat_all.iloc[0]),
                 "patient_entropy_norm": h_all, "effective_patients": n_eff_all,
                 **tp_shares(np.ones(len(lab), bool))})
    prof = pd.DataFrame(rows).set_index("cluster")
    prof["n_up_markers"] = prof["n_up_markers"].astype("Int64")
    # Rows from the most patient-specific to the most shared.
    order = prof.drop(index="all").sort_values("top_patient_share", ascending=False).index.tolist()
    prof = prof.loc[order + ["all"]]
    out = tdir / f"state_cluster_profile_{key}_{C.RUN_ID}.csv"
    prof.to_csv(out)
    print(f"[table] {out}  ({prof.shape[0]} x {prof.shape[1]})")

    # cluster x program means
    means = z.groupby(lab.values).mean().loc[order]
    cols = sorted(programs, key=lambda p: (FAMILY_ORDER.index(fam[p]) if fam.get(p) in FAMILY_ORDER
                                           else len(FAMILY_ORDER), programs.index(p)))
    means = means[cols]
    out = tdir / f"state_program_means_{key}_{C.RUN_ID}.csv"
    means.rename_axis("cluster").to_csv(out)
    print(f"[table] {out}  ({means.shape[0]} x {means.shape[1]})")

    draw_heatmap(means, prof, fam, fdir / f"cluster_named_program_heatmap_{key}_{C.RUN_ID}.png",
                 args.dpi)

    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(prof[["direction", "n_cells", "top_patient", "top_patient_share",
                    "patient_entropy_norm", "share_BASE", "share_PD1", "share_RTPD1",
                    "ora_families"]].round(2).to_string())


def draw_heatmap(M: pd.DataFrame, prof: pd.DataFrame, fam: dict[str, str], path, dpi: int) -> None:
    cell_w, cell_h = 0.36, 0.42
    label_w, top, bottom, cbar = 2.6, 1.9, 0.7, 0.9
    heat_w, heat_h = cell_w * M.shape[1], cell_h * M.shape[0]
    fw, fh = label_w + heat_w + cbar, heat_h + top + bottom
    fig = plt.figure(figsize=(fw, fh))
    ax = fig.add_axes([label_w / fw, bottom / fh, heat_w / fw, heat_h / fh])
    cax = fig.add_axes([(label_w + heat_w + 0.2) / fw, bottom / fh, 0.12 / fw, heat_h / fh])

    V = M.to_numpy(float)
    lim = float(np.ceil(np.nanmax(np.abs(V)) * 10) / 10)
    cmap = LinearSegmentedColormap.from_list("div", DIVERGING)
    im = ax.imshow(V, cmap=cmap, vmin=-lim, vmax=lim, aspect="auto")
    ax.grid(False)
    for i in range(V.shape[0]):
        for j in range(V.shape[1]):
            ax.text(j, i, f"{V[i, j]:.1f}", ha="center", va="center", fontsize=5.6,
                    color="white" if abs(V[i, j]) > 0.6 * lim else "0.2")

    ylabels = [f"{cl}  ({prof.loc[cl, 'direction']}; {prof.loc[cl, 'n_cells']:,} cells; "
               f"{prof.loc[cl, 'top_patient'].replace('Patient', 'P')} "
               f"{prof.loc[cl, 'top_patient_share']:.0%})" for cl in M.index]
    ax.set_yticks(range(M.shape[0]), ylabels, fontsize=7)
    ax.set_xticks(range(M.shape[1]), M.columns, rotation=60, ha="left", fontsize=6.5,
                  rotation_mode="anchor")
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    # Family brackets under the heatmap.
    fams = [fam.get(c, "other") for c in M.columns]
    start = 0
    for j in range(1, len(fams) + 1):
        if j == len(fams) or fams[j] != fams[start]:
            ax.plot([start - 0.4, j - 0.6], [len(M) - 0.3] * 2, color="0.5", lw=0.8,
                    clip_on=False)
            # One-column families are angled so their names do not overlap.
            narrow = j - start == 1
            ax.text((start + j - 1) / 2, len(M) - 0.1, fams[start].replace("_", " "),
                    ha="right" if narrow else "center", va="top", fontsize=6, color="0.35",
                    rotation=35 if narrow else 0, rotation_mode="anchor")
            if j < len(fams):
                ax.axvline(j - 0.5, color="white", lw=1.5)
            start = j

    cb = fig.colorbar(im, cax=cax)
    cb.set_label("mean within-patient z", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    cb.outline.set_visible(False)
    fig.text(0.01, 1 - 0.12 / fh,
             "SMI clusters x named programs: mean within-patient z of the program score",
             fontsize=9, ha="left", va="top")
    fig.text(0.01, 0.08 / fh,
             "Rows: most patient-specific first (share of the top patient). Columns: programs "
             "named in 03_8, grouped by family.", fontsize=6.3, color="0.35", ha="left",
             va="bottom")
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] {path}")


if __name__ == "__main__":
    main()
