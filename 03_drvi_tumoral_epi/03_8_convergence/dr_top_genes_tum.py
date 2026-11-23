#!/usr/bin/env python3
"""03_8, the top genes of chosen directions: one bar panel per direction.

For each direction asked for, the genes with the largest DRVI interpretability score (the
scores Route B reads: `embed.varm[OOD_combined_*]`, 03_3), highest first. Nothing is tested
here: the figure only shows which genes a direction acts on, and how strongly. Bars are red for
a + and blue for a - direction, as in dr_umap_tum.py. Each panel has its own x scale, because
the scores of two directions can differ by orders of magnitude and the weaker panel would be
empty; --share-x puts all panels on one scale, to compare the strength of the directions.

Default directions: the two pairs shown on the UMAP in the cluster figure of the thesis
(DR 11- with cluster 26, DR 19- with cluster 29). --picks takes every direction of STATE_PICKS
(dr_naming_tum.py) instead.

Writes
    figures/03_8_convergence/dr_top_genes_<directions>_consensus_<run>.png
    tables/03_8_convergence/dr_top_genes_<directions>_consensus_<run>.csv
        (direction, rank, gene, score; one row per bar)

Usage:
    export DATA_DIR=<data root>
    python3 dr_top_genes_tum.py
    python3 dr_top_genes_tum.py --dims "DR 11-,DR 19-,DR 33+" --n-top 15
    python3 dr_top_genes_tum.py --picks --share-x
"""

from __future__ import annotations

import argparse
import os
import sys
from types import SimpleNamespace

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

UTILS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "utils")
sys.path.insert(0, UTILS_DIR)
import signature_common as C          # noqa: E402

# The cluster -> direction pairs, from the step that curates them.
from dr_naming_tum import STATE_PICKS   # noqa: E402

STEP = "03_8_convergence"
# Same pseudo-collection as dr_naming: the output belongs to the run, not to a collection.
CONSENSUS = SimpleNamespace(name="consensus",
                            title="all three collections, read together")

# The two pairs of the cluster figure.
DEFAULT_DIMS = ("DR 11-", "DR 19-")
N_TOP = 10

# The saturated step of dr_umap_tum.py's ramps: red for a + direction, blue for a - one.
BAR_COLOUR = {"+": "#e5352a", "-": "#1f6fd0"}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dims", default=None,
                   help='comma-separated directions, e.g. "DR 11-,DR 19-" '
                        f'(default: {", ".join(DEFAULT_DIMS)})')
    p.add_argument("--picks", action="store_true",
                   help="every direction of STATE_PICKS, in cluster order")
    p.add_argument("--n-top", type=int, default=N_TOP, help=f"genes per direction (default {N_TOP})")
    p.add_argument("--share-x", action="store_true",
                   help="one x scale for all panels instead of one per panel")
    return p.parse_args()


def wanted_dims(args) -> list[str]:
    if args.picks and args.dims:
        sys.exit("--picks and --dims are alternatives: give one")
    if args.picks:
        return [d for _, dims in sorted(STATE_PICKS.items(), key=lambda kv: int(kv[0]))
                for d in dims]
    if args.dims:
        return [d.strip() for d in args.dims.split(",") if d.strip()]
    return list(DEFAULT_DIMS)


def cluster_of(dim: str) -> str | None:
    """The STATE_PICKS cluster a direction is tied to, if any."""
    return next((cl for cl, dims in STATE_PICKS.items() if dim in dims), None)


def top_genes(scores: pd.DataFrame, dims: list[str], n_top: int) -> pd.DataFrame:
    """Long table: the n_top genes of each direction, highest score first."""
    rows = []
    for dim in dims:
        top = scores[dim].sort_values(ascending=False).head(n_top)
        rows += [{"direction": dim, "rank": i + 1, "gene": g, "score": float(s)}
                 for i, (g, s) in enumerate(top.items())]
    return pd.DataFrame(rows)


def plot(top: pd.DataFrame, dims: list[str], share_x: bool):
    n_top = int(top.groupby("direction").size().max())
    fig, axes = plt.subplots(1, len(dims), figsize=(2.9 * len(dims), 0.27 * n_top + 1.1),
                             sharex=share_x, squeeze=False)
    for ax, dim in zip(axes[0], dims):
        sub = top[top["direction"] == dim].sort_values("rank", ascending=False)
        ax.barh(sub["gene"], sub["score"], color=BAR_COLOUR[dim[-1]], height=0.72)
        cluster = cluster_of(dim)
        ax.set_title(dim if cluster is None else f"{dim} (cluster {cluster})", fontsize=10)
        ax.set_xlabel("Gene score", fontsize=9)
        ax.tick_params(axis="y", length=0, labelsize=8.5)
        ax.tick_params(axis="x", labelsize=8)
        for label in ax.get_yticklabels():
            label.set_fontstyle("italic")
        ax.set_xlim(left=0)
        ax.margins(y=0.02)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    return fig


def main():
    args = parse_args()
    dims = wanted_dims(args)

    embed = ad.read_h5ad(C.EMBED_H5AD)
    hvg = ad.read_h5ad(C.HVG_H5AD, backed="r")
    gene_names = hvg.var_names.copy()
    hvg.file.close()
    assert embed.varm[f"{C.SCORE_KEY}_positive"].shape[1] == len(gene_names), \
        "the interpretability scores and the HVG panel have different numbers of genes"

    # genes x live directions, vanished ones dropped
    scores = C.interpretability_scores(embed, gene_names, key=C.SCORE_KEY)
    missing = [d for d in dims if d not in scores.columns]
    if missing:
        sys.exit(f"not a live direction of {C.RUN_ID}: {', '.join(missing)}")

    top = top_genes(scores, dims, args.n_top)
    slug = "_".join(C.dim_slug(d) for d in dims) if len(dims) <= 4 else f"{len(dims)}_directions"
    name = f"dr_top_genes_{slug}"

    path = C.table_dir(STEP) / f"{name}_{CONSENSUS.name}_{C.RUN_ID}.csv"
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"# dr_top_genes | top {args.n_top} genes per direction by {C.SCORE_KEY} "
                 f"| DRVI run {C.RUN_ID} | vanished dimensions PRUNED\n")
        top.to_csv(fh, index=False)
    print(f"[table] {path}  ({top.shape[0]} x {top.shape[1]})")

    for dim in dims:
        sub = top[top["direction"] == dim]
        print(f"{dim}: " + ", ".join(f"{g} ({s:.2f})" for g, s in zip(sub["gene"], sub["score"])))

    fig = plot(top, dims, args.share_x)
    C.savefig(name, STEP, CONSENSUS, fig=fig)
    plt.close(fig)


if __name__ == "__main__":
    main()
