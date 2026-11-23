#!/usr/bin/env python3
"""03_3: DRVI's own top-gene figure, for chosen directions only (Figure 15 A-B).

Same figure as cell 40 of drvi_tum_64.ipynb (`model.plot_interpretability_scores(embed, adata)`,
saved as ood_interpretability_scores_<run>.png), restricted with DRVI's `dim_subset`. The
model is not reloaded: `DRVI.get_interpretability_scores` only reads the scores already stored
in the embedding (`embed.varm['OOD_combined_*']`) and the gene names of the training panel,
and `drvi.utils.plotting.plot_interpretability_scores` draws them, with DRVI's defaults
(10 genes, score threshold 0.1).

Writes (new files only)
    figures/03_3_drvi_tum_64_nomt/ood_interpretability_scores_<directions>_<run>.png

Usage:
    export DATA_DIR=<data root>
    python3 drvi_gene_scores_subset.py                       # DR 11-, DR 19-
    python3 drvi_gene_scores_subset.py --dims "DR 33+,DR 41-"
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PHASE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PHASE_DIR / "utils"))
import cell_set as CS  # noqa: E402

DEFAULT_DIMS = "DR 11-,DR 19-"


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dims", default=DEFAULT_DIMS)
    p.add_argument("--dpi", type=int, default=300)
    args = p.parse_args()
    dims = [d.strip() for d in args.dims.split(",") if d.strip()]

    from drvi.model import DRVI
    from drvi.utils.plotting import plot_interpretability_scores

    run_id = CS.run_id()
    embed = ad.read_h5ad(CS.tum_dir() / f"embed_{run_id}.h5ad")
    adata = ad.read_h5ad(CS.hvg_path(".h5ad"), backed="r")     # the panel DRVI was trained on
    # The method does not use the model itself, only embed and adata.
    scores = DRVI.get_interpretability_scores(None, embed, adata)
    missing = [d for d in dims if d not in scores.columns]
    if missing:
        sys.exit(f"not a live direction of {run_id}: {', '.join(missing)}")

    fig = plot_interpretability_scores(scores, dim_subset=dims, ncols=len(dims), show=False)
    out_dir = PHASE_DIR / "figures" / f"03_3_{run_id}"
    slug = "_".join(d.replace(" ", "") for d in dims)
    path = out_dir / f"ood_interpretability_scores_{slug}_{run_id}.png"
    fig.savefig(path, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] {path}")
    for d in dims:
        print(f"{d}: " + ", ".join(scores[d].nlargest(10).index.astype(str)))


if __name__ == "__main__":
    main()
