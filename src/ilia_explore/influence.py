"""Leave-one-country-out: how much does a single country shape the results?

The country is removed before standardization, so the remaining 19 are
re-standardized and go through the same chain as the full run
(``pipeline.run``). The reduced run is then compared with the full one on the
countries they share.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

from . import clustering as cl
from . import pca as pc
from .pipeline import Run, run


def compare(full: Run, reduced: Run, n_pcs: int = 2) -> dict:
    """Agreement between a full run and a run without some countries.

    * Tucker congruence of PC1..PCn loadings (sign ignored);
    * correlation of the shared countries' PC scores (sign ignored);
    * Procrustes disparity of the PC1-PC2 maps (0 = same map up to rotation);
    * ARI between the full run's clusters and Ward clusters of the reduced run
      at the full run's k, on the shared countries.
    """
    keep = reduced.X.index
    cong = pc.loading_congruence(full.pca.loadings, reduced.pca.loadings, n_pcs)["tucker_congruence"]
    out = {
        "subindicators": reduced.X.shape[1],
        "pcs_retained": reduced.k_pc,
        "k_chosen": reduced.k,
        "k_gap_rule": cl.gap_k(reduced.evaluation),
    }
    for i in range(1, n_pcs + 1):
        p = f"PC{i}"
        out[f"{p}_explained"] = float(reduced.pca.explained[p])
        out[f"{p}_congruence"] = float(cong[p])
        out[f"{p}_score_corr"] = abs(float(np.corrcoef(full.pca.scores.loc[keep, p], reduced.pca.scores[p])[0, 1]))
    out["procrustes_disparity"] = pc.compare_maps(full.pca.scores, reduced.pca.scores, 2)[2]
    out["ari_at_full_k"] = adjusted_rand_score(pd.Series(full.ward, index=full.X.index)[keep],
                                               cl.ward_labels(reduced.S, full.k))
    return out


def labels_at_full_k(full: Run, reduced: Run) -> pd.Series:
    """Reduced run's Ward clusters at the full run's k, numbered like the full run's."""
    keep = reduced.X.index
    ref = pd.Series(full.ward, index=full.X.index)[keep].to_numpy()
    return pd.Series(cl.match_labels(ref, cl.ward_labels(reduced.S, full.k)), index=keep)


def leave_one_out(config: str, mode: str, countries: list[str], full: Run | None = None
                  ) -> tuple[pd.DataFrame, dict[str, Run]]:
    """Run without each country in turn. Returns the comparison table and the runs."""
    full = full or run(config, mode, bootstrap=False)
    runs, rows = {}, {}
    for c in countries:
        r = run(config, mode, bootstrap=False, drop=[c])
        runs[c] = r
        rows[c] = compare(full, r)
    table = pd.DataFrame(rows).T
    table.index.name = "left_out"
    return table, runs
