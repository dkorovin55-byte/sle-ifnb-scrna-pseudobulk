"""Paired pseudobulk differential expression utilities using PyDESeq2."""

import numpy as np
import pandas as pd
import scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def run_paired_pseudobulk_de(
    adata,
    cell_type: str,
    counts_layer: str = "counts",
    donor_col: str = "replicate",
    condition_col: str = "label",
    ref_level: str = "ctrl",
    test_level: str = "stim",
    min_total_count: int = 10,
) -> pd.DataFrame:
    """Aggregate validated raw counts per donor-condition and run paired PyDESeq2 (~ donor + condition)."""
    sub = adata[adata.obs["cell_type"] == cell_type].copy()
    if sub.n_obs == 0:
        raise ValueError(f"No cells found for cell_type={cell_type!r}.")

    # Require raw counts from counts_layer or explicitly validate .X (never silently round floats)
    raw = sub.layers[counts_layer] if counts_layer in sub.layers else sub.X
    vals = raw.data if sp.issparse(raw) else np.asarray(raw)
    if np.any(vals < 0) or not np.all(np.mod(vals, 1) == 0):
        raise ValueError(
            f"Expected non-negative integer raw counts (in layers[{counts_layer!r}] or .X), "
            "but found negative or non-integer values."
        )

    # Verify every donor within this cell type has both ref_level and test_level
    pair_check = sub.obs.groupby(donor_col, observed=True)[condition_col].nunique()
    if (pair_check < 2).any():
        missing = pair_check[pair_check < 2].index.tolist()
        raise ValueError(
            f"Paired design requires both {ref_level!r} and {test_level!r} per donor in {cell_type!r}; "
            f"incomplete donors: {missing}"
        )

    dense = raw.toarray() if sp.issparse(raw) else np.asarray(raw)
    counts_df = pd.DataFrame(dense, index=sub.obs_names, columns=sub.var_names)

    meta = sub.obs[[donor_col, condition_col]].copy()
    meta["sample_id"] = meta[donor_col].astype(str) + "_" + meta[condition_col].astype(str)

    pb_counts = counts_df.groupby(meta["sample_id"]).sum().astype(np.int64)
    pb_counts = pb_counts.loc[:, pb_counts.sum(axis=0) >= min_total_count]

    pb_meta = (
        meta.drop_duplicates("sample_id")
        .set_index("sample_id")
        .loc[pb_counts.index, [donor_col, condition_col]]
        .copy()
    )
    pb_meta[donor_col] = pb_meta[donor_col].astype(str)
    pb_meta[condition_col] = pd.Categorical(
        pb_meta[condition_col].astype(str),
        categories=[ref_level, test_level],
        ordered=True,
    )

    dds = DeseqDataSet(
        counts=pb_counts,
        metadata=pb_meta,
        design_factors=[donor_col, condition_col],
        ref_level=[condition_col, ref_level],
        refit_cooks=True,
        quiet=True,
    )
    dds.deseq2()

    stat_res = DeseqStats(
        dds,
        contrast=[condition_col, test_level, ref_level],
        quiet=True,
    )
    stat_res.summary()

    res_df = stat_res.results_df.dropna(subset=["padj"]).sort_values("padj")
    return res_df
