"""Reusable paired pseudobulk differential expression utilities for scRNA-seq."""

from __future__ import annotations

import anndata as ad
import pandas as pd
import scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def aggregate_pseudobulk(
    adata: ad.AnnData,
    cell_type: str,
    cell_type_col: str = "cell_type",
    donor_col: str = "replicate",
    condition_col: str = "label",
    counts_layer: str = "counts",
    min_total_count: int = 10,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw integer UMI counts per (donor, condition) for a single cell type."""
    sub = adata[adata.obs[cell_type_col] == cell_type].copy()
    raw = sub.layers[counts_layer] if counts_layer in sub.layers else sub.X
    if sp.issparse(raw):
        raw = raw.toarray()

    counts_df = pd.DataFrame(raw, index=sub.obs_names, columns=sub.var_names)
    meta = sub.obs[[donor_col, condition_col]].copy()
    meta["sample_id"] = (
        meta[donor_col].astype(str) + "__" + meta[condition_col].astype(str)
    )

    pb_counts = counts_df.groupby(meta["sample_id"]).sum().round().astype(int)
    pb_meta = (
        meta[["sample_id", donor_col, condition_col]]
        .drop_duplicates()
        .set_index("sample_id")
        .loc[pb_counts.index]
    )
    pb_counts = pb_counts.loc[:, pb_counts.sum(axis=0) >= min_total_count]
    return pb_counts, pb_meta


def run_paired_pseudobulk_de(
    adata: ad.AnnData,
    cell_type: str,
    donor_col: str = "replicate",
    condition_col: str = "label",
    treated_level: str = "stim",
    control_level: str = "ctrl",
    min_total_count: int = 10,
) -> pd.DataFrame:
    """Run paired PyDESeq2 (~ donor + condition) differential expression."""
    pb_counts, pb_meta = aggregate_pseudobulk(
        adata=adata,
        cell_type=cell_type,
        donor_col=donor_col,
        condition_col=condition_col,
        min_total_count=min_total_count,
    )
    dds = DeseqDataSet(
        counts=pb_counts,
        metadata=pb_meta,
        design=f"~ {donor_col} + {condition_col}",
        refit_cooks=True,
    )
    dds.deseq2()

    stat_res = DeseqStats(
        dds, contrast=[condition_col, treated_level, control_level]
    )
    stat_res.summary()
    return stat_res.results_df.dropna(subset=["padj"]).sort_values("padj")
