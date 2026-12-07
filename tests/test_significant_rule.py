"""'significant_subset' is the one definition of "significant".

The in-app counts, the run summaries and the plots all use it, so these
pin its edge cases -- particularly that a blank FDR (independent-filtered
or a Cook's outlier) is not silently counted as a hit. The significant
genes are not saved to a file of their own: the run's table holds every
gene, and the rule recorded with the run picks them.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from kosmic.de.de_analysis import significant_subset
from kosmic.paths import de_run_dir


def frame():
    return pd.DataFrame({
        "names": ["HIT", "SMALL_FC", "NOT_SIG", "NAN_FDR", "NEG_HIT"],
        "pvals_adj": [0.001, 0.001, 0.9, np.nan, 0.01],
        "logfoldchanges": [1.5, 0.1, 2.0, 3.0, -1.5],
    })


def test_applies_both_thresholds():
    out = significant_subset(frame(), fdr=0.05, lfc=0.25)
    assert set(out["names"]) == {"HIT", "NEG_HIT"}


def test_negative_fold_changes_count():
    out = significant_subset(frame(), fdr=0.05, lfc=0.25)
    assert "NEG_HIT" in set(out["names"])


def test_blank_fdr_is_not_significant():
    """An independent-filtered or Cook's-outlier gene has no p-value."""
    out = significant_subset(frame(), fdr=0.05, lfc=0.25)
    assert "NAN_FDR" not in set(out["names"])


def test_thresholds_are_honoured():
    assert len(significant_subset(frame(), fdr=0.05, lfc=3.0)) == 0
    assert len(significant_subset(frame(), fdr=1.0, lfc=0.0)) == 4  # NaN still out


def test_a_blank_fold_change_is_not_significant():
    df = frame()
    df.loc[0, "logfoldchanges"] = np.nan          # DESeq2 could not estimate it
    out = significant_subset(df, fdr=0.05, lfc=0.0)
    assert "HIT" not in set(out["names"])


def test_empty_and_none_are_passed_through():
    assert significant_subset(None) is None
    empty = pd.DataFrame()
    assert significant_subset(empty).empty


def test_frame_without_fdr_column_yields_nothing():
    df = pd.DataFrame({"names": ["A"], "logfoldchanges": [2.0]})
    assert significant_subset(df).empty


def test_result_is_a_copy():
    df = frame()
    out = significant_subset(df, fdr=0.05, lfc=0.25)
    out.loc[out.index[0], "names"] = "CHANGED"
    assert "CHANGED" not in set(df["names"])


# --- a batch run: counts from the table, no file of its own -----------------

def test_a_batch_run_counts_from_its_table_and_writes_no_significant_file(tmp_path):
    anndata = pytest.importorskip("anndata")
    from kosmic.de import batch as B

    rng = np.random.default_rng(0)
    rows = []
    for role, donors in (("disease", ["D1", "D2", "D3"]),
                         ("control", ["C1", "C2", "C3"])):
        for d in donors:
            for ct in ("Endothelial", "Fibroblast"):
                rows += [(d, role, ct)] * 30
    obs = pd.DataFrame(rows, columns=["donor", "_role", "cell_type"])
    obs["condition"] = np.where(obs["_role"] == "disease", "DCM", "Donor")
    obs.index = [f"c{i}" for i in range(len(obs))]
    adata = anndata.AnnData(
        X=rng.poisson(6, size=(len(obs), 40)).astype(np.float32),
        obs=obs, var=pd.DataFrame(index=[f"G{i}" for i in range(40)]))

    runs = B.run_de_by_cell_type(
        adata, "cell_type", "donor", "condition", tmp_path / "GSE1", "GSE1",
        de_method="deseq2", min_cells=10, detection_min_pct=0.0)

    for r in runs:
        table = pd.read_csv(r.de_path)
        assert len(significant_subset(table)) == r.n_significant
    folder = de_run_dir(tmp_path / "GSE1", "raw", "Endothelial")
    assert any(folder.glob("GSE1_Endothelial_DE_*.csv"))
    assert not list((tmp_path / "GSE1").rglob("*significant*"))
