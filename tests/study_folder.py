"""A small study folder laid out as KOSMIC writes one, for the tests of
Figure Export reading a study's saved data (ADR-014).

'make_study_folder' writes processed_data/<name>.h5ad, the study manifest
and, as the stages that read them arrive, the saved DE outputs. The h5ad
comes in the two forms real studies have:

- 'log': X log-normalised, the counts in layers['counts'] (and a
  'decontX_counts' layer), no uns['log1p'] -- as the DCM studies, so the
  reader must decide from the values.
- 'counts': the counts in X and no layers -- as a combined atlas.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

#: Genes named after real markers, so the bundled marker panels find them.
MARKER_GENES = ['PTPRC', 'CD3E', 'CD14', 'LYZ', 'PECAM1', 'VWF', 'COL1A1',
                'DCN', 'TNNT2', 'MYH7', 'ACTA2', 'MYH11']
N_CELLS, N_FILLER = 240, 48


def make_adata(form: str = 'log', seed: int = 0):
    """The study's AnnData in memory, before it is written."""
    import anndata as ad
    import scipy.sparse as sp

    rng = np.random.default_rng(seed)
    genes = MARKER_GENES + [f'G{i}' for i in range(N_FILLER)]
    counts = rng.negative_binomial(2, 0.3, size=(N_CELLS, len(genes))).astype(np.float32)
    counts[rng.random(counts.shape) < 0.6] = 0
    counts[0, 0] = 45                     # a count of 20 or more early on
    counts[5] = 0                         # a cell with no counts
    samples = np.repeat([f's{i}' for i in range(1, 7)], N_CELLS // 6)
    condition = np.where(np.isin(samples, ['s1', 's2', 's3']), 'Control', 'Disease')
    obs = pd.DataFrame({
        'sample': pd.Categorical(samples),
        'condition': pd.Categorical(condition),
        '_role': pd.Categorical(np.where(condition == 'Control', 'control', 'disease')),
        'cell_type': pd.Categorical(rng.choice(['Endothelial', 'Fibroblast', 'Myeloid'],
                                               N_CELLS)),
        'n_genes_by_counts': (counts > 0).sum(axis=1),
        'total_counts': counts.sum(axis=1),
        'pct_counts_mt': rng.random(N_CELLS) * 5,
    }, index=[f'cell{i}' for i in range(N_CELLS)])
    var = pd.DataFrame({'highly_variable': rng.random(len(genes)) < 0.3,
                        'means': counts.mean(axis=0),
                        'variances_norm': rng.random(len(genes)) * 3}, index=genes)
    csr = sp.csr_matrix(counts)
    if form == 'log':
        totals = counts.sum(axis=1, keepdims=True)
        lognorm = np.log1p(np.divide(counts * 1e4, totals, out=np.zeros_like(counts),
                                     where=totals > 0))
        a = ad.AnnData(X=sp.csr_matrix(lognorm.astype(np.float32)), obs=obs, var=var)
        a.layers['counts'] = csr
        a.layers['decontX_counts'] = sp.csr_matrix(np.floor(counts * 0.9))
    elif form == 'counts':
        a = ad.AnnData(X=csr, obs=obs, var=var)
    else:
        raise ValueError(form)
    a.obsm['X_umap'] = rng.normal(size=(N_CELLS, 2)).astype(np.float32)
    a.obsm['X_pca'] = rng.normal(size=(N_CELLS, 10)).astype(np.float32)
    a.obsp['connectivities'] = sp.random(N_CELLS, N_CELLS, density=0.02, format='csr',
                                         random_state=seed)
    a.uns['pca'] = {'variance_ratio': np.linspace(0.3, 0.01, 10)}
    a.uns['hvg'] = {'flavor': 'seurat_v3'}
    a.uns['role_map'] = {'Control': 'control', 'Disease': 'disease'}
    return a


def de_table(genes, seed: int = 0) -> pd.DataFrame:
    """A gene DE table with the columns the DE steps write."""
    rng = np.random.default_rng(seed)
    lfc = rng.normal(size=len(genes))
    p = rng.random(len(genes)) ** 3
    return pd.DataFrame({
        'names': list(genes), 'logfoldchanges': lfc,
        'pvals': p, 'pvals_adj': np.minimum(p * 4, 1.0), 'se': rng.random(len(genes)) + 0.1,
        'disease_samples': 3, 'control_samples': 3})


def write_de_outputs(study: Path) -> Path:
    """Saved DE outputs as KOSMIC writes them (ADR-015/016): per-cell-type
    runs in 'statistics/<counts>/<cell type>/' (one with the study name in
    lower case, as GSE174574 has), each with its record and pseudobulk
    (counts and donors); a whole-study run in 'statistics/<counts>/'; a
    batch summary whose 'de_path' column points to another computer; and
    the whole-study run's pathway scoring outputs in
    'pathway_scoring/<counts>/'."""
    from kosmic.de.batch import slugify_cell_type, write_pseudobulk
    from kosmic.de.fgsea import FGSEA_RESULTS_FILE, GSEA_LIBRARY_RESULTS_FILE
    from kosmic.de.pathway_scoring import save_per_donor_scores
    from kosmic.de.saved import save_run_record
    from kosmic.paths import de_downstream_dir, de_run_dir

    name = Path(study).name
    genes = MARKER_GENES + [f'G{i}' for i in range(N_FILLER)]
    rule = {'counts_source': 'raw', 'fdr': 0.05, 'lfc_threshold': 0.0}
    for i, (cell_type, prefix) in enumerate([('Endothelial', name), ('Fibroblast', name),
                                             ('Myeloid NN', name.lower())]):
        folder = de_run_dir(study, 'raw', cell_type)
        folder.mkdir(parents=True, exist_ok=True)
        acc = f'{prefix}_{slugify_cell_type(cell_type)}'
        de_path = folder / f'{acc}_DE_deseq2.csv'
        de_table(genes, seed=i).to_csv(de_path, index=False)
        save_run_record(de_path, {**rule, 'method': 'deseq2', 'cell_type': cell_type})
        write_pseudobulk(folder / f'{acc}_pseudobulk.csv', np.array([[1], [2]]),
                         pd.DataFrame({'sample': ['s1', 's4'],
                                       'condition': ['Control', 'Disease'],
                                       'n_cells': [10, 10],
                                       'role': ['control', 'disease']}), ['G0'])
    counts_dir = de_run_dir(study, 'raw')
    whole = counts_dir / f'{name}_DE_deseq2.csv'
    de_table(genes, seed=9).to_csv(whole, index=False)
    save_run_record(whole, {**rule, 'method': 'deseq2', 'cell_type': None})
    pd.DataFrame({
        'cell_type': ['Endothelial', 'Fibroblast'],
        'accession': [f'{name}_Endothelial', f'{name}_Fibroblast'],
        'status': ['ok', 'ok'],
        'de_path': [rf'C:\Users\someone\{name}\results\x_DE_deseq2.csv'] * 2,
    }).to_csv(counts_dir / f'{name}_by_cell_type_summary.csv', index=False)
    scoring = de_downstream_dir(study, 'raw', None)
    scoring.mkdir(parents=True, exist_ok=True)
    pw = pd.DataFrame({'names': ['Glycolysis', 'OXPHOS'], 'logfoldchanges': [0.5, -0.4],
                       'pvals': [0.01, 0.2], 'pvals_adj': [0.02, 0.3],
                       'se': [0.2, 0.25]})
    pw.to_csv(scoring / 'pathway_de_results.csv', index=False)
    pw.iloc[:1].to_csv(scoring / 'parent_pathway_de_results.csv', index=False)
    save_per_donor_scores(
        {'names': ['Glycolysis', 'OXPHOS'], 'matrix': np.array([[0.1, 0.4], [0.9, 0.2]]),
         'sample_df': pd.DataFrame({'sample': ['s1', 's4'],
                                    'condition': ['Control', 'Disease']})},
        scoring / 'pathway_scores_per_donor.csv')
    gsea = pd.DataFrame({'names': ['HALLMARK_A', 'HALLMARK_B'], 'nes': [1.8, -1.2],
                         'es': [0.5, -0.3], 'pvals': [0.001, 0.04],
                         'pvals_adj': [0.01, 0.2], 'leading_edge': ['VWF;PECAM1', 'LYZ']})
    gsea.to_csv(scoring / FGSEA_RESULTS_FILE, index=False)
    gsea.to_csv(scoring / GSEA_LIBRARY_RESULTS_FILE, index=False)
    return study


def make_study_folder(root: Path, name: str = 'StudyA', form: str = 'log') -> Path:
    """Write a study folder under 'root' and return it."""
    from kosmic.manifest import write_manifest
    from kosmic.paths import processed_data_dir, scaffold_study

    study = Path(root) / name
    scaffold_study(study)
    adata = make_adata(form)
    h5ad = processed_data_dir(study) / f'{name}.h5ad'
    adata.write_h5ad(h5ad)
    # The load and QC steps' cell counts, as the scRNA workflow records them
    # (QC Violins draws the limits, Cell Filtering the counts).
    from kosmic import provenance
    provenance.record_stage(h5ad.parent, name, 'load', {'n_cells': adata.n_obs + 20})
    provenance.record_stage(h5ad.parent, name, 'qc', {
        'min_genes': 1, 'max_genes': 0, 'min_counts': 1, 'max_counts': 0, 'max_mt': 4,
        'n_cells_before': adata.n_obs + 20, 'n_cells_after': adata.n_obs})
    write_manifest(
        study,
        dataset={'file': h5ad.name, 'n_cells': adata.n_obs, 'n_genes': adata.n_vars},
        semantics={'sample_column': 'sample', 'condition_column': 'condition',
                   'cell_type_column': 'cell_type',
                   'role_map': {'Control': 'control', 'Disease': 'disease'}})
    return study


def figure_workspace(*, scrna_adata=None, de=None, meta=None, study=None,
                     name: str = 'HeldStudy'):
    """A stand-in for FigureExportWorkspace, for page tests: the pages read
    their study through a real StudySource.

    'scrna_adata' is held by a stand-in scRNA workspace and 'de' (an object
    with the DE workspace's attribute names) is the DE workspace, both on
    'study'; 'study' defaults to an empty temporary folder called 'name'.
    'meta' is the Meta-Analysis workspace.
    """
    import tempfile
    from types import SimpleNamespace

    from kosmic.gui.figure_export.shared.study_source import StudySource
    if study is None:
        study = Path(tempfile.mkdtemp(prefix='kosmic_fig_')) / name
        study.mkdir()
    study = Path(study)
    scrna = (SimpleNamespace(current_adata=scrna_adata, current_project_dir=str(study))
             if scrna_adata is not None else None)
    if de is not None:
        de.project_dir = study
    src = StudySource(lambda: scrna, lambda: de)
    src.set_study(study)
    return SimpleNamespace(scrna_ws=scrna, de_ws=de, meta_ws=meta, source=src,
                           data_version=lambda: 0)


#: The gene sets 'complete_de_outputs' records for the first DE run.
GENE_SETS = {'Immune': ['PTPRC', 'CD3E', 'CD14', 'LYZ'],
             'Vascular': ['PECAM1', 'VWF', 'ACTA2', 'MYH11']}


def complete_de_outputs(study, *, counts_source='raw', details=True):
    """Add what the DE steps save since ADR-014: the first run's record
    (with its gene sets) and the GSEA curves."""
    from kosmic.de import saved
    run = saved.list_gene_de_runs(study)[0]
    saved.save_run_record(run.path, {
        'method': run.method, 'cell_type': run.cell_type, 'counts_source': counts_source,
        'sample_column': 'sample', 'condition_column': 'condition',
        'disease_label': 'Disease', 'control_label': 'Control', 'min_cells': 3,
        'pathway_gene_sets': GENE_SETS, 'geneset_label': '2 gene sets',
        'fdr': 0.05, 'lfc_threshold': 0.0})
    if details:
        from kosmic.de.fgsea import GSEA_LIBRARY_RESULTS_FILE
        saved.save_gsea_details(saved.downstream_dir(study) / GSEA_LIBRARY_RESULTS_FILE, {
            t: {'es': e, 'nes': n, 'RES': np.linspace(0, e, 50).tolist(), 'hits': [3, 10, 20]}
            for t, e, n in (('HALLMARK_A', 0.5, 1.8), ('HALLMARK_B', -0.3, -1.2))},
            'Hallmark')
    return run
