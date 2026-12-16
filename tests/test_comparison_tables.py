"""ADR-021: Methods Comparison reads the saved results of one cell type or
every cell type and makes every comparison table from them."""
from __future__ import annotations

import time

import numpy as np
import pandas as pd
import pytest

from kosmic.comparison import inputs as ci
from kosmic.meta_analysis.io import discover_de_results
from kosmic.paths import meta_output_dir
from tests.study_folder import complete_de_outputs, make_study_folder, write_de_outputs
from tests.test_meta_saved import _save_merged, _write_run

STUDIES = ('StudyA', 'StudyB', 'StudyC')
COUNTS = 'original_counts'
NAMES = [f'{s}_Endothelial' for s in STUDIES]


def _table(genes, fdr, *, lfc=None, n_up=None, n_down=None, method='reml', extra=None):
    """A saved pooled table: FDR 'fdr' for every gene, lfc +1 unless given."""
    n = len(genes)
    lfc = np.ones(n) if lfc is None else np.asarray(lfc, float)
    out = pd.DataFrame({'names': genes, 'logfoldchanges': lfc, 'z_stat': lfc * 3,
                        'pvals_pooled': np.asarray(fdr, float) / 2,
                        f'pvals_{method}': np.asarray(fdr, float) / 2,
                        f'fdr_{method}': fdr, 'fdr': fdr,
                        'n_up': np.zeros(n, int) if n_up is None else n_up,
                        'n_down': np.zeros(n, int) if n_down is None else n_down})
    for k, v in (extra or {}).items():
        out[k] = v
    return out


def _project(root):
    project = root / 'Project'
    for name in STUDIES:
        complete_de_outputs(write_de_outputs(make_study_folder(project, name=name)))
    return project


@pytest.fixture
def project(tmp_path):
    return _project(tmp_path)


def _genes(project):
    found = discover_de_results(project)
    return list(pd.read_csv(found[0]['path'])['names'].astype(str))[:8]


def _write(project, stem, table, names=NAMES, cell_type='Endothelial'):
    _write_run(meta_output_dir(project, f'{COUNTS}/{cell_type}'), stem, table,
               {'de_method': 'analytical', 'study_names': names})
    time.sleep(0.02)


# -- Stage 1: the inputs of one cell type ---------------------------------------------

def test_every_saved_method_is_read_and_a_calibrated_run_kept_apart(project):
    genes = _genes(project)
    sig = [0.01, 0.01, 0.01, 0.5, 0.5, 0.5, 0.5, 0.5]
    _write(project, 'consensus_reml_cc', _table(genes, [0.01] * 8))
    # A run of two methods: SumRank is read from it; REML from its own run.
    both = _table(genes, [0.9] * 8, extra={'pvals_sumrank': 0.001, 'fdr_sumrank': 0.02})
    _write(project, 'consensus_reml_sumrank_analytical', both)
    _write(project, 'consensus_reml_analytical', _table(genes, sig))
    inp = ci.read_cell_type(project, COUNTS, 'Endothelial')
    assert inp.methods == ['ma_reml', 'ma_sumrank', 'ma_reml:cc']
    assert inp.labels['ma_reml:cc'] == 'REML (calibrated)'
    calls = inp.calls.set_index(['method', 'gene'])['call']
    assert calls['ma_reml'].sum() == 3                       # its single-method run
    assert calls['ma_sumrank'].all() and calls['ma_reml:cc'].all()
    source = {s.id: s for s in inp.sources}
    assert source['ma_reml'].path.name == 'consensus_reml_analytical.csv'
    assert 'pooled log2 fold change' in source['ma_sumrank'].note
    assert inp.genes == genes and inp.n_studies == 3


def test_a_run_pooling_other_studies_is_not_read(project):
    genes = _genes(project)
    _write(project, 'consensus_stouffer_analytical',
           _table(genes, [0.01] * 8, method='stouffer'), names=NAMES[:2])
    _write(project, 'consensus_sumrank_analytical', _table(genes, [0.01] * 8, method='sumrank'))
    _write(project, 'consensus_reml_analytical', _table(genes, [0.01] * 8))
    inp = ci.read_cell_type(project, COUNTS, 'Endothelial')
    assert inp.methods == ['ma_reml', 'ma_sumrank']


def test_merged_is_read_only_when_corrected_over_the_meta_analysis_genes(project):
    genes = _genes(project)
    _write(project, 'consensus_sumrank_analytical', _table(genes, [0.01] * 8, method='sumrank'))
    _write(project, 'consensus_reml_analytical', _table(genes, [0.01] * 8))
    inp = ci.read_cell_type(project, COUNTS, 'Endothelial')
    assert 'pb_merged' not in inp.methods
    assert inp.missing[0]['method'] == 'Merged pseudobulk'
    assert 'No saved merged pseudobulk run' in inp.missing[0]['reason']

    merged = pd.DataFrame({'names': genes[1:], 'logfoldchanges': -1.0, 'pvals': 0.001,
                           'pvals_adj': [0.01] * 7})
    _save_merged(project, scope='genome', table=merged)
    inp = ci.read_cell_type(project, COUNTS, 'Endothelial')
    assert 'pb_merged' not in inp.methods
    assert 'meta-analysis genes' in inp.missing[0]['reason']

    _save_merged(project, scope='meta_genes', table=merged)
    inp = ci.read_cell_type(project, COUNTS, 'Endothelial')
    assert inp.methods[0] == 'pb_merged' and not inp.missing
    rows = inp.calls[inp.calls['method'] == 'pb_merged'].set_index('gene')
    # The gene missing from the merged table is not tested and not called.
    assert not rows.loc[genes[0], 'tested'] and not rows.loc[genes[0], 'call']
    assert rows['call'].sum() == 7 and (rows.loc[genes[1:], 'direction'] == -1).all()
    assert inp.merged['fdr_scope'] == 'meta_genes'


def test_a_cell_type_without_a_run_or_two_methods_is_skipped(project):
    with pytest.raises(ci.SkippedCellType, match='No saved meta-analysis run'):
        ci.read_cell_type(project, COUNTS, 'Endothelial')
    _write(project, 'consensus_reml_analytical', _table(_genes(project), [0.01] * 8))
    with pytest.raises(ci.SkippedCellType, match='Fewer than two methods'):
        ci.read_cell_type(project, COUNTS, 'Endothelial')


def test_vote_counting_is_called_by_its_vote_pass_and_levels_come_from_the_run(project):
    genes = _genes(project)
    up = [3, 2, 1, 0, 0, 1, 0, 0]
    down = [0, 0, 0, 3, 0, 1, 0, 0]
    _write(project, 'consensus_reml_analytical', _table(genes, [0.01] * 8, n_up=up, n_down=down))
    vote = _table(genes, [0.01] * 8, method='vote_count', n_up=up, n_down=down,
                  extra={'vote_pass': [True, False] * 4, 'n_tested': 3})
    _write(project, 'consensus_vote_count_analytical', vote)
    inp = ci.read_cell_type(project, COUNTS, 'Endothelial')
    assert inp.methods == ['ma_reml', 'ma_vote']
    calls = inp.calls[inp.calls['method'] == 'ma_vote']
    assert list(calls['call']) == [True, False] * 4
    assert list(inp.votes['level']) == ['3/3', '2/3', '1/3', '3/3', '0/3', 'conflict',
                                        '0/3', '0/3']


def test_method_ids_and_labels():
    assert ci.method_id('vote_count') == 'ma_vote'
    assert ci.method_key('ma_vote') == 'vote_count'
    assert ci.method_key('ma_reml:cc') == 'reml:cc'
    assert ci.method_label('ma_sumrank_top50') == 'SumRank (best 50% of studies)'
    assert ci.method_order(['ma_reml:cc', 'ma_vote', 'ma_sumrank', 'pb_merged', 'ma_reml',
                            'ma_stouffer']) == [
        'pb_merged', 'ma_reml', 'ma_stouffer', 'ma_sumrank', 'ma_vote', 'ma_reml:cc']


# -- Stage 2: the tables of one cell type ---------------------------------------------

def _hand_made(project):
    """Merged, REML and Stouffer over 8 genes with known calls:

    gene   merged  REML  Stouffer  level
    g0     up      up    up        3/3
    g1     up      up    up        2/3
    g2     up      .     up        1/3
    g3     down    .     down      conflict
    g4     .       up    .         0/3
    g5..7  .       .     .         0/3   (merged has no result for g7)
    """
    from kosmic.comparison.tables import cell_type_tables
    genes = _genes(project)
    up = [3, 2, 1, 1, 0, 0, 0, 0]
    down = [0, 0, 0, 1, 0, 0, 0, 0]
    reml = [0.01, 0.01, 0.5, 0.5, 0.01, 0.5, 0.5, 0.5]
    stouffer = [0.01, 0.01, 0.01, 0.01, 0.5, 0.5, 0.5, 0.5]
    lfc = [1, 1, 1, -1, 1, 1, 1, 1]
    _write(project, 'consensus_reml_analytical',
           _table(genes, reml, lfc=lfc, n_up=up, n_down=down))
    _write(project, 'consensus_stouffer_analytical',
           _table(genes, stouffer, lfc=lfc, method='stouffer', n_up=up, n_down=down))
    merged = pd.DataFrame({'names': genes[:7], 'logfoldchanges': lfc[:7], 'pvals': 0.001,
                           'pvals_adj': [0.01, 0.01, 0.01, 0.01, 0.5, 0.5, 0.5]})
    _save_merged(project, scope='meta_genes', table=merged)
    return genes, cell_type_tables(ci.read_cell_type(project, COUNTS, 'Endothelial'))


def test_the_summary_counts_calls_over_the_meta_analysis_genes(project):
    genes, t = _hand_made(project)
    s = t.summary.set_index('method')
    assert list(s.index) == ['pb_merged', 'ma_reml', 'ma_stouffer']
    assert (s['genes compared'] == 8).all()
    assert s.loc['pb_merged', ['n tested', 'n called', 'n up', 'n down']].tolist() == [7, 4, 3, 1]
    assert s.loc['ma_reml', 'n called'] == 3
    assert s.loc['ma_stouffer', '% of genes compared'] == pytest.approx(50)
    assert t.calls.loc[genes[3], 'pb_merged direction'] == -1
    assert not t.calls.loc[genes[7], 'pb_merged call']
    # Of each method's genes, those with the same sign in every study.
    for mid in s.index:
        called = t.calls.index[t.calls[f'{mid} call']]
        same = int(t.genes.loc[called, 'same_direction'].fillna(False).astype(bool).sum())
        assert s.loc[mid, 'n same direction'] == same
        assert s.loc[mid, '% same direction'] == pytest.approx(100 * same / len(called))
        effect = t.genes.loc[called, 'reml_effect'].abs().dropna()
        if len(effect):
            assert s.loc[mid, 'median abs reml log2fc'] == pytest.approx(effect.median())


def test_two_methods_split_the_genes_into_both_and_each_alone(project):
    from openpyxl import load_workbook

    from kosmic.comparison.saving import (
        cell_type_folder, counts_folder, load_tables, save_all, two_method_rows,
    )
    from kosmic.comparison.tables import all_cell_type_tables
    _genes, t = _hand_made(project)
    save_all(project, all_cell_type_tables(project, COUNTS))
    # Every pair of methods is saved once, three rows each.
    saved = pd.read_csv(counts_folder(project, COUNTS) / 'two_methods.csv')
    n = len(t.methods)
    assert len(saved) == 3 * n * (n - 1) // 2
    assert set(saved['cell_type']) == {'Endothelial'}
    tables = load_tables(cell_type_folder(project, COUNTS, 'Endothelial'))
    out = two_method_rows(tables, 'pb_merged', 'ma_reml').set_index('group')
    # Asked the other way round, the same rows with A and B swapped.
    back = two_method_rows(tables, 'ma_reml', 'pb_merged').set_index('group')
    assert list(back.index) == ['both', 'a_only', 'b_only']
    assert back.loc['a_only', 'label'] == out.loc['b_only', 'label'] == 'REML, not Merged pseudobulk'
    assert back.loc['a_only', 'n called'] == out.loc['b_only', 'n called']
    # The workbook: the table, then its range across cell types.
    book = load_workbook(counts_folder(project, COUNTS) / 'comparison.xlsx')
    assert {'Two methods', 'Two method range'} <= set(book.sheetnames)
    rng = book['Two method range']
    assert [c.value for c in rng[1]][:4] == ['Genes called by', 'Cell types',
                                             'Same direction (%) min', 'Same direction (%) max']
    assert '_xlfn.MINIFS(' in rng['C2'].value and "'Two methods'!" in rng['C2'].value
    s = t.summary.set_index('method')['n called']
    assert out.loc['both', 'n called'] + out.loc['a_only', 'n called'] == s['pb_merged']
    assert out.loc['both', 'n called'] + out.loc['b_only', 'n called'] == s['ma_reml']
    assert out.loc['a_only', 'label'] == 'Merged pseudobulk, not REML'
    both = t.calls.index[t.calls['pb_merged call'] & t.calls['ma_reml call']]
    same = int(t.genes.loc[both, 'same_direction'].fillna(False).astype(bool).sum())
    assert out.loc['both', 'n same direction'] == same
    effect = t.genes.loc[both, 'reml_effect'].abs().dropna()
    if len(effect):
        assert out.loc['both', 'median abs reml log2fc'] == pytest.approx(effect.median())


def test_method_groups_count_genes_called_by_exactly_each_combination(project):
    _genes_, t = _hand_made(project)
    g = t.method_groups.set_index('methods')['genes']
    assert g['pb_merged + ma_reml + ma_stouffer'] == 2
    assert g['pb_merged + ma_stouffer'] == 2
    assert g['ma_reml'] == 1 and 'pb_merged' not in g
    assert g.sum() == 5


def test_pairwise_gives_the_nesting_percentages(project):
    _genes_, t = _hand_made(project)
    pw = t.pairwise.set_index(['method_a', 'method_b'])
    row = pw.loc[('pb_merged', 'ma_reml')]
    assert (row['n_a'], row['n_b'], row['n_both']) == (4, 3, 2)
    assert row['pct_a_in_b'] == pytest.approx(50)
    assert row['pct_b_in_a'] == pytest.approx(200 / 3)
    assert pw.loc[('pb_merged', 'ma_stouffer'), 'pct_a_in_b'] == pytest.approx(100)
    assert (pw['n_same_direction'] == pw['n_both']).all()


def test_study_support_counts_each_methods_genes_by_level(project):
    _genes_, t = _hand_made(project)
    s = t.study_support.set_index('method')
    assert s.loc['genes', ['0/3 n', '1/3 n', '2/3 n', '3/3 n', 'conflict n']].tolist() == \
        [4, 1, 1, 1, 1]
    merged = s.loc['pb_merged']
    assert merged[['0/3 n', '1/3 n', '2/3 n', '3/3 n', 'conflict n']].tolist() == [0, 1, 1, 1, 1]
    assert merged['n called'] == 4 and merged['3/3 %'] == pytest.approx(25)
    both = s.loc['ma_reml+ma_stouffer']
    assert both['label'] == 'REML + Stouffer' and both['n called'] == 2
    # Merged pseudobulk is never combined with the pooling methods.
    assert not any('pb_merged' in m and '+' in m for m in s.index)


def test_method_groups_and_gene_summaries_are_made(project):
    _genes_, t = _hand_made(project)
    assert t.genes is not None and len(t.genes) == 8
    groups = t.method_groups.set_index('methods')['genes']
    assert groups['pb_merged + ma_reml + ma_stouffer'] == 2


# -- Stage 3: every cell type ---------------------------------------------------------

def test_every_cell_type_is_stacked_and_what_is_left_out_is_listed(project):
    from kosmic.comparison.tables import all_cell_type_tables
    _hand_made(project)
    genes = _genes(project)
    # Fibroblast: two methods, no merged run. Myeloid NN has no meta run.
    _write(project, 'consensus_reml_analytical', _table(genes, [0.01] * 8),
           names=[f'{s}_Fibroblast' for s in STUDIES], cell_type='Fibroblast')
    _write(project, 'consensus_sumrank_analytical', _table(genes, [0.01] * 8, method='sumrank'),
           names=[f'{s}_Fibroblast' for s in STUDIES], cell_type='Fibroblast')
    out = all_cell_type_tables(project, COUNTS)
    assert out.cell_types == ['Endothelial', 'Fibroblast']
    assert set(out.summary['cell_type']) == {'Endothelial', 'Fibroblast'}
    assert out.pairwise.columns[0] == 'cell_type'
    skipped = out.skipped.set_index('cell_type')
    assert skipped.loc['Fibroblast', 'method'] == 'Merged pseudobulk'
    assert 'No saved meta-analysis run' in skipped.loc['Myeloid NN', 'reason']
    assert len(out.study_support[out.study_support['cell_type'] == 'Fibroblast']) == 4


# -- Stage 4: saving ------------------------------------------------------------------

def _evaluate(book, sheet, ref):
    """The value of a cell, evaluating the workbook's ROUND share formulas
    and MIN/MAX, enough to check them without a spreadsheet program."""
    import re
    value = book[sheet][ref].value
    if not isinstance(value, str) or not value.startswith('='):
        return value
    m = re.fullmatch(r'=(MIN|MAX)\(([A-Z]+)(\d+):[A-Z]+(\d+)\)', value)
    if m:
        vals = [_evaluate(book, sheet, f'{m.group(2)}{r}')
                for r in range(int(m.group(3)), int(m.group(4)) + 1)]
        vals = [v for v in vals if isinstance(v, (int, float))]
        return (min if m.group(1) == 'MIN' else max)(vals)
    m = re.search(r'ROUND\(([^/]+)/([^*]+)\*100,(\d)\)', value)

    def cell(text):
        if '!' in text:
            s, r = text.split('!')
            return _evaluate(book, s.strip("'"), r)
        return _evaluate(book, sheet, text)
    den = cell(m.group(2))
    return '' if not den else round(cell(m.group(1)) / den * 100, int(m.group(3)))


def test_saving_writes_every_table_and_a_traceable_workbook(project):
    import json

    from openpyxl import load_workbook

    from kosmic.comparison.saving import save_all
    from kosmic.comparison.tables import all_cell_type_tables
    from kosmic.paths import comparison_output_dir
    _hand_made(project)
    root = comparison_output_dir(project, COUNTS)
    # What earlier comparisons left: an ADR-017 folder, a folder of the
    # first ADR-021 layout holding a file of the user's, and a cell type
    # this run does not compare.
    earlier = root / 'Endothelial'
    earlier.mkdir(parents=True)
    (earlier / 'results.csv').write_text('gene\n', encoding='utf-8')
    kept = root / 'All_Cell_Types'
    kept.mkdir()
    (kept / 'params.json').write_text('{}', encoding='utf-8')
    (kept / 'notes.txt').write_text('mine', encoding='utf-8')
    gone = root / 'cell_types' / 'Fibroblast'
    gone.mkdir(parents=True)
    (gone / 'calls.csv').write_text('gene\n', encoding='utf-8')
    folder = save_all(project, all_cell_type_tables(project, COUNTS))
    assert folder == root
    assert not earlier.exists() and not gone.exists()
    assert sorted(p.name for p in kept.iterdir()) == ['notes.txt']
    one = root / 'cell_types' / 'Endothelial'
    assert sorted(p.name for p in one.iterdir()) == ['calls.csv', 'genes.csv', 'params.json']
    for name in ('summary.csv', 'pairwise.csv', 'study_support.csv', 'skipped.csv',
                 'method_groups.csv', 'params.json', 'comparison.xlsx', 'provenance.json'):
        assert (folder / name).is_file(), name

    params = json.loads((one / 'params.json').read_text(encoding='utf-8'))
    assert params['gene_set'] == "the genes the cell type's meta-analysis tested"
    assert params['n_genes_compared'] == 8 and params['format'] == 'ADR-021'
    assert all(i['modified'] for i in params['inputs'])

    book = load_workbook(folder / 'comparison.xlsx')
    assert book.sheetnames[:9] == ['About', 'Summary', 'Skipped', 'Method groups',
                                   'Method group range', 'Two methods', 'Two method range',
                                   'Pairwise', 'Nesting']
    # Every cell type's method groups, and per group the range across them.
    groups = pd.read_csv(folder / 'method_groups.csv')
    assert set(groups['cell_type']) == {'Endothelial'}
    assert 'Merged pseudobulk + REML + Stouffer' in set(groups['label'])
    rng = book['Method group range']
    assert [c.value for c in rng[1]][:4] == ['Called by exactly these methods', 'Cell types',
                                             'Same direction (%) min', 'Same direction (%) max']
    assert sorted(r[0].value for r in rng.iter_rows(min_row=2)) == sorted(set(groups['label']))
    assert '_xlfn.MINIFS(' in rng['C2'].value and '_xlfn.MAXIFS(' in rng['D2'].value
    assert "'Method groups'!" in rng['C2'].value and '*100,1)' in rng['C2'].value
    nest = book['Nesting']
    headers = [c.value for c in nest[1]]
    col = headers.index('REML in Merged pseudobulk (%)') + 1
    from openpyxl.utils import get_column_letter
    letter = get_column_letter(col)
    assert nest.cell(2, 1).value == 'Endothelial'
    assert _evaluate(book, 'Nesting', f'{letter}2') == pytest.approx(66.7)
    assert nest.cell(nest.max_row - 1, 1).value == 'min'
    assert _evaluate(book, 'Nesting', f'{letter}{nest.max_row}') == pytest.approx(66.7)
    merged = book['Merged pseudobulk']
    heads = {c.value: c.column_letter for c in merged[1]}
    assert _evaluate(book, 'Merged pseudobulk',
                     f"{heads['Merged pseudobulk % of genes compared']}2") == pytest.approx(50)
    assert _evaluate(book, 'Merged pseudobulk', f"{heads['% of 3/3']}2") == pytest.approx(100)
