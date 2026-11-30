# DE Analysis -- choose the gene sets of a Gene DE run.
#
# Wraps the PathwayExplorer (bundled curated gene-set collections, with the
# coverage of each pathway in the loaded dataset) in a dialog opened from
# the Gene DE page's "Gene sets" card. Accepting applies the shown sets to
# the workspace (DEWorkspace.set_gene_sets): Gene DE then corrects its FDR
# over their genes, and Pathway DE scores them. Nothing changes until the
# user accepts.

from __future__ import annotations

from PyQt6.QtCore import Qt
from PyQt6.QtWidgets import QDialog, QHBoxLayout, QPushButton, QVBoxLayout

from kosmic.gui.shared.pathway_explorer import PathwayExplorer
from kosmic.gui.shared.widgets import PrimaryButton, SecondaryLabel


class GeneSetDialog(QDialog):
    """Pick the gene sets for Gene DE and Pathway DE."""

    def __init__(self, workspace, parent=None):
        super().__init__(parent)
        self.ws = workspace
        self.setWindowTitle("Choose gene sets")
        self.resize(980, 720)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.explorer = PathwayExplorer(workspace=workspace)
        adata = getattr(workspace, 'current_adata', None)
        if adata is not None:
            self.explorer.set_var_names(adata.var_names)
        self.explorer.pathways_changed.connect(lambda _p: self._refresh_summary())
        lay.addWidget(self.explorer, 1)

        row = QHBoxLayout()
        row.setContentsMargins(16, 8, 16, 12)
        self._summary = SecondaryLabel("")
        row.addWidget(self._summary, 1, Qt.AlignmentFlag.AlignVCenter)
        cancel = QPushButton("Cancel")
        cancel.clicked.connect(self.reject)
        row.addWidget(cancel)
        self._use_btn = PrimaryButton("Use these gene sets")
        self._use_btn.setMinimumHeight(32)
        self._use_btn.clicked.connect(self._use)
        row.addWidget(self._use_btn)
        lay.addLayout(row)
        self._refresh_summary()

    def _refresh_summary(self):
        sets = self.explorer.get_flat_pathways()
        n_genes = len({g for genes in sets.values() for g in genes})
        self._summary.setText(f"{self.explorer.current_name()}: {len(sets)} pathways "
                              f"({n_genes} unique genes)" if sets else "No gene set loaded")
        self._use_btn.setEnabled(bool(sets))

    def _use(self):
        sets = self.explorer.get_flat_pathways()
        if not sets:
            return
        self.ws.set_gene_sets(sets, self.explorer.current_name())
        self.accept()
