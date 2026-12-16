# Thread wrapper for the Methods Comparison workspace (ADR-021). The work
# is in kosmic.comparison.run; this runs it off the GUI thread.

from kosmic.gui.shared.widgets import BaseWorker


class ComparisonWorker(BaseWorker):
    """Make and save the comparison tables of every cell type on a counts
    source. Emits 'finished_ok' with the counts folder written."""

    def __init__(self, project, counts):
        super().__init__()
        self.project = project
        self.counts = counts

    def _run(self):
        from kosmic.comparison.run import run_every_cell_type
        return run_every_cell_type(self.project, self.counts, progress=self.progress.emit)
