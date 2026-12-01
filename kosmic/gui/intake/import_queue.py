# Converting imported files into studies' working datasets, one at a time.
#
# A local import copies the file into the study's raw_data/, then converts it
# into processed_data/ in the background (H5adImportWorker, RDSConvertWorker,
# CSVConvertWorker). The queue holds those conversions so several studies can
# be imported back to back -- the New project wizard does -- and reports each
# study's state as it goes. It captures each study's folder when the import
# is queued, so a conversion never depends on which study is active.
from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

from PyQt6.QtCore import QObject, pyqtSignal

QUEUED, CONVERTING, DONE, FAILED = "queued", "converting", "done", "failed"


@dataclass
class _Job:
    accession: str
    study_dir: Path
    raw_path: Path
    kind: str                     # 'h5ad' | 'rds' | 'csv'
    slot: object = None           # h5ad: the counts matrix chosen, or None
    described: list = field(default_factory=list)
    notify: bool = True           # the host tells the user when it ends


def _default_worker(job: _Job):
    """The conversion worker for a job (the same ones the Project page used)."""
    from kosmic.gui.intake.workers import (
        CSVConvertWorker, H5adImportWorker, RDSConvertWorker,
    )
    from kosmic.paths import processed_data_dir
    processed = processed_data_dir(job.study_dir)
    processed.mkdir(parents=True, exist_ok=True)
    if job.kind == 'h5ad':
        from kosmic.gui.intake.counts_choice import candidates_summary
        return H5adImportWorker(str(job.raw_path), str(processed), slot=job.slot,
                                candidates=candidates_summary(job.described))
    cls = {'rds': RDSConvertWorker, 'csv': CSVConvertWorker}[job.kind]
    return cls(str(job.raw_path), str(processed))


class ImportQueue(QObject):
    """Conversions, one at a time, in the order they were queued.

    ``state_changed(accession, state, message)`` reports QUEUED, CONVERTING,
    DONE or FAILED; ``finished(accession, message, notify)`` and
    ``failed(accession, message, notify)`` end each job, ``notify`` saying
    whether the host should tell the user (the Project page does; the
    wizard shows the state on its own page).
    """

    state_changed = pyqtSignal(str, str, str)
    finished = pyqtSignal(str, str, bool)
    failed = pyqtSignal(str, str, bool)
    log = pyqtSignal(str)

    KINDS = ('h5ad', 'rds', 'csv')

    def __init__(self, parent=None, *, make_worker: Callable = _default_worker,
                 run: Optional[Callable] = None):
        super().__init__(parent)
        self._pending: deque[_Job] = deque()
        self._current: Optional[_Job] = None
        self._make_worker = make_worker
        if run is None:
            from kosmic.gui.shared import run_worker as run
        self._run = run
        self._worker = None

    def enqueue(self, accession: str, study_dir, raw_path, kind: str, *,
                slot=None, described=(), notify: bool = True) -> None:
        if kind not in self.KINDS:
            raise ValueError(f"not a convertible import: {kind!r}")
        job = _Job(accession, Path(study_dir), Path(raw_path), kind, slot,
                   list(described), notify)
        self._pending.append(job)
        self.state_changed.emit(accession, QUEUED, f"Waiting to convert {job.raw_path.name}")
        self._start_next()

    def is_busy(self) -> bool:
        return self._current is not None or bool(self._pending)

    def _start_next(self) -> None:
        if self._current is not None or not self._pending:
            return
        job = self._current = self._pending.popleft()
        self.state_changed.emit(job.accession, CONVERTING, f"Converting {job.raw_path.name}")
        self.log.emit(f"Importing {job.raw_path.name} into {job.accession}...")
        try:
            self._worker = self._make_worker(job)
        except Exception as exc:  # noqa: BLE001 -- reported as the job failing
            self._end(job, ok=False, message=str(exc))
            return
        self._run(self._worker,
                  on_finished=lambda payload, j=job: self._end(j, True, payload[1]),
                  on_failed=lambda message, j=job: self._end(j, False, message),
                  on_progress=self.log.emit)

    def _end(self, job: _Job, ok: bool, message: str) -> None:
        self._current = None
        self._worker = None
        if ok:
            self.log.emit(message)
            self.state_changed.emit(job.accession, DONE, message)
            self.finished.emit(job.accession, message, job.notify)
        else:
            self.log.emit(f"Import failed: {message}")
            self.state_changed.emit(job.accession, FAILED, message)
            self.failed.emit(job.accession, message, job.notify)
        self._start_next()
