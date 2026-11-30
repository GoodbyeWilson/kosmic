# Base for figure pages drawn from an enrichment run, which can come from
# one study's DE (the DE workspace or the study's folder, through
# FigurePage._de; ADR-014) or the Meta-Analysis Enrichment step (the pooled
# gene list, via figure_inputs(); ADR-010).
#
# Each enrichment figure is listed in both the DE and the Meta section of
# Figure Export, and the section decides the run: the study's in DE, the
# pooled one in Meta ('study_section'). Either is presented with the
# attribute names the DE workspace uses ('gsea_library_results',
# 'gsea_library_details', 'gsea_library_name', 'de_results',
# 'disease_label', 'control_label'), so a page reads
# 'self._source()'. Whether the study holds a run is checked without
# reading its tables ('DE_NEEDS').

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from typing import Optional

from kosmic.gui.figure_export.pages._base import FigurePage

class EnrichmentFigurePage(FigurePage):
    """A figure page whose data is one library GSEA run."""

    #: The study DE results a run of this page needs.
    DE_NEEDS: tuple = ('gsea_library_results',)

    @property
    def STALENESS_ATTR(self):
        return self._de_needs()[0]

    def _de_needs(self) -> tuple:
        return self.DE_NEEDS

    # -- sources ------------------------------------------------------------

    def _meta_source(self):
        inputs = self._meta_inputs()
        if not inputs:
            return None
        from kosmic.meta_analysis.io import split_selection
        sel = split_selection(inputs.get('selection'))[1].replace('_', ' ')
        return SimpleNamespace(
            gsea_library_results=inputs.get('gsea_library_results'),
            gsea_library_details=inputs.get('gsea_library_details'),
            gsea_library_name=inputs.get('gsea_library_name'),
            de_results=inputs.get('enrichment_ranking'),
            disease_label='Disease', control_label='Control',
            contrast=f"{sel} (pooled)" if sel else 'Pooled',
            project_folder=inputs.get('project_folder'),
            selection=inputs.get('selection'),
        )

    def _has_run(self, src) -> bool:
        """Whether *src* (the Meta-analysis source) holds a GSEA run."""
        if src is None:
            return False
        res = getattr(src, 'gsea_library_results', None)
        return res is not None and len(res) > 0

    def _source(self):
        """The section's run: the pooled one in the Meta section, else the
        study's; None when it holds no run."""
        if self._is_meta():
            meta = self._meta_source()
            return meta if self._has_run(meta) else None
        de = self._de()
        if de is not None and all(de.available(n) for n in self._de_needs()):
            return de
        return None

    def _is_meta(self) -> bool:
        return self.study_section == 'meta'

    def _contrast(self, src) -> Optional[str]:
        """'DCM vs NF' for a study, '<selection> (pooled)' for the
        meta-analysis; None when the study's labels are unknown."""
        if getattr(src, 'contrast', None):
            return src.contrast
        d, c = getattr(src, 'disease_label', None), getattr(src, 'control_label', None)
        return f"{d} vs {c}" if d and c else None

    # -- lifecycle -----------------------------------------------------------

    def dependencies_met(self) -> bool:
        return self._source() is not None

    def _update_staleness(self):
        # The staleness check compares DE results with the current data;
        # it says nothing about a meta-analysis run.
        if self._is_meta():
            self._staleness_banner.setVisible(False)
            return
        super()._update_staleness()

    def _default_export_dir(self) -> Optional[Path]:
        src = self._source()
        if self._is_meta():
            if not getattr(src, 'project_folder', None):
                return None
            from kosmic.paths import meta_output_dir
            return meta_output_dir(src.project_folder, src.selection)
        return self._de_export_dir()
