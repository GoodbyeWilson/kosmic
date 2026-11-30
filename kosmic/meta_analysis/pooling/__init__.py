# Gene-level meta-analysis pooling methods: REML random effects, SumRank,
# Stouffer's Z and vote counting.
#
# Each method has its own file with a single public '<method>_fast'
# entry point. Shared matrix helpers live in '.pooling_core' and are
# imported by every per-method file via relative imports.
#
# Re-exports below let callers write::
#
#     from kosmic.meta_analysis.pooling import reml_fast, sumrank_fast
#
# instead of spelling out the sub-module path. Both forms work.
from kosmic.meta_analysis.pooling.reml import reml_fast
from kosmic.meta_analysis.pooling.sumrank import sumrank_fast
from kosmic.meta_analysis.pooling.stouffer import stouffer_fast
from kosmic.meta_analysis.pooling.vote_count import vote_count_fast

__all__ = [
    'reml_fast',
    'sumrank_fast',
    'stouffer_fast',
    'vote_count_fast',
]
