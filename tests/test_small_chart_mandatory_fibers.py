import numpy as np
from scripts.audit_small_chart_ANY_obstructions import independent_row_indices_mod101,geometry,replay
from scripts.probe_small_NAE_merge_charts import canonical_chart
from tests.test_small_NAE_merge_charts import free9_proposal


def test_finite_field_rank_certificate_uses_exact_independent_rows():
    M=np.asarray([[0,0,0],[1,2,3],[2,4,6],[0,1,4],[0,0,2]])
    selected=independent_row_indices_mod101(M)
    assert selected==[1,3,4]
    assert len(independent_row_indices_mod101(M[selected]))==3


def test_free_nine_chart_has_no_mandatory_energy_obstruction():
    chart=canonical_chart(free9_proposal())
    F,valid,groups,forced=geometry(chart)
    assert valid.all()and len(groups)==6 and len(forced)==4
    assert len(independent_row_indices_mod101(F[forced]))<F.shape[1]
    fake=dict(kind='full_rank_mandatory_zero_rows_mod101',mandatory_zero_words=forced,
        independent_mandatory_zero_words=forced,invalid_word=0,prime=101)
    assert not replay(chart,fake)
