from copy import deepcopy
import pytest

from scripts.audit_eighth_family_campaign import replay_structured_record
from scripts.eighth_anchor_charts import anchored_case
from scripts.search_counted_half_state_merges import contracted_case,search


def example():
    base=contracted_case();case=anchored_case(base,(10,));trial=search(case,2)
    assert trial['status']=='exact_fixed_teacher_infeasible'
    return base,dict(anchors=(10,),selected_words=case['selected'],
                     chart_folding=case['state_chart_folding'],trial=trial)


def test_independent_chart_proof_reconstruction_and_port_count():
    base,row=example();audit=replay_structured_record(base,row,'anchor')
    assert audit['exact_fixed_teacher_negative'] and audit['exact_proof_replayed']
    assert not audit['other_representatives_or_radices_excluded']


@pytest.mark.parametrize('tamper',('word','count','proof','fold'))
def test_report_or_certificate_tampering_is_rejected(tamper):
    base,original=example();row=deepcopy(original)
    if tamper=='word':row['selected_words']=(0,)
    elif tamper=='count':row['trial']['target_disjoint_variables']-=1
    elif tamper=='proof':row['trial']['exact_proof']['positive_rhs']+=1
    else:row['chart_folding']['original_width']-=1
    with pytest.raises(ValueError):replay_structured_record(base,row,'anchor')
