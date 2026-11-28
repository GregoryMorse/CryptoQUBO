from copy import deepcopy
import pytest
from scripts.prepare_unfinished_basis_screens import unfinished_cases


def census():
    records=[dict(id=str(i),case={'value':i},derivations=[dict(retired_axes=[] if i else [0])])for i in range(4)]
    return dict(status='complete_finite_decoder_census_NOT_QUBO_feasibility',
        all_matching_geometries_materialized=True,total_unique_matching_geometries=4,cases=records,source_face_sha256='x')


def test_missing_cases_are_selected_by_identity_not_old_indices():
    full=census();prior=dict(full,cases=[full['cases'][3],full['cases'][1]])
    todo,audit=unfinished_cases(full,[prior])
    assert [i for i,_ in todo]==[2]
    assert audit['previous_selected_cases_excluded']==2 and audit['total_retiring_geometries']==1


def test_retiring_charts_are_separate_real_feasibility_jobs_not_automatically_rejected():
    full=census();prior=dict(full,cases=[full['cases'][1]])
    todo,audit=unfinished_cases(full,[prior],retirement='retiring')
    assert [i for i,_ in todo]==[0] and audit['total_nonretiring_geometries']==3
    assert audit['new_selected_cases']==1


def test_truncation_or_changed_teachers_fail_closed():
    full=census();prior=deepcopy(full);prior['cases'][2]['case']['value']=-1
    with pytest.raises(ValueError,match='case changed'):unfinished_cases(full,[prior])
    with pytest.raises(ValueError,match='untruncated'):unfinished_cases(dict(full,all_matching_geometries_materialized=False),[])
