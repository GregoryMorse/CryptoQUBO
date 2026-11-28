import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_dyadic_released_top_pair_lift import released_domain,branch_functions,selected_face,accept,control_seed
from scripts.probe_dyadic_joint_orbit_lift import required_semantic


def test_retained_parent_releases_all_aliases_without_admitting_false_zeros():
    case=released_domain(compile_shared_inverse_leaf(512),1)
    assert case['coefficient_decomposition_exact']
    assert case['old_zero_words']==256 and case['all_valid_old_words']==512
    assert case['retained_old_zero_words']==1024
    assert len(case['care_words'])==2048 and len(case['invalid_matrix'])==1024
    assert case['released_ports']==(9,10)


def test_each_branch_face_is_sound_and_semantically_complete():
    case=released_domain(compile_shared_inverse_leaf(512),1);g=case['g']
    for name,branch in list(branch_functions(case))[:20]:
        for mask in (0,1<<9,1<<10):
            phase=(0,*tuple((mask>>i)&1 for i in range(g['old'])))
            selected=selected_face(case,phase,branch)
            assert selected is not None and len(selected)==256
            assert np.all(required_semantic(g,phase)[selected]==0)
            assert all(np.count_nonzero(np.isin(selected,rows))==1 for rows in g['groups'].values())


def test_invalid_or_stale_provenance_is_rejected():
    leaf=compile_shared_inverse_leaf(512)
    bad=dict(leaf,coefficients=(*leaf['coefficients'][:-1],leaf['coefficients'][-1]+1))
    with pytest.raises(AssertionError,match='decomposition'):released_domain(bad)
    with pytest.raises(ValueError):released_domain(compile_shared_inverse_leaf(256))


def test_source_only_zero_polynomial_is_never_a_feasibility_certificate():
    case=released_domain(compile_shared_inverse_leaf(512),1);g=case['g'];phase=(0,)*(g['old']+1)
    branch=next(branch_functions(case))[1];selected=selected_face(case,phase,branch)
    assert accept(case,phase,np.zeros(g['matrix'].shape[1]),selected) is None


def test_control_exactly_survives_released_domain_and_full_cube(tmp_path):
    parent=compile_shared_inverse_leaf(512);case=released_domain(parent,2)
    q,phase,selected=control_seed(parent,tmp_path/'seed.json')
    leaf=accept(case,phase,np.asarray(q,dtype=float),selected)
    assert leaf is not None and leaf['variables']==15
    assert leaf['verification']['unit_pairs']==512
    assert leaf['retained_domain_integer_multiplier']==0
