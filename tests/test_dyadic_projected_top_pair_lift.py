import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_dyadic_projected_top_pair_lift import projected_domain,expand_phase,expand_polynomial,project_words,projected_control,accept,zero_state_arithmetic_certificates
from scripts.probe_dyadic_released_top_pair_lift import branch_functions,selected_face
from scripts.probe_dyadic_joint_orbit_lift import required_semantic


def row_indices(words,queries):
    # Semantic rows interleave states; they are NOT numerically sorted.
    lookup={int(w):i for i,w in enumerate(words)}
    return np.asarray([lookup[int(w)] for w in queries],dtype=np.int64)


def test_projection_keeps_physical_decoder_bits_and_exact_care_domain():
    case=projected_domain(compile_shared_inverse_leaf(512))
    g=case['reduced']['g']
    assert case['physical_variables']==14 and g['core']==11
    assert case['controllers']==(6,11) and case['fixed_phase'][7]==0 and case['fixed_phase'][12]==1
    assert len(g['matrix'])==256 and g['matrix'].shape[1]==67
    assert len(case['reduced']['care_words'])==512 and len(case['reduced']['invalid_matrix'])==256
    assert len(g['groups'])==64 and len(case['full']['g']['groups'])==256


def test_every_projected_phase_repeats_full_arithmetic_rhs_exactly():
    case=projected_domain(compile_shared_inverse_leaf(512));g=case['reduced']['g'];fg=case['full']['g']
    full_projection=project_words(fg['words'],case['active'])
    index=row_indices(g['words'],full_projection)
    assert np.array_equal(g['words'][index],full_projection)
    for mask in range(1<<g['old']):
        phase=(0,*tuple((mask>>i)&1 for i in range(g['old'])))
        assert np.array_equal(required_semantic(fg,expand_phase(case,phase)),required_semantic(g,phase)[index])


def test_projected_quadratic_expansion_preserves_all_energy_rows():
    case=projected_domain(compile_shared_inverse_leaf(512));g=case['reduced']['g'];fg=case['full']['g']
    q=tuple((i%7)-3 for i in range(g['matrix'].shape[1]))
    expanded=expand_polynomial(case,q)
    index=row_indices(g['words'],project_words(fg['words'],case['active']))
    assert np.array_equal(fg['matrix'].astype(np.int64) @ np.asarray(expanded),(g['matrix'].astype(np.int64) @ np.asarray(q))[index])


def test_projected_branch_faces_cover_all_input_groups_and_reject_zero_q():
    case=projected_domain(compile_shared_inverse_leaf(512));reduced=case['reduced'];g=reduced['g']
    phase=(0,)*(g['old']+1)
    for name,branch in list(branch_functions(reduced))[:20]:
        selected=selected_face(reduced,phase,branch)
        assert selected is not None and len(selected)==64
        assert np.all(required_semantic(g,phase)[selected]==0)
    assert accept(case,phase,np.zeros(g['matrix'].shape[1]),selected) is None
    with pytest.raises(ValueError):expand_phase(case,(2,)*(g['old']+1))


def test_known_control_survives_projection_and_complete_child_audit(tmp_path):
    parent=compile_shared_inverse_leaf(512);case=projected_domain(parent,2)
    q,phase,selected=projected_control(case,parent,tmp_path/'control.json')
    leaf=accept(case,phase,np.asarray(q,dtype=float),selected)
    assert leaf is not None and leaf['variables']==15
    assert leaf['verification']['unit_pairs']==512
    assert leaf['controller_bits_retained_in_physical_variable_count']
    assert leaf['retained_domain_integer_multiplier']==0


def test_zero_state_negative_has_two_independently_checkable_xor_certificates():
    parent=compile_shared_inverse_leaf(512);report=zero_state_arithmetic_certificates(parent)
    assert report['both_phase_difference_cases_exactly_contradict']
    assert not report['global_leaf_minimality_proved']
    assert [r['necessary_equations'] for r in report['cases']]==[161,97]
    for case in report['cases']:
        mask=rhs=0
        for row in case['contradiction_equations']:
            mask^=row['mask'];rhs^=row['rhs']
            if row['kind']=='necessary_unit_coverage':
                a,b=row['representative_words'];ca,cb=row['carry_pair']
                assert a^b==(1<<9)|(1<<10)
                assert ca^cb==case['released_phase_difference']
                assert row['mask']==1|(a<<1) and row['rhs']==ca
        assert mask==0 and rhs==1
