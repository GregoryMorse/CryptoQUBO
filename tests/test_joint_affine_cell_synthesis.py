import numpy as np
import pytest
from scripts.export_joint_affine_cell_problem import joint_problem
from scripts.solve_joint_affine_cells_cp_sat import extract_candidate
from scripts.compile_conditional_promoted_carry import audit_integer_count_care
from compiler.affine_root_qubo import adjacent_root_penalty
from scripts.search_cross_chart_affine_cells import QuadraticLookup,signed_type_rule,physical_program_score
from scripts.lift_refinement_mask_cp_sat import validate_lift
from scripts.audit_higher_carry_cell import quadratic_space_separator
from scripts.search_canonical_higher_carry_lifts import canonical_refinement


def control_problem():
    return joint_problem(list(range(8)),3,[int(w.bit_count()>=2)for w in range(8)],[(0,1,1,0),(0,1,0,1),(0,0,1,1)],minimum=1)


def test_known_three_AND_upper_bound_has_exact_full_care_seed():
    f=control_problem();forms,phase=extract_candidate(f['A'],f['C'],f['inverse'],f['minor_rows'],f['carry'],f['seed_values'].astype(np.int64),np.ones(3,dtype=np.int64))
    assert len(forms)==3 and len(phase)==4
    assert int(f['dimension'])==3 and f['quadratic'].shape==(3,1)


def test_single_majority_is_a_strict_exact_feasible_improvement():
    f=control_problem();coeff=np.asarray([0,1,1,1]);b=(f['A']@coeff)[f['minor_rows']]
    values=np.asarray([[0]*4,[0]*4,b],dtype=np.int64);on=np.asarray([0,0,1])
    forms,phase=extract_candidate(f['A'],f['C'],f['inverse'],f['minor_rows'],f['carry'],values,on)
    assert forms==[(0,1,1,1)]and phase==(0,0,0,0)


def test_reject_out_of_range_disabled_and_wrong_carry_candidates():
    f=control_problem();values=f['seed_values'].astype(np.int64)
    with pytest.raises(ValueError):extract_candidate(f['A'],f['C'],f['inverse'],f['minor_rows'],f['carry'],values,np.zeros(3,dtype=np.int64))
    with pytest.raises(ValueError):extract_candidate(f['A'],f['C'],f['inverse'],f['minor_rows'],f['carry'],np.zeros_like(values),np.zeros(3,dtype=np.int64))
    bad=values.copy();bad[0,0]=4
    with pytest.raises(ValueError):extract_candidate(f['A'],f['C'],f['inverse'],f['minor_rows'],f['carry'],bad,np.ones(3,dtype=np.int64))


def test_native_integer_count_auditor_checks_coefficients_and_entire_care():
    form=(1,(3,1,-2));q=adjacent_root_penalty(1,(3,1,-2,-2));care=[]
    for w in range(8):
        S=1+3*(w&1)+((w>>1)&1)-2*((w>>2)&1)
        if 0<=S<=3:care.append((w,S//2))
    audit=audit_integer_count_care(q,3,1,[form],care)
    assert audit['global_integer_energy_lower_bound']==0 and audit['all_live_inputs_checked']==len(care)
    bad=list(q);bad[-1]+=1
    with pytest.raises(ValueError):audit_integer_count_care(tuple(bad),3,1,[form],care)
    with pytest.raises(ValueError):audit_integer_count_care(q,3,1,[form],[*care,(3,0)])


def test_vectorized_quadratic_lookup_replays_every_small_mask_exactly():
    from itertools import combinations
    table=np.zeros((5,5,2),dtype=np.uint64)
    for j,(a,b)in enumerate(combinations(range(5),2)):table[a,b]=table[b,a]=[1<<j,1<<(j+8)]
    lookup=QuadraticLookup(table);values=lookup.evaluate(np.arange(32,dtype=np.uint64))
    for mask,row in enumerate(values):
        expected=np.zeros(2,dtype=np.uint64)
        for a,b in combinations(range(5),2):
            if mask>>a&1 and mask>>b&1:expected^=table[a,b]
        assert np.array_equal(row,expected)


def test_signed_residual_rule_accepts_only_exact_integer_cancellation():
    for a,b,c in (((0,1,-1),(0,1,-1),(0,0,0)),((1,2,3),(2,3,4),(3,5,7)),((1,0),(0,1),(1,1))):
        rule=signed_type_rule(a,b,c)
        assert rule is not None
        assert all(x+rule[0]*y+rule[1]*z==0 for x,y,z in zip(a,b,c))
    assert signed_type_rule((1,0),(0,1),(0,0))is None


def test_physical_program_score_matches_independent_full_native_control():
    import json
    from pathlib import Path
    folder=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round986'
    if not(folder/'independent8.json').exists():pytest.skip('server native control not retrieved yet')
    carry=json.loads((folder/'carry8.json').read_text());audit=json.loads((folder/'independent8.json').read_text())
    forms=[(c,tuple(row))for c,row in carry['cell_record']['nonnegative_integer_count_sum']]
    assert physical_program_score(carry['parent_base'],forms)==tuple(audit[k]for k in('variables','maxQ','NNZ','L1'))


def test_higher_carry_control_has_exact_range_under_both_output_gauges():
    import json
    from pathlib import Path
    folder=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    with np.load(folder/'round970/root_problem.npz',allow_pickle=False)as f:A=f['A'];C=f['C'];N=f['inverse'];minor=f['minor_rows']
    coeff=np.asarray(json.loads((folder/'round991/lift_control.json').read_text())['integer_affine_form'],dtype=np.int64)
    values=(A@coeff)[minor];given,y=validate_lift(A,C,N,values,10272)
    flipped=-coeff;flipped[0]+=5;other,z=validate_lift(A,C,N,(A@flipped)[minor],10272)
    assert np.array_equal(y,1-z)and int((A@flipped)[0])in(0,1)


def test_quadratic_function_separator_replays_mod2_moments():
    A=np.asarray([[1,*(w>>i&1 for i in range(3))]for w in range(8)],dtype=np.int64)
    witness,audit=quadratic_space_separator(A,np.asarray([int(w==7)for w in range(8)]))
    assert witness and not audit['inside_full_affine_quadratic_space']and audit['all_affine_quadratic_moments_cancel_mod2']
    witness,audit=quadratic_space_separator(A,np.asarray([int(w.bit_count()>=2)for w in range(8)]))
    assert witness is None and audit['inside_full_affine_quadratic_space']


def test_canonical_prediction_directly_compiles_AND_and_majority():
    from scripts.export_current_affine_root_problem import root_problem
    for n in(2,3):
        A,minor,N,C=root_problem(list(range(1<<n)),n)
        proto=canonical_refinement(A,N,np.asarray(minor),(1<<n)-1,2)
        expected=np.asarray([int(w.bit_count()>=2)for w in range(1<<n)],dtype=np.int64)
        assert proto['free']is not None and np.array_equal(proto['truth'],expected)
        assert canonical_refinement(A,N,np.asarray(minor),(1<<n)-1,4)is None


def test_canonical_quartic_control_is_constructed_without_a_solver():
    from scripts.export_current_affine_root_problem import root_problem
    words=[w for w in range(64)if w.bit_count()in(0,1,4,5)];A,minor,N,C=root_problem(words,6)
    proto=canonical_refinement(A,N,np.asarray(minor),63,4)
    assert proto['free']is not None and tuple(proto['free'])==(0,1,1,1,1,1,1)
    assert np.array_equal(proto['truth'],np.asarray([w.bit_count()//4 for w in words]))
