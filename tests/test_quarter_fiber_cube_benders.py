import numpy as np
import pytest
import json

from scripts.search_counted_half_state_merges import contracted_case,quarter_code_fibers,complete_arithmetic_fibers,find_parity_cube_obstruction
from scripts.search_quarter_fiber_cube_benders import verify_cut,seed_cuts,exact_master_decision
from scripts.search_dyadic_sat_lp_any import selection_cnf,verify_rup_proof
from scripts.search_routed_copy_inverse_leaf import rows


@pytest.fixture(scope='module')
def base():
    return contracted_case()


@pytest.mark.parametrize('digits',[(1,1,1),(1,1,2),(1,2,2),(1,1,2,2)])
@pytest.mark.parametrize('phase',[0,1])
def test_fibers_keep_all_local_codes_without_a_hidden_uniform_rule(base,digits,phase):
    case,groups=quarter_code_fibers(base,digits,affine_phase=phase)
    pool=tuple(w for group in groups for w in group)
    assert len(groups)==256 and all(groups)
    assert len(set(pool))==len(pool)
    assert not np.any(rows(case,pool)[2])
    assert 'quarter_code' not in case
    assert case['representative_rule']=='ANY_per_retained_source_prefix'
    assert case['width']==14+len(digits)
    assert set(case['selected']).issubset(pool)


def toy():
    return dict(width=3,modulus=8,left_offset=1,right_offset=1,
                left_weights=(4,4,4),right_weights=(0,0,0),selected=(0,3,5,6))


def test_exact_cube_cut_is_a_necessary_zero_selection_clause():
    case=toy();groups=((0,),(3,),(5,),(6,));variables,clauses=selection_cnf(groups)
    proof=find_parity_cube_obstruction(case)
    cut=sorted(-variables[w] for w,_ in proof['zero_word_weights'])
    assert verify_cut(case,groups,variables,proof,cut)['rhs']==4
    with pytest.raises(ValueError):
        verify_cut(case,groups,variables,proof,cut[:-1])
    with pytest.raises(ValueError):
        verify_cut(case,((0,),(3,),(5,)),variables,proof,cut)


def test_ANY_selectors_do_not_force_all_ambiguous_minterms_to_zero():
    solvers=pytest.importorskip('pysat.solvers')
    case=toy();proof=find_parity_cube_obstruction(case)
    groups=((0,3,5,6),);variables,clauses=selection_cnf(groups)
    cut=sorted(-variables[w] for w,_ in proof['zero_word_weights'])
    verify_cut(case,groups,variables,proof,cut)
    with solvers.Solver(name='g4',bootstrap_with=clauses) as sat:
        sat.add_clause(cut)
        assert sat.solve()  # One valid zero suffices; allfour need not be chosen.


def test_scoped_UNSAT_requires_independently_valid_RUP():
    solvers=pytest.importorskip('pysat.solvers')
    case=toy();proof=find_parity_cube_obstruction(case)
    groups=((0,),(3,),(5,),(6,));variables,clauses=selection_cnf(groups)
    cut=sorted(-variables[w] for w,_ in proof['zero_word_weights'])
    with solvers.Solver(name='g4',bootstrap_with=clauses,with_proof=True) as sat:
        sat.add_clause(cut)
        assert sat.solve() is False
        assert verify_rup_proof(clauses+[cut],(sat.get_proof() or [])+['0'])['independent_RUP_replay']


def test_seed_trades_are_exactly_replayed_and_deduplicated(tmp_path):
    case=toy();groups=((0,),(3,),(5,),(6,));variables,_=selection_cnf(groups)
    proof=find_parity_cube_obstruction(case)
    row=dict(output_digits=[1,1,2],affine_phase=0,cube_proof=proof)
    payload=dict(format='cryptoqubo.complete-uniform-quarter-window-grammar.v1',records=[row,row])
    path=tmp_path/'seeds.json';path.write_text(json.dumps(payload))
    loaded=seed_cuts(case,groups,variables,[path],(1,1,2),0)
    assert len(loaded)==1 and loaded[0]['kind']=='seed_verified'
    assert seed_cuts(case,groups,variables,[path],(1,1,2),1)==[]
    payload['records'][0]['cube_proof']['positive_rhs']=3
    path.write_text(json.dumps(payload))
    with pytest.raises(ValueError):
        seed_cuts(case,groups,variables,[path],(1,1,2),0)


@pytest.mark.parametrize('digits',[(1,1,1),(1,1,2),(1,2,2),(1,1,1,2),(1,1,2,2)])
def test_complete_arithmetic_fibers_release_outside_states_without_extra_variables(base,digits):
    case,local=quarter_code_fibers(base,digits)
    groups=complete_arithmetic_fibers(case)
    pool=set(w for group in groups for w in group)
    assert len(groups)==256 and all(groups)
    assert len(pool)<=4096 and len(pool)>sum(map(len,local))
    assert set(w for group in local for w in group).issubset(pool)
    assert not np.any(rows(case,tuple(sorted(pool)))[2])
    # Correct grouping is actual decoder arithmetic, NOT old teacher labels.
    for prefix,group in zip(range(1,512,2),groups):
        assert {(case['right_offset']+sum(v*(w >> i & 1) for i,v in enumerate(case['right_weights']))) % 512 for w in group}=={prefix}


def test_exploratory_exclusions_never_become_a_rigorous_UNSAT_claim():
    solvers=pytest.importorskip('pysat.solvers')
    rigorous=[[1,2],[-1,-2]]
    with solvers.Solver(name='g4',bootstrap_with=rigorous+[[-1],[-2]]) as exploratory:
        assert exploratory.solve() is False
    decision,proof=exact_master_decision(rigorous)
    assert decision is True and proof==[]
    decision,proof=exact_master_decision([[1],[-1]])
    assert decision is False and proof
