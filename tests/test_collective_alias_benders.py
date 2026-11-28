from itertools import product
import json
import pytest
from scripts.search_collective_alias_cube_benders import exactly_one_groups,cube_clause,restore_exact_cuts
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction
from scripts.probe_positive_zero_face_pivot import fiber_aliases
from scripts.verify_collective_alias_benders import scalar_window_aliases


def test_exact_one_groups_and_fixed_zero_clause_elimination():
    clauses=exactly_one_groups([(1,2),(3,)])
    good=[]
    for bits in product((False,True),repeat=3):
        if all(any(bits[abs(v)-1]==(v>0) for v in c) for c in clauses):good.append(bits)
    assert good==[(False,True,True),(True,False,True)]
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(4,4,4),right_weights=(0,0,0),selected=(0,3,5,6))
    proof=find_parity_cube_obstruction(case)
    assert cube_clause(case,proof,{0,3},{5:1,6:2})==[-2,-1]
    with pytest.raises(ValueError):cube_clause(case,proof,{0,3},{5:1})


def test_restricted_alias_window_does_not_release_other_left_state_bits():
    case=dict(width=3,modulus=4,left_offset=1,right_offset=1,left_weights=(2,2,0),right_weights=(0,0,2))
    words,_=fiber_aliases(case,0,variable_axes=(0,))
    assert list(map(int,words))==[0]
    with pytest.raises(ValueError):fiber_aliases(case,0,variable_axes=(2,))
    assert scalar_window_aliases(case,0,(0,1))==(0,3)
    assert scalar_window_aliases(case,0,(0,))==(0,)


def test_resume_replays_exact_cuts_and_rejects_changed_grammar_or_clause(tmp_path):
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(4,4,4),right_weights=(0,0,0),selected=(0,3,5,6))
    proof=find_parity_cube_obstruction(case)
    report=dict(format='test',source_face_sha256='frozen',window_axes=(0,1,2),observed_lower_axes=(),
        quarter_axes=(0,1,2),representatives=(5,6),domains=((5,),(6,)),selector_groups=((1,),(2,)),
        initial_clauses=[[1],[2]],selectors=2)
    path=tmp_path/'resume.json';cut=dict(proof=proof,clause=[-2,-1])
    path.write_text(json.dumps(dict(report,cuts=[cut,cut])))
    assert restore_exact_cuts(report,case,{0,3},{5:1,6:2},resume=path)==json.loads(json.dumps([cut]))
    path.write_text(json.dumps(dict(report,selectors=3,cuts=[cut])))
    with pytest.raises(ValueError,match='immutable grammar'):
        restore_exact_cuts(report,case,{0,3},{5:1,6:2},resume=path)
    path.write_text(json.dumps(dict(report,cuts=[dict(proof=proof,clause=[-1])])))
    with pytest.raises(ValueError,match='conditional clause'):
        restore_exact_cuts(report,case,{0,3},{5:1,6:2},resume=path)


def test_numeric_or_wrong_face_obstruction_cannot_seed_a_master(tmp_path):
    path=tmp_path/'numeric.json'
    for data in (dict(status='numeric_alias_minimum_positive_in_bounded_relaxation',source_face_sha256='frozen'),
            dict(status='exact_fixed_alias_chart_obstruction',source_face_sha256='other',exact_alias_chart_obstruction={'positive_rhs':4})):
        path.write_text(json.dumps(data))
        with pytest.raises(ValueError,match='only exact hash-matched'):
            restore_exact_cuts({'source_face_sha256':'frozen'},{'width':3},set(),{},seed_obstructions=[path])
