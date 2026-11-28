import copy
from pathlib import Path

import pytest

from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.audit_small_chart_ANY_obstructions import audit_chart
from scripts.probe_dyadic_coordinate_windows import run as windows
from scripts.probe_window_ANY_frontier import select
import scripts.screen_complete_window_inventory as screen
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_complete_question_inventory_uses_unselected_readouts_and_unit_symmetry():
    first=compile_shared_inverse_leaf(13);other=copy.deepcopy(first)
    for prefix,scale in [('left',2),('right',7)]:
        other[prefix+'_offset']=other[prefix+'_offset']*scale%13
        other[prefix+'_weights']=[w*scale%13 for w in other[prefix+'_weights']]
    last=compile_shared_inverse_leaf(17)
    data=dict(format='cryptoqubo.dyadic-two-column-windows.v1',
        window_inventory=[dict(chart=p)for p in(first,other,last)],records=[dict(chart=first)])
    inventory=screen.question_inventory(data)
    assert len(inventory)==2
    assert inventory[0]['equivalent_inventory_indices']==[0,1]
    assert inventory[1]['representative_inventory_index']==2


def test_zero_mandatory_fibers_need_no_solver_environment():
    chart=dict(modulus=8,target=1,variables=4,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4,4],right_weights=[2,4,4,4],mapped_source_zero_words=list(range(16)))
    result=audit_chart(chart,None)
    assert result['singleton_unit_groups']==0
    assert result['proof']is None
    assert result['trivial_relaxation_witness_constant']==1
    assert result['status']=='mandatory_zeros_relaxation_feasible_NOT_an_encoding'


def test_complete_screen_replays_source_and_rejects_omitted_questions(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(screen,'ROOT',tmp_path)
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)
    windows(8,Path('windows.json'),parent=parent,seconds=5,maximum=4,per_window=0)
    result=screen.run(Path('windows.json'),Path('screen.json'),seconds=5)
    assert screen.replay(result)['complete_within_retained_inventory']
    assert screen.replay(result)['retained_readouts_covered']>=len(result['records'])
    bad=copy.deepcopy(result);bad['records'].pop()
    with pytest.raises(ValueError,match='completeness'):screen.replay(bad)
    bad=copy.deepcopy(result);bad['source']['sha256']='0'*64
    with pytest.raises(ValueError,match='source changed'):screen.replay(bad)


def test_ANY_selector_skips_only_proven_full_question_negatives():
    chart=compile_shared_inverse_leaf(13)
    rows=[dict(chart=chart,question_status='previous_exact_negative_equivalent_question')]
    assert select(dict(records=rows),1)==([],[])
    rows=[dict(chart=chart,mandatory_audit=dict(proof={'checked':'elsewhere'}))]
    assert select(dict(records=rows),1)==([],[])
    # An ordinary fixed-code negative must NOT remove an ANY question.
    rows=[dict(chart=chart,feasibility=dict(exact_farkas={'not':'an ANY proof'}))]
    selected,inventory=select(dict(records=rows),1)
    assert len(selected)==len(inventory)==1
