import copy
import json
from pathlib import Path
import gurobipy as gp
import pytest
import scripts.screen_complete_window_inventory as screen
from scripts.audit_small_chart_ANY_obstructions import audit_chart
from compiler.affine_decoder_equivalence import decoder_geometry_key


def test_exact_mandatory_proof_reuse_is_opt_in_and_never_uses_fixed_teacher_negative(tmp_path,monkeypatch):
    monkeypatch.setattr(screen,'ROOT',tmp_path)
    chart=dict(modulus=7,target=1,variables=3,left_offset=1,right_offset=1,
        left_weights=[1,2,3],right_weights=[6,2,3],mapped_source_zero_words=[0,3,5,6])
    with gp.Env(params={'OutputFlag':0})as env:audit=audit_chart(chart,env)
    assert audit['proof']is not None
    report=dict(records=[dict(chart=chart,mandatory_audit=audit),
        dict(chart=chart,feasibility=dict(exact_farkas={'not':'an ANY proof'}))])
    source=Path('source.json');(tmp_path/source).write_text(json.dumps(report))
    anchors,_=screen.previous_negatives([source]);assert not anchors
    anchors,_=screen.previous_negatives([source],include_mandatory=True)
    assert list(anchors)==[decoder_geometry_key(chart)]
    assert next(iter(anchors.values()))['negative_kind']=='exact_mandatory_zero_proof'
    bad=copy.deepcopy(report);bad['records'][0]['mandatory_audit']['proof']['mandatory_zero_words']=[]
    (tmp_path/source).write_text(json.dumps(bad))
    with pytest.raises(ValueError,match='mandatory negative'):
        screen.previous_negatives([source],include_mandatory=True)
