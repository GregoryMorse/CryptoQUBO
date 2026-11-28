from copy import deepcopy
import json
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.rewrite_composed_next_carry import seed_from_pairs
from scripts.probe_promoted_orbit_carry_cells import direct_gate_bank
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,Signal


def test_parent_identity_binds_exact_algebra_and_care_not_timing_or_json_containers():
    base=dict(modulus=16384,width=2,left_offset=1,right_offset=1,left_weights=(2,4),right_weights=(6,8),
        seed=(1,2,3,4),selected=(0,1),independent_active_cube_audit=dict(seconds=1))
    saved=json.loads(json.dumps(base));saved['independent_active_cube_audit']['seconds']=9
    assert composed_base_identity(base)==composed_base_identity(saved)
    for key in('seed','selected','left_weights'):
        bad=deepcopy(saved);bad[key][0]+=1
        assert composed_base_identity(bad)!=composed_base_identity(base)


def test_literal_quadratic_seed_is_replayed_in_the_complete_gate_quotient():
    columns=(0b1010,0b1100);span=BinarySpan((0b1111,*columns))
    value=columns[0]&columns[1];rem=span.reduce(value)[0]
    g=dict(columns=columns,span=span,carry=value)
    items=[(rem,Signal('and',value,0,'and',(0,1),(0,0)))]
    assert seed_from_pairs(g,items,1)==(0,)
