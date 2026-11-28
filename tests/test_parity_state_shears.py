from copy import deepcopy
import pytest
from compiler.parity_state_coordinates import apply_five_state_shear,five_state_shears,canonical_four_output_truth
from scripts.prepare_latent_encoder_extension import nonlinear_shear_maps


def test_all40_shears_are_parity_preserving_involutions_on_all32_states():
    assert len(five_state_shears())==40
    for shear in five_state_shears():
        values=[apply_five_state_shear(v,shear)for v in range(32)]
        assert len(set(values))==32
        assert all(apply_five_state_shear(w,shear)==v and (w.bit_count()^v.bit_count())%2==0 for v,w in enumerate(values))
    bad=deepcopy(five_state_shears()[0]);bad['control_axes']=bad['flipped_axes']
    with pytest.raises(ValueError):apply_five_state_shear(0,bad)


def test_output_NPN_canonicalization_does_not_assume_free_input_changes():
    codes=tuple(v&15 for v in range(32))
    transformed=tuple(sum(((v>>j&1)^int(j==2))<<(3-j)for j in range(4))for v in codes)
    assert canonical_four_output_truth(codes)==canonical_four_output_truth(transformed)


def test_nonlinear_pilot_has_no_duplicate_output_gauges_and_each_map_replays():
    maps=nonlinear_shear_maps();keys=[m['canonical_output_truth']for m in maps]
    assert len(maps)>100 and len(keys)==len(set(keys))
    for record in maps:
        codes=[]
        for value in range(32):
            v=apply_five_state_shear(value,record['latent_shear'])
            codes.append(sum(((v&r).bit_count()&1)<<i for i,r in enumerate(record['rows'])))
        assert len(set(codes))==16 and all((c.bit_count()^v.bit_count())%2==0 for v,c in enumerate(codes))
