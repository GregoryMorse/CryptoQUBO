from collections import Counter
import pytest
from scripts.prepare_latent_encoder_extension import redundant_linear_maps
from scripts.synthesize_projected_rank_carry_cells import care_geometry


def test_all792_redundant_encoders_have_exact_rank_and_preserve_all32_parities():
    maps=redundant_linear_maps()
    assert len(maps)==792 and Counter(v['rank']for v in maps)==Counter({1:2,2:90,3:700})
    assert len({v['rows']for v in maps})==792
    for record in maps:
        outputs=[sum(((v&r).bit_count()&1)<<i for i,r in enumerate(record['rows']))for v in range(32)]
        assert len(set(outputs))==1<<record['rank']
        assert all((out.bit_count()^v.bit_count())%2==0 for v,out in enumerate(outputs))


def test_rank_deficient_output_maps_are_accepted_only_with_their_actual_declared_rank():
    data=dict(format='cryptoqubo.hybrid-projected-carry-proposals.v1',inputs=26,outputs=4,input_words=[0,1],
        latent_cases=[dict(latent_values=[0,31])],variants=[dict(latent_case_index=0,projection_rows=[0,0,0,31],output_map_rank=1)])
    record,teacher,target=care_geometry(data,0)
    assert record['output_codes']==(0,8)and target=={0:0,1:1}
    data['variants'][0]['output_map_rank']=4
    with pytest.raises(ValueError,match='correctly ranked'):care_geometry(data,0)


def test_reviewed_five_output_identity_keeps_every_counted_state():
    data=dict(format='cryptoqubo.extended-latent-carry-proposals.v1',inputs=26,outputs=5,input_words=list(range(32)),
        latent_cases=[dict(latent_values=list(range(32)))],
        variants=[dict(latent_case_index=0,projection_rows=[1,2,4,8,16],output_map_rank=5)])
    record,teacher,target=care_geometry(data,0)
    assert record['output_codes']==tuple(range(32))and len(teacher)==32
    assert target=={v:v.bit_count()%2 for v in range(32)}
