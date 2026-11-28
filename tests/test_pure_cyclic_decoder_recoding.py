from compiler.order_two_decoder_quotient import (
    recode_pure_cyclic_block,complete_local_integer_radices,bijective_dyadic_state_radices)
from itertools import combinations_with_replacement
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from sat_qubo.modular_cache import _zero_auxiliary_vector
import json
from pathlib import Path


def parent():
    point=dict(modulus=16,target=1,variables=6,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[10,0,8,4,4,4],right_weights=[2,4,8,0,0,0],
        coefficients=list(_zero_auxiliary_vector(0,[0,3,0,1,1,1],{(1,3):-2,(1,4):-2,(1,5):-2})))
    point['mapped_source_zero_words']=verify_shared_leaf(point)['all_zero_words'];return point


def test_binary_cyclic_recoding_keeps_all_units_and_can_receive_a_new_exact_energy():
    chart,proof=recode_pure_cyclic_block(parent(),[3,4,5])
    assert chart['variables']==5 and proof['local_cyclic_order']==4
    assert 'coefficients'not in chart
    point=dict(chart,coefficients=list(_zero_auxiliary_vector(0,[0,2,0,1,1],{(1,3):-2,(1,4):-2})))
    assert verify_shared_leaf(point)['unit_pairs']==8


def test_simplex_cyclic_recoding_has_a_directly_verified_positive_control():
    chart,proof=recode_pure_cyclic_block(parent(),[3,4,5],mode='simplex')
    assert chart['variables']==6 and proof['radix']==[1,2,3]
    point=dict(chart,coefficients=list(_zero_auxiliary_vector(0,[0,1,0,1,1,1],{(1,5):-2})))
    assert verify_shared_leaf(point)['unit_pairs']==8
    for base in range(4):
        shifted,checked=recode_pure_cyclic_block(parent(),[3,4,5],mode='simplex',base=base)
        assert checked['arithmetic_identity_verified_on_entire_old_boolean_cube']
        assert len(shifted['mapped_source_zero_words'])==8


def test_cyclic_recoding_probe_runs_a_real_positive_portfolio(tmp_path,monkeypatch):
    import scripts.probe_composed_order_two_quotients as probe
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(probe,'ROOT',tmp_path)
    source=Path('source.json');source.write_text(json.dumps(dict(records=[dict(chart=parent())])))
    result=probe.run(source,Path('result.json'),seconds=10,maximum=8,pure_cyclic=True,record_indices=[0])
    assert probe.replay(result)['integer_positives']>=1
    assert min(r['candidate']['variables']for r in result['records']if r['candidate']is not None)==5


def test_complete_local_radix_generator_matches_all_small_sorted_partitions():
    expected=[w for w in combinations_with_replacement(range(1,12),5)
        if sum(w)==15 and all(w[i]<=1+sum(w[:i])for i in range(5))]
    assert complete_local_integer_radices(16,5)==expected and len(expected)==14
    for weights in expected:
        assert {sum(v for i,v in enumerate(weights)if word>>i&1)for word in range(32)}==set(range(16))


def test_general_local_radix_recoding_keeps_every_original_unit_witness():
    source=parent()
    for base in range(4):
        chart,proof=recode_pure_cyclic_block(source,[3,4,5],mode='radix',local_radix=[1,2,3],base=base)
        assert proof['arithmetic_identity_verified_on_entire_old_boolean_cube']
        assert len(chart['mapped_source_zero_words'])==8


def test_whole_port_radix_probe_has_checked_positive_controls(tmp_path,monkeypatch):
    import scripts.probe_composed_order_two_quotients as probe
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(probe,'ROOT',tmp_path)
    source=Path('source.json');source.write_text(json.dumps(dict(records=[dict(chart=parent())])))
    result=probe.run(source,Path('whole.json'),seconds=10,maximum=8,pure_cyclic=True,record_indices=[0],
        whole_port_radices=True,local_radix_indices=[0])
    assert probe.replay(result)['integer_positives']>=1


def test_minimum_width_bijective_dyadic_basis_family_matches_exhaustive_small_radices():
    for order in(4,8,16):
        width=order.bit_length()-1;expected=set()
        for weights in combinations_with_replacement(range(1,order),width):
            image={sum(w for i,w in enumerate(weights)if word>>i&1)%order for word in range(1<<width)}
            if len(image)!=order:continue
            normalized=[min(w,order-w)for w in weights]
            expected.add(tuple(sorted(normalized,key=lambda w:((w&-w),w))))
        actual=set(bijective_dyadic_state_radices(order))
        assert actual==expected
    assert len(bijective_dyadic_state_radices(8))==2
    assert len(bijective_dyadic_state_radices(16))==8


def test_minimum_state_code_probe_starts_from_real_verified_parent(tmp_path,monkeypatch):
    import scripts.probe_composed_order_two_quotients as probe
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(probe,'ROOT',tmp_path)
    source=Path('source.json');source.write_text(json.dumps(dict(source_parent=parent())))
    result=probe.run(source,Path('parent.json'),seconds=10,maximum=8,pure_cyclic=True,
        whole_port_radices=True,use_verified_source_parent=True,bijective_state_codes=True)
    assert probe.replay(result)['integer_positives']>=1
    assert all(row['chart']['variables']==5 for row in result['records'])
