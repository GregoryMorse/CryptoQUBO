import itertools
import numpy as np
import pytest
from sat_qubo.modular_cache import load_modular_cache,_zero_auxiliary_vector
from sat_qubo.modular_qubo import qubo_energy
from sat_qubo.shared_inverse_leaf import (restrict_coefficients,quotient_candidate,residues,
    verify_shared_leaf,scaled_target,binary_binding_equations,compile_shared_inverse_leaf,
    binary_unit_decoder_ports,bind_dyadic_binary_controller)


def test_exact_quadratic_pullback_constants_complements_and_self_pairs():
    q=tuple(_zero_auxiliary_vector(3,[2,-3,4,5],{(0,1):7,(0,2):-2,(1,2):6,(2,3):8}))
    aliases=((0,0,1),(0,1,-1),(1,0,1),(None,1,0))
    reduced=restrict_coefficients(q,aliases,2)
    for bits in itertools.product((0,1),repeat=2):
        old=tuple(base+(0 if at is None else sign*bits[at]) for at,base,sign in aliases)
        assert qubo_energy(q,old)==qubo_energy(reduced,bits)


@pytest.mark.parametrize('modulus',[2,3,4,5,7,8,9,11,13,16,17,19,23,27,32,64])
def test_small_shared_quotients_independently_cover_every_unit(modulus):
    leaf=quotient_candidate(modulus,load_modular_cache()[modulus,1,False])
    audit=verify_shared_leaf(leaf)
    assert audit['status']=='verified' and audit['unit_pairs']>=1
    assert leaf['variables']<=leaf['source_variables']


def test_binary_modulo_adapters_share_ports_and_accept_all_witnesses():
    leaf=quotient_candidate(17,load_modular_cache()[17,1,False]);audit=verify_shared_leaf(leaf)
    leaf=scaled_target(leaf,9)  # 7*11 mod17
    layout,equations=binary_binding_equations(leaf,4,4)
    checked=0
    for _,_,word in audit['witnesses']:
        bits=tuple((word>>i)&1 for i in range(leaf['variables']));a,b=residues(leaf,bits)
        if a>=16 or b>=16:continue
        physical=[0]*len(equations[0][1]);physical[:leaf['variables']]=bits
        for side,value in (('left',a),('right',b)):
            for i,port in enumerate(layout[side+'_factor']):physical[port]=(value>>i)&1
            total=leaf[side+'_offset']+sum(w*z for w,z in zip(leaf[side+'_weights'],bits))
            wrap=(total-value)//17
            for i,port in enumerate(layout[side+'_quotient']):physical[port]=(wrap>>i)&1
        assert all(c+sum(w*x for w,x in zip(weights,physical))==0 for c,weights in equations)
        assert a*b%17==9;checked+=1
    assert checked>0 and layout['leaf']==tuple(range(leaf['variables']))


def test_tampered_quotient_and_nonunit_scaling_fail_closed():
    leaf=quotient_candidate(8,load_modular_cache()[8,1,False]);verify_shared_leaf(leaf)
    with pytest.raises(ValueError,match='unit'):scaled_target(leaf,2)
    bad=dict(leaf);bad['coefficients']=(*leaf['coefficients'][:-1],leaf['coefficients'][-1]-1)
    with pytest.raises(ValueError,match='negative'):verify_shared_leaf(bad)


def test_published4096_leaf_and_complete_twelve_bit_single_leaf_factor_range():
    leaf=compile_shared_inverse_leaf(4096,3599)  # 59*61: both six-bit factors
    assert leaf['variables']==23 and leaf['auxiliary_bits']==0
    # The independently replayed round381--388 coefficient improvement is
    # already published; further improvements must not break this control.
    assert max(map(abs,leaf['coefficients']))<=6
    layout,equations=binary_binding_equations(leaf,6,6)
    assert ((1<<6)-1)**2<4096
    # All zero leaves independently audited above. Binding factor ranges to
    # those decoders leaves exactly the integer factors, not modular aliases.
    factors=set()
    for _,_,word in leaf['verification']['witnesses']:
        bits=tuple((word>>i)&1 for i in range(23));a,b=residues(leaf,bits)
        if a>=64 or b>=64:continue
        assignment=[0]*len(equations[0][1]);assignment[:23]=bits
        for side,value in (('left',a),('right',b)):
            for i,port in enumerate(layout[side+'_factor']):assignment[port]=(value>>i)&1
            total=leaf[side+'_offset']+sum(w*z for w,z in zip(leaf[side+'_weights'],bits))
            quotient=(total-value)//4096
            for i,port in enumerate(layout[side+'_quotient']):assignment[port]=(quotient>>i)&1
        assert all(c+sum(w*z for w,z in zip(weights,assignment))==0 for c,weights in equations)
        assert a*b==3599;factors.add((a,b))
    assert factors=={(59,61),(61,59)}


def test_catalog_regeneration_drops_unverified_and_nonimproving_records(tmp_path):
    import json
    from scripts.regenerate_shared_inverse_leaf_catalog import regenerate
    small=quotient_candidate(8,load_modular_cache()[8,1,False]);small['verification']=verify_shared_leaf(small)
    same=quotient_candidate(17,load_modular_cache()[17,1,False]);same['verification']=verify_shared_leaf(same)
    unverified=dict(small,modulus=16,verification={'status':'metadata_candidate_only'})
    census=tmp_path/'census.json';output=tmp_path/'derived.json'
    census.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=[small,same,unverified])))
    payload=regenerate(census,output)
    assert [leaf['modulus'] for leaf in payload['entries']]==[8]
    leaf=compile_shared_inverse_leaf(8,3,output)
    assert leaf['variables']==2 and leaf['target']==3
    assert output.with_suffix('.txt').is_file()


@pytest.mark.parametrize('modulus',[512,1024,2048,4096])
def test_dyadic_binary_controller_needs_no_modular_adapter(modulus):
    canonical=compile_shared_inverse_leaf(modulus)
    r=modulus.bit_length()-1;ports=binary_unit_decoder_ports(canonical)
    assert len(ports)==r-1
    for width in (r,max(2,r//2)):
        leaf,interface=bind_dyadic_binary_controller(canonical,37,width)
        accepted=set()
        for _,_,word in canonical['verification']['witnesses']:
            bits=tuple((word>>i)&1 for i in range(canonical['variables']))
            bounded=1+sum((1<<j)*(bits[index]^negative) for j,index,negative in ports)
            assert residues(canonical,bits)[1]==bounded
            if bounded>=1<<width:continue
            for binding in interface['bindings']:
                bit=bits[binding['physical_index']];j=binding['factor_bit']
                assert bit==(binding['fixed_value'] if j is None else ((bounded>>j)&1)^binding['complement'])
            a,b=residues(leaf,bits);assert b==bounded and a*b%modulus==37
            accepted.add(b)
        assert accepted==set(range(1,1<<width,2))
        assert interface['controller_modulo_adapter_variables']==0


def test_binary_controller_rejects_nonbinary_prime_and_repeated_radix_decoder():
    with pytest.raises(ValueError,match='dyadic'):binary_unit_decoder_ports(compile_shared_inverse_leaf(81))
    with pytest.raises(ValueError,match='signed dyadic|repeated'):binary_unit_decoder_ports(compile_shared_inverse_leaf(128))
