from copy import deepcopy
from itertools import combinations, product

import pytest

from sat_qubo.shared_modular_square import (
    balanced_phases, binary_square_witness, bind_shared_square_binary_input,
    bind_shared_square_binary_output, catalog_shared_dyadic_square,
    compile_shared_dyadic_square, square_metrics, verify_shared_dyadic_square,
)
from scripts.generate_shared_dyadic_square_catalog import full_cube


def test_balancing_exhausts_all_five_vertex_product_graphs():
    possible = list(combinations(range(5),2))
    for flags in product((0,1), repeat=len(possible)):
        edges = [e for e,on in zip(possible,flags) if on]
        phase = balanced_phases(edges)
        assert set(phase)==set(edges)
        d = [0]*5
        for (a,b),f in phase.items():
            u,v = {1:(0,1),2:(1,0),3:(-1,-1)}[f]
            d[a]+=u
            d[b]+=v
        assert all(x in (0,1) for x in d)


@pytest.mark.parametrize('r,n',[(2,2),(4,6),(5,9),(6,12),(7,16)])
def test_small_and_new_cubes(r,n):
    leaf = compile_shared_dyadic_square(r)
    assert leaf['variables']==n
    assert verify_shared_dyadic_square(leaf)['all_residues']==1<<r
    assert full_cube(leaf)['zero_words']==1<<r


def test_large_typed_family_and_offset_tampering():
    r = 128
    leaf = compile_shared_dyadic_square(r)
    s = square_metrics(leaf)
    assert s['variables']==r+(r-1)**2//4
    assert s['quadratic_terms']==3*((r-1)**2//4)
    assert s['maxQ_excluding_offset']==2
    verify_shared_dyadic_square(leaf)
    x = deepcopy(compile_shared_dyadic_square(9))
    x['output_offset'] ^= 1
    with pytest.raises(ValueError,match='affine square readout'):
        verify_shared_dyadic_square(x)
    x = deepcopy(compile_shared_dyadic_square(9))
    i,j,c = x['quadratic'][0]
    x['quadratic'][0] = i,j,-c
    with pytest.raises(ValueError,match='exact sum'):
        verify_shared_dyadic_square(x)


@pytest.mark.parametrize('m,n',[(64,12),(128,16),(256,20),(512,25),(1024,30)])
def test_published_profiles(m,n):
    leaf = catalog_shared_dyadic_square(m)
    assert leaf['variables']==n
    assert square_metrics(leaf)['maxQ_including_offset']==2


@pytest.mark.parametrize('inputs',[
    ['a','b','c','d','e','f','ignored_high_bit'],
    ['a',1,'a','d'],
    [1,0,1,1,1],
])
def test_binary_input_binding_without_copies_and_with_fixed_or_repeated_bits(inputs):
    leaf = compile_shared_dyadic_square(6)
    bound = bind_shared_square_binary_input(leaf,inputs)
    inputs = bound['inputs']
    wires = sorted({i for i in inputs if isinstance(i,str)})
    names = [name for name,_,_ in bound['product_witness']]
    assert bound['binding_variables']==0
    assert not bound['output_binary_adapter_compiled']
    for vals in product((0,1),repeat=len(wires)):
        sample = dict(zip(wires,vals))
        for name,first,second in bound['product_witness']:
            def val(src):
                var,base,sign = src
                return base+sign*sample.get(var,0)
            sample[name] = val(first)*val(second)
        x = sum((i if isinstance(i,int) else sample[i])<<k for k,i in enumerate(inputs))
        y = bound['output_offset']+sum(v*sample[u] for u,v in bound['output_weights'].items())
        assert y%64==x*x%64
        expected = {name:sample[name] for name in names}
        for val_bits in product((0,1),repeat=len(names)):
            sample.update(zip(names,val_bits))
            e = (bound['energy_offset']+sum(b*sample[u] for u,b in bound['linear'].items())
                 +sum(b*sample[u]*sample[v] for (u,v),b in bound['quadratic'].items()))
            assert e>=0
            assert (e==0)==all(sample[u]==v for u,v in expected.items())


def _check_binary_energy(model, sample):
    return model['energy_offset']+sum(q*sample[v] for v,q in model['linear'].items())+sum(
        q*sample[u]*sample[v] for (u,v),q in model['quadratic'].items())


@pytest.mark.parametrize('r',[2,3,4])
def test_separate_binary_output_and_carry_are_exact_on_entire_cube(r):
    inputs = [f'x{i}' for i in range(r)]
    outputs = [f'y{i}' for i in range(r)]
    leaf = compile_shared_dyadic_square(r)
    model = bind_shared_square_binary_output(bind_shared_square_binary_input(leaf,inputs),outputs)
    ports = list(dict.fromkeys([*inputs,*outputs,*model['linear'],
                                *(u for pair in model['quadratic'] for u in pair)]))
    assert len(ports)==model['variables']
    covered = set()
    for bits in product((0,1),repeat=len(ports)):
        sample = dict(zip(ports,bits))
        e = _check_binary_energy(model,sample)
        assert e>=0
        if e==0:
            a = sum(sample[v]<<i for i,v in enumerate(inputs))
            b = sum(sample[v]<<i for i,v in enumerate(outputs))
            assert b==a*a%(1<<r)
            covered.add(a)
    assert covered==set(range(1<<r))


@pytest.mark.parametrize('r',[6,9,10])
def test_signed_offset_and_overflow_witnesses(r):
    inputs = [f'x{i}' for i in range(r)]
    outputs = [f'y{i}' for i in range(r)]
    leaf = compile_shared_dyadic_square(r)
    model = bind_shared_square_binary_output(bind_shared_square_binary_input(leaf,inputs),outputs)
    for a in range(1<<r):
        sample = binary_square_witness(model,{v:(a>>i)&1 for i,v in enumerate(inputs)})
        b = sum(sample[v]<<i for i,v in enumerate(outputs))
        assert b==a*a%(1<<r)
        assert _check_binary_energy(model,sample)==0
