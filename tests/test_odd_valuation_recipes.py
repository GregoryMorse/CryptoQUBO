"""Exact checks for odd prime-power routing and its published certificates."""

from itertools import product
import json

import pytest

from sat_qubo.dyadic_routed_valuation import balanced_gate_phases, compile_routed_valuation_leaf
from sat_qubo.dyadic_valuation_leaf import decode, energy, metrics, verify_all_valuation_witnesses, verify_valuation_components, witness
from sat_qubo.prime_power_valuation_catalog import ODD_VALUATION_CATALOG, compile_catalog_odd_valuation_leaf, target_class
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, binary_binding_equations


def test_all_three_by_three_phase_incidence_graphs():
    for mask in range(512):
        rows=[{i:3*j+i for i in range(3) if mask>>(3*j+i)&1} for j in range(3)]
        phase=balanced_gate_phases(rows)
        assert set(phase)=={z for row in rows for z in row.values()}
        for ports in [*map(list,(row.values() for row in rows)),
                      *[[row[i] for row in rows if i in row] for i in range(3)]]:
            counts=[sum(phase[z]==color for z in ports) for color in (1,2,3)]
            assert max(counts)-min(counts)<=1


@pytest.mark.parametrize('p,base,t,c', [(3,3,1,2),(3,3,2,2),(3,9,1,2),(5,5,1,3)])
def test_odd_small_cubes_and_complete_coverage(p,base,t,c):
    x=compile_shared_inverse_leaf(base)
    leaf=compile_routed_valuation_leaf(x,t,prime=p,target_unit=c,preserve_maxq2=True)
    proof=verify_valuation_components(leaf);m=leaf['modulus'];zeros=set()
    for bits in product((0,1),repeat=leaf['variables']):
        q=energy(leaf,bits);assert q>=0
        if q==0:zeros.add(decode(leaf,bits))
    assert zeros=={(a,b) for a in range(m) for b in range(m) if a*b%m==leaf['target']}
    assert len(zeros)==proof['valid_semantic_pairs']==verify_all_valuation_witnesses(leaf)
    assert metrics(leaf)['maxQ']<=2


def test_sparse_ternary_top_valuation_both_large_branches():
    t=128;p=3;m=p**(t+1);x=compile_shared_inverse_leaf(p)
    leaf=compile_routed_valuation_leaf(x,t,prime=p,bounded_fanout=True,preserve_maxq2=True)
    proof=verify_valuation_components(leaf);s=metrics(leaf)
    assert s['variables']==7*t+1 and s['max_degree']<=8 and s['maxQ']==2
    assert proof['complete_polynomial_identity'] and leaf['target']==p**t
    for i in (0,1,41,t-1,t):
        a=(5*p**i)%m;b=(pow(5,-1,p)*p**(t-i))%m
        assert decode(leaf,witness(leaf,a,b))==(a,b)


def test_native_odd_affine_binding_equations():
    leaf=compile_routed_valuation_leaf(compile_shared_inverse_leaf(27),1,prime=3,target_unit=2,
                                      preserve_maxq2=True)
    layout,eq=binary_binding_equations(leaf,6,6)
    for a,b in [(2,3),(3,2),(10,33),(33,10)]:
        assert a*b%81==6
        values=[0]*len(eq[0][1]);values[:leaf['variables']]=witness(leaf,a,b)
        for side,r in (('left',a),('right',b)):
            for i,j in enumerate(layout[side+'_factor']):values[j]=r>>i&1
            quotient=(leaf[side+'_offset']+sum(w*v for w,v in zip(leaf[side+'_weights'],values)))//81
            for i,j in enumerate(layout[side+'_quotient']):values[j]=quotient>>i&1
        assert all(c+sum(w*x for w,x in zip(coefs,values))==0 for c,coefs in eq)


@pytest.mark.parametrize('m,k', [(81,0),(81,1),(15,3),(64,2),(49,True)])
def test_odd_scope_rejected(m,k):
    with pytest.raises(ValueError):target_class(m,k)


def test_loader_and_generated_summary_when_published():
    if not ODD_VALUATION_CATALOG.exists():pytest.skip('pre-publication')
    from scripts.publish_odd_valuation_catalog import profiled,summary
    d=json.loads(ODD_VALUATION_CATALOG.read_bytes())
    assert { (81,3),(243,3),(243,9),(729,3) }<={(r['modulus'],r['target']) for r in d['entries']}
    assert ODD_VALUATION_CATALOG.with_suffix('.txt').read_text(encoding='utf-8')==summary(d)
    for recipe in d['entries']:
        m,k=recipe['modulus'],recipe['target']
        leaf=compile_catalog_odd_valuation_leaf(m,2*k)
        assert leaf['target']==2*k and profiled(leaf)==recipe['metrics']
        assert leaf['verification']==recipe['component_proof'] and leaf['auxiliary_bits']==0
