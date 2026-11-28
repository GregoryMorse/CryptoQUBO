import itertools

import numpy as np
import pytest

from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL as Q,TERNARY243_MERGED_CORRECTION_DECODER as D
from scripts.rechart_ternary243_state_window import RechartedWindow,integer_state_shears,solver_free_integer_state_shear
from scripts.compile_ternary243_merged_leaf import compile_leaf


@pytest.mark.parametrize('mt,mu',list(itertools.product((False,True),repeat=2)))
def test_boolean_parity_rechart_preserves_entire_seed_image_and_affine_unit_coverage(mt,mu):
    window=RechartedWindow(Q,D,mt,mu)
    assert len(window.seed_zeros)==64 and all(window.right)
    assert len(window.groups)==54
    covered=set()
    for word in window.seed_zeros:
        row=tuple(word>>i&1 for i in range(12))
        for h,i in itertools.product((0,1),repeat=2):
            raw=(*row[:7],h,i);right=(*raw,*row[7:])
            x=(window.lo+sum(v*b for v,b in zip(window.left,raw)))%243
            y=(window.ro+sum(v*b for v,b in zip(window.right,right)))%243
            assert x*y%243==1;covered.add((x,y))
    assert len(covered)==162


def test_identity_rechart_compiles_exact_published_formula_and_rejects_false_zero():
    window=RechartedWindow(Q,D)
    row=window.compile(Q);old=compile_leaf(Q,D)
    assert row['coefficients']==old['coefficients']
    assert row['expected_raw_zero_words']==old['expected_raw_zero_words']
    assert window.verify((0,)*79) is None
    assert np.any(~window.valid)


def test_parity_transformation_is_not_a_nonnegativity_preserving_cube_substitution():
    # No unsupported claim that merely relabeling an old QUBO is sufficient.
    window=RechartedWindow(Q,D,True,False)
    assert window.verify(Q) is None


def test_any_technology_uses_actual_product_not_the_seed_zero_equations():
    window=RechartedWindow(Q,D)
    labels,decode,audit,modulus,step,variables=window.technology()
    bits,matrix,valid,groups=decode(labels)
    assert not labels and modulus==3 and step==1 and variables==23
    assert len(groups)==54 and bits.shape==(4096,12) and matrix.shape==(4096,79)
    assert valid.sum()>len(window.seed_zeros)
    certificate=audit(Q,labels)
    assert certificate['status']=='sat' and not certificate['fixed_seed_zero_equations_enforced']
    assert audit((0,)*79,labels) is None


def test_integer_shear_census_preserves_every_seed_solution_and_excludes_nonboolean_coordinates():
    candidates=integer_state_shears(Q,D)
    assert len(candidates)==12 and (7,4,1) in candidates
    for shear in candidates:
        window=RechartedWindow(Q,D,integer_shear=shear)
        assert len(window.seed_zeros)==64 and all(window.right)
        assert np.all(window.valid[list(window.seed_zeros)])
        assert len(window.groups)==54
    with pytest.raises(ValueError,match='not Boolean'):
        RechartedWindow(Q,D,integer_shear=(9,0,1))


def test_every_integer_shear_has_a_solver_free_quadratic_feasibility_certificate():
    for shear in integer_state_shears(Q,D):
        window=RechartedWindow(Q,D,integer_shear=shear)
        transformed,proof=solver_free_integer_state_shear(Q,shear)
        audit=window.verify(transformed)
        assert audit is not None and audit['raw_zero_words']==list(window.seed_zeros)
        assert proof['variables_added']==0 and not proof['coefficient_solver_used']
        z,u,v=shear;old=window.bits.copy();old[:,z]=old[:,z]-old[:,u]+old[:,v]
        inside=(old[:,z]>=0)&(old[:,z]<=1)
        energy=window.matrix@np.asarray(transformed,dtype=np.int64)
        assert np.all(energy[~inside]>=1) and np.all(energy>=0)
