from itertools import product,combinations
from compiler.integer_safe_boolean_cells import extension_weights,extend_on_affine_forms,verify_integer_safe_substitution
from sat_qubo.modular_qubo import qubo_energy
import pytest
import json
from pathlib import Path
import numpy as np


def arbitrary_integer_energy(q,z):return q[-1]+sum(a*b for a,b in zip(q[:len(z)],z))+sum(a*z[i]*z[j]for(i,j),a in zip(combinations(range(len(z)),2),q[len(z):-1]))


def test_integer_extension_preserves_boolean_zeros_and_excludes_nonboolean_integer_points():
    # q=x+y-2xy is XOR,nonnegative on its Boolean cube but not on Z^2.
    q=(1,1,-2,0);weights=extension_weights(q,2)
    for z in product(range(-4,6),repeat=2):
        value=arbitrary_integer_energy(q,z)+sum(w*a*(a-1)//2 for w,a in zip(weights,z))
        assert value>=0
        assert (value==0)==(all(a in(0,1)for a in z)and arbitrary_integer_energy(q,z)==0)


def test_affine_substitution_matches_integer_formula_on_entire_native_boolean_cube():
    q=(1,1,-2,0);forms=((1,(2,-1,0)),(-1,(0,1,2)));compiled,weights=extend_on_affine_forms(q,forms)
    assert verify_integer_safe_substitution(q,forms,compiled,weights)['new_variables']==0
    for bits in product((0,1),repeat=3):
        z=[c+sum(a*b for a,b in zip(row,bits))for c,row in forms]
        expected=arbitrary_integer_energy(q,z)+sum(w*a*(a-1)//2 for w,a in zip(weights,z))
        assert qubo_energy(compiled,bits)==expected>=0
    with pytest.raises(ValueError):extension_weights((0,0,-1,0),2)
    bad=list(compiled);bad[4]+=1
    with pytest.raises(ValueError):verify_integer_safe_substitution(q,forms,bad,weights)


def test_nonroot_six_variable_cells_are_safe_on_a_full_nearby_integer_grid():
    entries=json.loads(Path('compiler/data/six_coordinate_relation_cells.json').read_text())['entries']
    X=np.asarray(tuple(product(range(-1,3),repeat=6)),dtype=np.int64)
    for entry in entries:
        if entry['family']not in(1,6,8):continue
        q=entry['coefficients'];weights=extension_weights(q,6)
        E=q[-1]+X@np.asarray(q[:6])+sum(a*X[:,i]*X[:,j]for(i,j),a in zip(combinations(range(6),2),q[6:-1]))
        extended=E+np.sum(np.asarray(weights)*X*(X-1)//2,axis=1)
        assert np.min(extended)>=0
        assert np.array_equal(extended==0,(E==0)&np.all((X==0)|(X==1),axis=1))


def test_extension_bound_and_substitution_support_nine_coordinate_joint_cells():
    n=9;q=[0]*(n*(n+1)//2+1);q[0]=q[1]=1;q[n]=-2
    weights=extension_weights(tuple(q),n);rng=np.random.default_rng(1087)
    for z in rng.integers(-4,6,size=(100,n)):
        value=arbitrary_integer_energy(q,z)+sum(w*int(a)*(int(a)-1)//2 for w,a in zip(weights,z))
        assert value>=0
    forms=tuple((j%3-1,(1,j%2-1,0))for j in range(n))
    compiled,w=extend_on_affine_forms(tuple(q),forms)
    assert verify_integer_safe_substitution(tuple(q),forms,compiled,w)['new_variables']==0


def test_thirteen_coordinate_primitive_guard_and_exact_substitution():
    n=13;q=[0]*(n*(n+1)//2+1);q[0]=q[1]=1;q[n]=-2
    forms=tuple((j%2,(1,-1,0))for j in range(n))
    compiled,w=extend_on_affine_forms(tuple(q),forms)
    assert verify_integer_safe_substitution(tuple(q),forms,compiled,w)['new_variables']==0
    for bits in product((0,1),repeat=3):
        assert qubo_energy(compiled,bits)>=0
    with pytest.raises(ValueError):extension_weights(tuple([0]*106),14)
