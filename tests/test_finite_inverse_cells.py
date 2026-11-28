from compiler.finite_inverse_cells import PENTAGON_ORDER,pentagon_relation_coefficients,pentagon_inverse13_leaf
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,residues)
from scripts.audit_partial_alias_candidate import gray_audit


def test_pentagon_energy_and_twelve_ground_states_have_an_exact_counting_proof():
    constant,linear,pairs=_zero_auxiliary_terms(pentagon_relation_coefficients(),5)
    zeros=[]
    for word in range(32):
        bits=[word>>i&1 for i in range(5)];s=sum(bits)
        edges=sum(bits[PENTAGON_ORDER[i]]*bits[PENTAGON_ORDER[(i+1)%5]]for i in range(5))
        formula=s*(s+1)//2-3*edges
        actual=constant+sum(a*b for a,b in zip(linear,bits))+sum(a*bits[i]*bits[j]for(i,j),a in pairs.items())
        assert actual==formula and actual>=0
        if actual==0:zeros.append(word)
    assert len(zeros)==12 and 0 in zeros and 31 in zeros
    assert all((word^31)in zeros for word in zeros)


def test_solver_free_pentagon_replays_the_new_published_13_cell_exactly():
    leaf=pentagon_inverse13_leaf();scalar=gray_audit(leaf)
    assert leaf['variables']==5 and leaf['auxiliary_bits']==0
    assert metrics(leaf)['maxQ']==2 and metrics(leaf)['quadratic_terms']==10
    assert metrics(leaf)['maxh']==0 and metrics(leaf)['maxJ']==.5
    assert scalar['all_zero_words']==leaf['verification']['all_zero_words']
    assert leaf['verification']['unit_pairs']==12
    assert inverse_leaf_fingerprint(leaf)==inverse_leaf_fingerprint(compile_shared_inverse_leaf(13))
    assert inverse_leaf_fingerprint(leaf)==inverse_leaf_fingerprint(compile_shared_inverse_leaf(13,coefficient_cap=2))


def test_every_unit_target_uses_the_same_pentagon_energy_without_a_solver():
    leaf=pentagon_inverse13_leaf()
    for k in range(1,13):
        scaled=dict(leaf,target=k,right_offset=k*leaf['right_offset']%13,
            right_weights=tuple(k*w%13 for w in leaf['right_weights']))
        actual={residues(scaled,[(word>>i)&1 for i in range(5)])
            for word in leaf['verification']['all_zero_words']}
        assert actual=={(a,k*pow(a,-1,13)%13)for a in range(1,13)}
        assert scaled['coefficients']==leaf['coefficients']


def test_finite23_root_network_has_an_exact_nonnegativity_and_integrality_proof():
    from compiler.finite_inverse_cells import (
        UNIT23_ROOT_NUMERATORS,UNIT23_ROOT_WEIGHTS,affine_root_inverse23_coefficients)
    q=affine_root_inverse23_coefficients();c,L,Q=_zero_auxiliary_terms(q,10)
    zeros=[]
    for word in range(1024):
        bits=[word>>i&1 for i in range(10)]
        numerator=0
        for weight,root in zip(UNIT23_ROOT_WEIGHTS,UNIT23_ROOT_NUMERATORS):
            t=root[0]+sum(a*b for a,b in zip(root[1:],bits))
            assert t*(t-1)>=0
            numerator+=weight*t*(t-1)
        assert numerator%4==0
        energy=c+sum(a*b for a,b in zip(L,bits))+sum(a*bits[i]*bits[j]for(i,j),a in Q.items())
        assert energy==numerator//4
        if energy==0:zeros.append(word)
    assert len(zeros)==22


def test_finite23_compiler_reconstructs_the_published_Q2_formula_without_a_solver():
    from compiler.finite_inverse_cells import affine_root_inverse23_leaf
    leaf=affine_root_inverse23_leaf()
    assert inverse_leaf_fingerprint(leaf)==inverse_leaf_fingerprint(compile_shared_inverse_leaf(23,coefficient_cap=2))
    assert leaf['variables']==10 and leaf['auxiliary_bits']==0
    assert metrics(leaf)['maxQ']==2 and metrics(leaf)['nnz']==38
    assert gray_audit(leaf)['all_zero_words']==leaf['verification']['all_zero_words']


def test_finite23_compiler_handles_every_unit_target_and_preserves_offsets():
    import pytest
    from compiler.finite_inverse_cells import affine_root_inverse23_leaf
    parent=affine_root_inverse23_leaf()
    for k in range(1,23):
        leaf=affine_root_inverse23_leaf(k)
        actual={residues(leaf,[(w>>i)&1 for i in range(10)])for w in parent['verification']['all_zero_words']}
        assert actual=={(x,k*pow(x,-1,23)%23)for x in range(1,23)}
        assert leaf['coefficients']==parent['coefficients']
    for k in (0,23,True,1.5):
        with pytest.raises(ValueError):affine_root_inverse23_leaf(k)
