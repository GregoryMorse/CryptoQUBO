from itertools import product
import numpy as np
import pytest
from pysat.solvers import Solver
from scripts.search_modular_boolean_cell_remainders import ResidueBDD, modular_remainder_cnf, add_output_novelty
from scripts.certify_even_divisor_cell_boundary import quadratic_zero_cnf, canonical_output
from scripts.export_current_affine_root_problem import root_problem


@pytest.mark.parametrize('modulus',(3,5,6,7,10,14))
def test_residue_BDD_matches_signed_arithmetic_on_every_assignment(modulus):
    terms=((1,-4),(2,2),(3,7),(4,-3))
    bdd=ResidueBDD(4)
    literal=bdd.encode_residue(terms,3,modulus);bdd.add([literal])
    with Solver(name='m22',bootstrap_with=bdd.clauses) as solver:
        for bits in product((0,1),repeat=4):
            assumptions=[j+1 if v else -(j+1) for j,v in enumerate(bits)]
            expected=sum(w*bits[j-1] for j,w in terms)%modulus in(0,1)
            assert solver.solve(assumptions=assumptions)==expected


def test_range_and_residue_BDD_nodes_do_not_alias_different_predicates():
    bdd=ResidueBDD(3);terms=((1,1),(2,1),(3,1))
    exact=bdd.encode(terms,3,3)
    modular=bdd.encode_residue(terms,3,3)
    with Solver(name='m22',bootstrap_with=bdd.clauses)as solver:
        assert solver.solve(assumptions=[-1,-2,-3,modular,-exact])
        assert solver.solve(assumptions=[1,2,3,modular,exact])


def test_odd_divisor_remainder_admits_the_nonquadratic_control():
    words=[w for w in range(32) if w.bit_count()in(0,1,3,4)]
    A,minor,N,C=root_problem(words,5)
    b=(A@np.asarray([0,1,1,1,1,1]))[np.asarray(minor)]%3
    bdd=modular_remainder_cnf(C,[],3)
    with Solver(name='m22',bootstrap_with=bdd.clauses) as solver:
        assert solver.solve(assumptions=[j+1 if v else -(j+1) for j,v in enumerate(b)])
    R=C@b;r=R%3;z=(R-r)//3
    assert np.array_equal(z,np.asarray([w.bit_count()//3 for w in words]))


def test_root_exclusion_and_zero_fiber_CNF_have_literal_semantics():
    A,minor,N,C=root_problem(list(range(8)),3)
    bdd=modular_remainder_cnf(C,[(0,0,0,0)],3)
    with Solver(name='m22',bootstrap_with=bdd.clauses) as solver:
        assert not solver.solve(assumptions=[-1,-2,-3,-4])
        assert solver.solve(assumptions=[-1,2,-3,-4])
    cnf,_,_,_=quadratic_zero_cnf(A)
    with Solver(name='m22',bootstrap_with=cnf) as solver:
        for mask in range(8):
            assert solver.solve(assumptions=[j+1 if mask>>j&1 else -(j+1) for j in range(3)])==(mask.bit_count()<=1)


def test_canonical_even_boundary_detects_extra_divisor4_control():
    words=[w for w in range(64)if w.bit_count()in(0,1,4,5)]
    A,minor,N,C=root_problem(words,6)
    assert np.array_equal(canonical_output(A,N,np.asarray(minor),63,4),np.asarray([w.bit_count()//4 for w in words]))
    assert canonical_output(A,N,np.asarray(minor),63,8)is None


def test_residue_novelty_recovers_high_control_and_rejects_a_literal():
    from scripts.polish_streaming_fixed_leaf import features
    from scripts.probe_carry_quadratic_rank import relation_coset
    words=[w for w in range(32)if w.bit_count()in(0,1,3,4)]
    A,minor,N,C=root_problem(words,5)
    _,F=features(words,5)
    packed=np.packbits(F.astype(np.uint8),axis=1,bitorder='little')
    _,_,dual,_=relation_coset([int.from_bytes(v.tobytes(),'little') for v in packed],0)
    indices=[];offsets=[0]
    for word in dual:
        indices.extend(j for j in range(len(A))if word>>j&1);offsets.append(len(indices))
    bdd=modular_remainder_cnf(C,[],3);add_output_novelty(bdd,C,3,np.asarray(indices),np.asarray(offsets))
    with Solver(name='m22',bootstrap_with=bdd.clauses)as solver:
        high=(A@np.asarray([0,1,1,1,1,1]))[np.asarray(minor)]%3
        literal=A[np.asarray(minor),1]
        assert solver.solve(assumptions=[j+1 if v else -(j+1) for j,v in enumerate(high)])
        assert not solver.solve(assumptions=[j+1 if v else -(j+1) for j,v in enumerate(literal)])
