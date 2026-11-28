from itertools import product
import numpy as np
import pytest
from compiler.parity_output_shears import two_target_shear,all_two_target_shears,input_controlled_swap
from scripts.synthesize_multioutput_root_cell import verify_atom,verify_no_atom


def test_all105seven_output_shears_are_invertible_and_preserve_parity():
    shears=all_two_target_shears(7,6);assert len(shears)==105 and all(c==6 for c,_ in shears[:15])
    for c,targets in shears:
        mapped=[two_target_shear(code,c,targets,7)for code in range(128)]
        assert len(set(mapped))==128
        for code,new in enumerate(mapped):
            assert two_target_shear(new,c,targets,7)==code and (code.bit_count()^new.bit_count())%2==0


def test_arbitrary_affine_atom_checks_full_teacher_and_actual_wrong_word():
    A=np.asarray([[1,*bits,int(sum(bits)>=2)]for bits in product((0,1),repeat=3)],dtype=np.int64)
    bad=np.asarray([1,0,0,0,1],dtype=np.int64)
    assert verify_atom(A,bad,[0,1,1,1,-2])['integer_wrong_root_value']==-2
    with pytest.raises(ValueError):verify_atom(A,bad,[0.,1.,1.,1.,-2.])


def test_exact_bad_word_obstruction_rejects_tampering():
    A=np.asarray([[1,0],[1,1]],dtype=np.int64);bad=A[0]
    cert=dict(lower_weights=[(0,-1)],upper_weights=[],wrong_bound_weight=1,negative_rhs=-1)
    assert verify_no_atom(A,bad,cert)['negative_rhs']==-1
    with pytest.raises(ValueError):verify_no_atom(A,bad,dict(cert,negative_rhs=-2))


def test_input_controlled_swaps_preserve_the_entire_repeated_radix_count():
    for control in(0,1):
        for target in range(6):
            for code in range(128):
                changed=input_controlled_swap(code,control,(target,6),7)
                assert changed.bit_count()==code.bit_count()
                assert input_controlled_swap(changed,control,(target,6),7)==code
