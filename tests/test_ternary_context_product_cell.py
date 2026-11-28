import numpy as np
from scripts.search_ternary_context_product_cell import prefix_table,prefix_coefficients,decoder_candidates,conditional_table,verify_and_extend


def test_exact_majority_carry_and_prefix_semantic_coverage():
    inputs,target,groups=prefix_table()
    assert inputs.shape==(88,12) and len(groups)==54
    a,b,c,d,e,mt,mu,z,h=inputs[:,[0,1,2,3,4,7,8,9,10]].T
    assert np.all((1-2*a)*(b+c-1)*(d+e-1)==1-2*a-c-e-mt-mu+z+3*h)
    assert np.all(h==(a+mt+mu>=2))
    assert len(prefix_coefficients())==92


def test_context_label_coverage_and_false_point_rejection():
    labels,report=decoder_candidates()
    assert report['context_labels_enumerated']==729
    assert len(labels)==report['group_feasible_decoders']
    for decoder in labels[:4]:
        bits,matrix,valid,groups=conditional_table(decoder)
        assert bits.shape==(176,13) and matrix.shape==(176,92)
        assert len(groups)==54 and all(groups)
        assert verify_and_extend((0,)*92,decoder) is None


def test_portable_farkas_verification_and_rounding_are_exact():
    from scripts.search_ternary_context_product_cell import verify_conditional_farkas,recover_conditional_farkas
    matrix=np.asarray(((1,0),(0,1),(1,1)),dtype=np.int64);thresholds=np.asarray((1,0,0))
    proof=dict(inequality_weights=[(0,1),(1,1)],zero_weights=[(2,-1)],positive_rhs=1)
    assert verify_conditional_farkas(proof,matrix,thresholds,[2])
    assert not verify_conditional_farkas(dict(proof,positive_rhs=2),matrix,thresholds,[2])
    assert not verify_conditional_farkas(proof,matrix,thresholds,[])
    recovered=recover_conditional_farkas(np.asarray((-1.,-1.,0.)),np.asarray((1.,)),matrix,thresholds,[2])
    assert recovered is not None and verify_conditional_farkas(recovered,matrix,thresholds,[2])


def test_exact_farkas_circuit_forces_all_positive_rows_zero_across_labels():
    matrix=np.asarray(((1,0),(0,1),(1,1)),dtype=np.int64)
    # This conclusion uses nonnegativity and the supported zero equations,
    # not any particular affine decoder or previous invalid-row labeling.
    for x in range(-3,4):
        for y in range(-3,4):
            energies=matrix@np.asarray((x,y))
            if np.all(energies[:2]>=0) and energies[2]==0:
                assert np.all(energies[:2]==0)


def test_merged_inverse_correction_target_is_exact_for_all_243_units():
    from itertools import product
    covered=set()
    for s,t,u,v,w in product((-1,1),(-1,0,1),(-1,0,1),(-1,0,1),(-1,0,1)):
        x=(s+3*t+9*u+27*v+81*w)%243
        # Do NOT require independent encodings of the three corrections.
        # Their weighted sum is the actual weaker inverse-leaf target.
        merged=(2*s*t*u+3*s*u*u+6*s*t*v)%9
        y=(s-30*t-9*u-27*v-81*w+90*s*t*t+27*merged)%243
        assert x*y%243==1
        covered.add(x)
    assert len(covered)==162
