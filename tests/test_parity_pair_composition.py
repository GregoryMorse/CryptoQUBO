from compiler.affine_count_circuit import CountBuilder,expression,verify
from compiler.promised_counter_cell import synthesize
from compiler.certified_cell_program import verify_leaf_program
from scripts.scout_parity_pair_coordinates import compose


def test_whole_leaf_composition_uses_exact_decoders_and_nonnegative_cell_sum():
    # Redundant zero-output fixture ONLY, never a catalog entry. It proves
    # the whole-leaf composition/auditor works without assuming local cells
    # alone establish modular arithmetic correctness.
    builder=CountBuilder(5)
    for _ in range(3):
        builder.majority([expression(0),expression(0),expression(0)])
    right=[2,4,8,16,32,0,0,0]
    left=[(pow(1+(1<<(j+1)),-1,64)-1)%64 for j in range(5)]+[32]*3
    parent=dict(modulus=64,target=1,variables=8,auxiliary_bits=0,
        left_offset=1,right_offset=1,left_weights=left,right_weights=right,
        coefficients=builder.coefficients(),affine_count_dag=builder.proof_program())
    parent['verification']=verify(parent)
    cell=synthesize(1,{0:0,1:0},seconds=1)['candidate'];assert cell
    child=compose(parent,[5,6,7],[0],cell)
    assert child['variables']==7 and child['auxiliary_bits']==0
    assert child['verification']['unit_pairs']==32
    assert len(child['verification']['all_zero_words'])==32
    assert verify_leaf_program(child)
