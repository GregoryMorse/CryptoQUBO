from sat_qubo.ternary_unit_chart import (
    canonical_unit27_parent_leaf,signed_trit_product_states,signed_trit_product_cell,
    midpoint_unit243_leaf,encode_unit243,canonical_unit81_state_bits)
from sat_qubo.shared_inverse_leaf import residues,metrics,compile_shared_inverse_leaf
from sat_qubo.modular_qubo import qubo_energy


def test_precision_carry_is_a_MAJ3_and_repairs_integer_product_exactly():
    parent=canonical_unit27_parent_leaf()
    for word in parent['verification']['all_zero_words']:
        bits=[word>>i&1 for i in range(5)];a,b,c,d,e=bits
        h,i,C=signed_trit_product_states(bits)
        assert C==int(a+(1-c)+e>=2)
        assert (2*a-1)*(c-b)*(d+e-1)==-1-a+c-e-h+i+3*C


def test_reusable_signed_product_cell_has_no_hidden_coordinates():
    cell=signed_trit_product_cell()
    assert cell['variables']==8 and cell['output_state_bits']==3 and cell['hidden_coordinates']==0
    assert cell['maxQ']==3 and len(cell['all_zero_words'])==18
    for word in cell['all_zero_words']:
        bits=[word>>i&1 for i in range(8)];a,b,c,d,e=bits[:5]
        assert cell['product_offset']+sum(w*b for w,b in zip(cell['product_weights'],bits))==(2*a-1)*(c-b)*(d+e-1)


def test_finite243_circuit_is_Q5_sparse_and_exhaustively_complete():
    leaf=midpoint_unit243_leaf()
    assert leaf['variables']==14 and leaf['auxiliary_bits']==0
    assert metrics(leaf)['maxQ']==5 and metrics(leaf)['quadratic_terms']==36
    assert metrics(leaf)['nnz']==43 and metrics(leaf)['L1']==83
    assert metrics(leaf)['maxh']==0
    assert leaf['verification']['unit_pairs']==162
    assert leaf['verification']['complete_cube_assignments']==16384
    assert len(leaf['verification']['all_zero_words'])==216


def test_finite243_witness_encoder_uses_no_inverse_or_solver():
    for gauge in(False,True):
        leaf=midpoint_unit243_leaf(gauge=gauge);words=set()
        for value in range(243):
            if value%3==0:continue
            bits=encode_unit243(value,gauge=gauge);words.add(bits)
            assert residues(leaf,bits)==(value,pow(value,-1,243))
            assert qubo_energy(leaf['coefficients'],bits)==0
        assert len(words)==162


def test_finite243_zero_relation_equals_the_declared_acyclic_circuit():
    leaf=midpoint_unit243_leaf(gauge=False);zeros=set(leaf['verification']['all_zero_words'])
    for word in range(16384):
        bits=[word>>i&1 for i in range(14)]
        a,b,c,d,e,f,g=bits[:7]
        domain=len({a,b,c})>1 and len({a,1-d,e})>1 and len({a,1-f,g})>1
        expected=(domain and tuple(bits[9:12])==signed_trit_product_states(bits[:5])
            and tuple(bits[12:])==canonical_unit81_state_bits((a,b,c,f,g)))
        assert(word in zeros)==expected


def test_preserved_Q3_243_frontier_keeps_the_finite_circuit_but_not_its_old_energy_claim():
    leaf=compile_shared_inverse_leaf(243,coefficient_cap=3)
    assert leaf['variables']==14 and metrics(leaf)['maxQ']==3
    assert metrics(leaf)['maxh']==0 and metrics(leaf)['quadratic_terms']==41
    assert leaf['energy_is_NOT_claimed_to_be_the_source_cell_sum']
    assert 'product_cell_ports'not in leaf and 'energy_free_high_input_ports'not in leaf
    assert leaf['verification']['all_zero_words']==midpoint_unit243_leaf()['verification']['all_zero_words']
