import numpy as np
import pytest

from scripts.synthesize_ternary_product_cell import (input_table,gate_values,cell_polynomial,verify_cell,search)
from sat_qubo.modular_qubo import qubo_energy


def test_canonical_trit_aliases_are_complete_and_independent_of_other_cells():
    inputs,target,_triples=input_table()
    assert len(inputs)==18
    a,b,c,d,e=inputs[:,:5].T
    assert np.all(b<=c) and np.all(d<=e)
    assert len({(int(aa),int(bb+cc-1),int(dd+ee-1)) for aa,bb,cc,dd,ee in inputs[:,:5]})==18
    assert set(map(int,target))=={-1,0,1}


@pytest.mark.parametrize('kind,nodes,phases',[('and',(0,1),(0,1)),('majority',(0,1,2),(1,0,1))])
def test_literal_cell_polynomial_is_exact_nonnegative_graph(kind,nodes,phases):
    gate=dict(kind=kind,nodes=nodes,phases=phases);q=cell_polynomial((),[gate],False)
    for word in range(64):
        bits=tuple(word>>i&1 for i in range(6));inputs=np.asarray([bits[:5]],dtype=np.int64)
        correct=bits[5]==int(gate_values(inputs,gate)[0])
        assert qubo_energy(q,bits)>=0
        assert (qubo_energy(q,bits)==0)==correct


def test_exact_signed_product_four_cross_majority_identity_is_positive_control():
    known=((0,1,3),(0,1,4))
    gates=[dict(kind='majority',nodes=nodes,phases=(0,0,0)) for nodes in ((0,2,3),(0,2,4))]
    decoder=((1,-2,-1,-1,-1,-1,1,1,1,1),1)
    cell=verify_cell(known,gates,decoder,0,False)
    assert cell['verification']['semantic_trit_groups']==18
    assert len(cell['verification']['all_zero_words'])==32
    assert cell['hidden_auxiliaries']==0


def test_exact_circuit_synthesizer_recovers_known_four_state_control_without_coefficient_solver():
    result=search('cross_control',9,15,True)
    assert result['status']=='sat' and not result['coefficient_solver_used']
    assert result['certificates'][0]['verification']['exact_integer_cube_verified']


def test_literal_output_identification_counts_only_truly_new_ports():
    from scripts.synthesize_ternary_product_cell import fold_output_functions
    inputs,_target,_triples=input_table();fresh=(inputs[:,0]+inputs[:,1]+inputs[:,3])%2
    new,bindings=fold_output_functions(inputs,(1-inputs[:,5],fresh))
    assert len(new)==1 and bindings==[(5,1),(7,0)]
    new,bindings=fold_output_functions(inputs,(fresh,1-fresh))
    assert len(new)==1 and bindings==[(7,0),(7,1)]
