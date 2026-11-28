import itertools
import numpy as np
from scripts.derive_dyadic_contextual_gate_lift import physical_gate_alphabet,gate_polynomial,best_core_gauge
from scripts.derive_dyadic_quadratic_gate_lift import Signal,_column
from scripts.polish_streaming_fixed_leaf import features
from scripts.synthesize_affine_parity_relation_cell import H5


def test_H5_is_exactly_the_affine_complement_of_five_cycle_edge_parity():
    edges=((1,2),(0,3),(2,3),(0,4),(1,4))
    truth=0
    for word in range(32):
        value=1
        for a,b in edges:value^=((word>>a)&1)*((word>>b)&1)
        truth|=value<<word
    assert truth==H5


def test_physical_alphabet_keeps_realizations_even_when_context_columns_equal():
    columns=(0b1010,0b1010,0b1100)
    gates=list(physical_gate_alphabet(columns,4))
    assert len(gates)==16
    assert len({gate.column for gate in gates})<len(gates)


def test_literal_graph_penalties_are_nonnegative_and_exact_for_every_assignment():
    for inputs,kind in ((2,'and'),(3,'majority')):
        width=inputs+1;_,matrix=features(np.arange(1 << width),width)
        for phase in itertools.product((0,1),repeat=inputs):
            gate=Signal('test',0,0,kind,tuple(range(inputs)),phase)
            q=gate_polynomial(dict(core=width),gate,inputs)
            energy=matrix@np.asarray(q)
            for word,value in enumerate(energy):
                literals=[((word>>i)&1)^p for i,p in enumerate(phase)]
                target=int(all(literals)) if inputs==2 else int(sum(literals)>=2)
                assert value>=0
                assert (value==0)==(((word>>inputs)&1)==target)


def test_vectorized_gauge_score_matches_explicit_pullbacks():
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    q=(1,-2,3,2,-1,-2,4)
    mask,score=best_core_gauge(q,3)
    choices=[]
    for word in range(8):
        gauged=restrict_coefficients(q,tuple((i,(word>>i)&1,1-2*((word>>i)&1)) for i in range(3)),3)
        choices.append(((max(map(abs,gauged)),sum(v!=0 for v in gauged),sum(map(abs,gauged))),word))
    assert (score,mask)==min(choices)
