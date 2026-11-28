import time
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.search_seeded_nested_four_carry import find_nested,gate_column
from scripts.compile_conditional_promoted_carry import direct_literal_gate_polynomial,verify_direct_gate_sum
from sat_qubo.modular_qubo import qubo_energy


def test_seeded_helper_reuse_recovers_a_four_node_DAG_and_exact_gate_polynomial():
    n=8;N=1<<n;columns=tuple(_column(w>>i&1 for w in range(N)) for i in range(n));mask=(1<<N)-1
    span=BinarySpan((mask,*columns));h=gate_column(columns,'majority',(0,1,2),(0,0,0),mask)
    target=h^(h&columns[3])^gate_column((*columns,h),'majority',(n,4,5),(0,0,0),mask)^(columns[6]&columns[7])
    cells,decision=find_nested(columns,span,target,[dict(kind='majority',inputs=(0,1,2))],rows=N,deadline=time.monotonic()+10)
    assert cells and len(cells)<=4
    parity=0
    for c in cells:parity^=c.column
    assert not span.reduce(target^parity)[0]
    width=n+len(cells);q=[0]*(width*(width+1)//2+1);descriptors=[]
    for j,c in enumerate(cells):
        q=[a+b for a,b in zip(q,direct_literal_gate_polynomial(c.kind,c.inputs,c.phases,n+j,width))]
        descriptors.append(dict(kind=c.kind,inputs=c.inputs,phases=c.phases))
    assert verify_direct_gate_sum(q,n,len(cells),descriptors)['global_nonnegativity_proved']
    for word in range(N):
        bits=tuple(word>>i&1 for i in range(n))+tuple(c.column>>word&1 for c in cells)
        assert qubo_energy(q,bits)==0


def test_fixed_depth_two_quadratic_helper_family_exactly_excludes_a_quartic_fullcube_target():
    n=7;N=1<<n;columns=tuple(_column(w>>i&1 for w in range(N)) for i in range(n));mask=(1<<N)-1
    target=columns[0]&columns[1]&columns[2]&columns[3]
    cells,decision=find_nested(columns,BinarySpan((mask,*columns)),target,[dict(kind='majority',inputs=(0,1,2))],rows=N,deadline=time.monotonic()+10)
    assert cells is None and decision['status']=='complete_selected_helper_depth_two_grammar_no_match'
