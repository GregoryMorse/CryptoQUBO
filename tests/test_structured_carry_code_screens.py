import json
from scripts.synthesize_actual_carry_gate_union import run
from scripts.screen_structured_carry_codes import seed_functions,nonlinear_phase_basis
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.synthesize_promoted_carry_relation_cell import audit_cell
from scripts.rewrite_carry_codes_by_lp import cheapest_correct_codes
from scripts.search_actual_gate_union_code_benders import master_cnf,all_axis_order_filter
from scripts.verify_actual_gate_union_order_proof import verify_rup_by_native_propagation
import pytest


def test_independent_native_RUP_checker_accepts_consequences_and_rejects_unjustified_steps():
    pytest.importorskip('pysat.solvers')
    base=[[1,2],[-1,2],[1,-2],[-1,-2]]
    assert verify_rup_by_native_propagation(base,['1 0','0'])['derived_empty_clause']
    with pytest.raises(ValueError):verify_rup_by_native_propagation([[1,2]],['1 0','0'])


@pytest.mark.parametrize('outputs',(2,3))
def test_actual_code_master_keeps_every_physical_parity_family(outputs):
    Solver=pytest.importorskip('pysat.solvers').Solver
    particular=6;kernel=(15,10);patterns=list(range(4))
    cnf,ports,_,_=master_cnf(patterns,particular,kernel,outputs)
    with Solver(name='g4',bootstrap_with=cnf) as master:
        for parameters in range(4):
            table=particular
            for j,k in enumerate(kernel):
                if parameters>>j&1:table^=k
            assumptions=[j+1 if parameters>>j&1 else -(j+1) for j in range(2)]
            for p in patterns:
                parity=table>>p&1
                for code in range(1<<outputs):
                    fixed=assumptions+[v if code>>j&1 else -v for j,v in enumerate(ports[p])]
                    assert master.solve(assumptions=fixed)==(code.bit_count()%2==parity)


@pytest.mark.parametrize('redundant_zero_codes',(False,True))
@pytest.mark.parametrize('patterns',(list(range(8)),[0,1,2,3,4,5,7]))
def test_all_axis_potential_orders_accept_actual_two_output_cells_and_tie_faces(redundant_zero_codes,patterns):
    Solver=pytest.importorskip('pysat.solvers').Solver
    # z=ab, y=z(1-c), so z XOR y=abc. Alternatively q=(z-y)^2
    # permits any sequence of 00/11 representatives, including nonmonotone
    # choices: the zero-potential tie face MUST not prune them.
    particular=0 if redundant_zero_codes else 128
    kernel=(255,170,204,240)
    cnf,ports,_,_=master_cnf(patterns,particular,kernel,2)
    extra,_,info=all_axis_order_filter(3,ports,max(abs(v) for clause in cnf for v in clause),patterns)
    assert len(info)==3 and all(x['tie_faces_included'] for x in info)
    codes=[]
    for p in range(8):
        a,b,c=(p>>j&1 for j in range(3));z=a*b
        codes.append(3*((p.bit_count()+1)%2) if redundant_zero_codes else z|((z*(1-c))<<1))
    if redundant_zero_codes:
        q=[0]*16;q[3]=q[4]=1;q[14]=-2
    else:
        first=affine_count_gate_penalty(((0,(1,0,0)),(0,(0,1,0))),3,5)
        second=affine_count_gate_penalty(((0,(0,0,0,1)),(1,(0,0,-1,0))),4,5)
        q=[a+b for a,b in zip(first,second)]
    cell=audit_cell(3,2,tuple(q),particular,255)
    assert cell and all(codes[p] in cell['all_zero_output_words'][p] for p in range(8))
    assumptions=[-(j+1) for j in range(4)]+[v if codes[p]>>j&1 else -v for p,bits in zip(patterns,ports) for j,v in enumerate(bits)]
    with Solver(name='g4',bootstrap_with=cnf+extra) as master:assert master.solve(assumptions=assumptions)


def test_correct_code_rewriting_preserves_parity_and_existing_ties():
    energy=[[0,4,3,0],[3,2,0,5],[0,1,2,4],[2,5,4,1]]
    # parity bits 0,1,1,0; row0 has two equivalent correct zero codes.
    assert cheapest_correct_codes(energy,6,[3,1,1,0])==[3,2,1,3]


def test_only_valid_output_symmetries_prune_the_structured_code_list():
    assert len(seed_functions(0))==64
    assert len(seed_functions(1))==128
    assert len(set(seed_functions(0)))==64


def test_prepared_actual_three_gate_control_has_a_full_cube_integer_construction(tmp_path):
    n=4;triples=[(0,1,2),(0,1,3),(0,2,3),(1,2,3)]*2;groups=[]
    for triple in triples:groups.append(dict(forms=[(0,[int(i==axis)for i in range(n)])for axis in triple]))
    source=tmp_path/'source.json';source.write_text(json.dumps(dict(inputs=n,outputs=8,input_words=list(range(16)),feature_groups=groups,
        atoms=[dict(feature=j)for j in range(8)for _ in range(8)])))
    prepared=run(source,tmp_path/'unused.json',(0,1,2),prepare_only=True);inputs=prepared['inputs'];width=inputs+3
    q=[0]*(width*(width+1)//2+1)
    for j,gate in enumerate(prepared['source_gate_bindings']):
        forms=[(flip,tuple((1-2*flip)*int(i==axis)for i in range(inputs)))for axis,flip in gate]
        q=[a+b for a,b in zip(q,affine_count_gate_penalty(forms,inputs+j,width))]
    care=sum(1<<p for p in prepared['actual_input_patterns'])
    assert audit_cell(inputs,3,tuple(q),prepared['parity_particular'],care)
    assert nonlinear_phase_basis(inputs,care,prepared['physical_parity_kernel'])==[]
