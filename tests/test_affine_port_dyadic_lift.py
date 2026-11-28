import copy
import pytest
from compiler.affine_count_circuit import CountBuilder, expression, verify as verify_count, value
from compiler.affine_port_dyadic_lift import wires, construct, verify, recognize
from compiler.zero_chart_dyadic_lift import chart, energy
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def parent():
    # Redundant fixture ONLY: all odd residues mod8 are self-inverse. The
    # extra free bit and AND carry exercise multiplicity and virtual ports.
    b=CountBuilder(3)
    b.count([expression(0,[(0,1)]),expression(0,[(1,1)])])
    p=dict(modulus=8,target=1,variables=4,auxiliary_bits=2,
        coefficients=b.coefficients(),affine_count_dag=b.proof_program(),
        left_offset=1,right_offset=1,left_weights=[2,4,0,0],right_weights=[2,4,0,0])
    p['verification']=verify_count(p)
    return p


def test_virtual_parity_is_free_but_not_assumed_boolean_off_domain():
    p=parent(); zeros,columns,carry=chart(p); ports=wires(p,zeros)
    virtual=next(w for w in ports if w['virtual'])
    assert value(virtual['form'],1<<3)==-2
    assert all(value(virtual['form'],w) in (0,1) for w in zeros)
    # Duplicating the virtual input gives AND(T,T)=T. Its syndrome is
    # affine, so it can be included without changing the lift identity.
    span=BinarySpan(((1<<len(zeros))-1,*columns))
    residual,phase=span.reduce(carry^virtual['truth']);assert residual==0
    child=construct(p,[dict(inputs=[virtual['form'],virtual['form']],phase=0)],
                    [(phase>>i)&1 for i in range(5)])
    proof=verify(p,child)
    actual={w for w in range(1<<child['variables']) if energy(child['coefficients'],child['variables'],w)==0}
    assert min(energy(child['coefficients'],child['variables'],w) for w in range(1<<child['variables']))==0
    assert actual==set(proof['all_zero_words']) and proof['unit_pairs']==8


def test_solver_free_simple_lift_and_tamper_rejection():
    p=parent(); result=recognize(p,seconds=2)
    assert result['candidate'] and result['candidate']['verification']['unit_pairs']==8
    child=result['candidate'];bad=copy.deepcopy(child);bad['coefficients'][0]+=1
    with pytest.raises(ValueError,match='changed'):
        verify(p,bad)
    bad=copy.deepcopy(child);bad['left_weights'][0]^=8
    with pytest.raises(ValueError,match='changed'):
        verify(p,bad)
    with pytest.raises(ValueError):
        recognize(p,seconds=200)


@pytest.mark.parametrize('cell_count',[6,8])
def test_bounded_multi_cell_composition_keeps_all_new_outputs_and_exact_zero_chart(cell_count):
    p=parent();zeros,columns,carry=chart(p)
    virtual=next(w for w in wires(p,zeros) if w['virtual'])
    # Repeated Boolean ports are a proof control, NOT a useful result.
    # Their XOR vanishes, so the original affine carry phase still applies.
    span=BinarySpan(((1<<len(zeros))-1,*columns));rem,phase=span.reduce(carry);assert rem==0
    cells=[dict(inputs=[virtual['form'],virtual['form']],phase=0) for _ in range(cell_count)]
    child=construct(p,cells,[(phase>>i)&1 for i in range(5)])
    proof=verify(p,child)
    n=5+cell_count
    assert child['variables']==n and proof['unit_pairs']==8
    actual={w for w in range(1<<n) if energy(child['coefficients'],n,w)==0}
    assert actual==set(proof['all_zero_words'])
    assert all(energy(child['coefficients'],n,w)>=0 for w in range(1<<n))
    with pytest.raises(ValueError):
        construct(p,[cells[0]]*9,[(phase>>i)&1 for i in range(5)])
