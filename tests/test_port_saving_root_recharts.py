from itertools import product

from scripts.rechart_collective_release_states import rechart_cases
from scripts.compile_port_saving_root_recharts import compile_record
from sat_qubo.integer_qubo_rechart import boolean_root_coordinate_pullback
from sat_qubo.modular_qubo import qubo_energy


def test_COPY_port_can_disappear_without_a_native_state_disappearing():
    form=(0,(1,1,-1))
    words=[w for w in range(8) if sum(a*(w>>i&1) for i,a in enumerate(form[1])) in (0,1)]
    base=dict(width=3,modulus=16,left_weights=(2,2,4),right_weights=(0,6,8),
        left_offset=1,right_offset=1,selected=words)
    before=8+3+2
    old,_=rechart_cases(base,(form,))
    assert not old
    expanded,_=rechart_cases(base,(form,),require_retirement=False)
    record=next(r for r in expanded if any(d['pivots']==(0,) for d in r['derivations']))
    assert record['case']['width']==3 and record['target_counted_variables']==before-1
    assert all(not d['retired_axes'] for d in record['derivations'])
    assert any(l==0 and r for l,r in zip(record['case']['left_weights'],record['case']['right_weights']))
    for d in record['derivations']:d['forms']=(form,)
    q=(0,0,1,1,-1,-1,0)  # T(T-1)/2 for T=x0+x1-x2.
    result,proof=compile_record(base,q,record)
    assert proof['variables_added']==0 and not proof['coefficient_solver_used']
    assert all(qubo_energy(result,bits)>=0 for bits in product((0,1),repeat=3))
    assert sum(qubo_energy(result,bits)==0 for bits in product((0,1),repeat=3))==len(words)


def test_negative_pivot_root_transfer_has_exact_source_zero_preimage():
    # Source is the three-edge equality chain, a certified nonnegative QUBO.
    q=(1,2,2,1,-2,0,0,-2,0,-2,0)
    for row,offset in (((1,-1,0,1),0),((-1,-1,0,1),1),((1,1,0,-1),-1)):
        child,proof=boolean_root_coordinate_pullback(q,1,row,offset)
        assert proof['negative_pivot_output_complemented']==(row[1]==-1)
        for bits in product((0,1),repeat=4):
            old=list(bits)
            old[1]=(bits[1]-offset-sum(a*bits[i] for i,a in enumerate(row) if i!=1))//row[1]
            energy=qubo_energy(child,bits)
            assert energy>=0
            assert (energy==0)==(old[1] in (0,1) and qubo_energy(q,old)==0)
