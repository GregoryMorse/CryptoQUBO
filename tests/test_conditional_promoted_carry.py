from copy import deepcopy
import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,restrict_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_vector
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,gate_coefficients
from scripts.derive_dyadic_quadratic_gate_lift import Signal
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.search_conditional_scalar_carry import fixed_conditional_cell,set_classifier_truth


def known_record(outputs=1,negative_parent_factor=0):
    source=compile_shared_inverse_leaf(128);base=audited_active_core(source);g=promoted_geometry(base)
    axes=tuple(range(base['width']+1));width=len(axes)+outputs
    gate=Signal('majority',0,0,'majority',(0,1,4),(0,0,0))
    q=list(gate_coefficients(gate,len(axes),width))
    if outputs==3:
        lin=[0]*width;lin[-2:]=[1,1]
        equality=_zero_auxiliary_vector(0,lin,{(width-2,width-1):-2})
        q=[a+b for a,b in zip(q,equality)]
    elif outputs==4:
        # All four visible half-modulus output digits are counted. The three
        # extra control digits are pinned rather than silently left free.
        for j in range(len(axes)+1,width):q[j]+=1
    parent=restrict_coefficients(base['seed'],tuple((i,0,1) for i in range(base['width'])),width)
    q=tuple(int(a-negative_parent_factor*b) for a,b in zip(q,parent))
    table=sum(int(sum(w>>i&1 for i in (0,1,4))>=2)<<w for w in range(1<<len(axes)))
    return dict(source=source,input_axes=axes,outputs=outputs,parity_table=table,
        live_pattern_mask=sum(1<<w for w in g['words']),integer_cell=dict(coefficients=q))


@pytest.mark.parametrize('outputs',(1,3,4))
@pytest.mark.parametrize('negative_parent_factor',(0,5))
def test_conditional_compiler_repairs_domain_and_composes_every_zero_code(outputs,negative_parent_factor):
    data=known_record(outputs,negative_parent_factor)
    # These untrusted hints must not control the actual proof or zero set.
    data['integer_cell'].update(safe_parent_penalty_multiplier=0,all_zero_output_words=[])
    result=compile_record(data);leaf=result['disjoint_leaf']
    assert leaf['existing_variables']==17+outputs and leaf['auxiliary_bits']==0
    assert result['off_parent_domain_integer_gap_at_least']>=1
    assert result['all_high_orbit_unit_pairs']==128
    assert len(leaf['verification']['all_zero_words'])==(256 if outputs==3 else 128)
    assert result['all_local_zero_codes_composed']==(32 if outputs==3 else 16)
    assert leaf['verification']['COPY_and_four_offset_faces_coefficientwise_verified']
    if negative_parent_factor:assert result['parent_penalty_multiplier']>1


def test_conditional_compiler_rejects_false_parity_and_negative_energy_on_care():
    data=known_record();bad=deepcopy(data);bad['parity_table']^=data['live_pattern_mask']
    with pytest.raises(ValueError):compile_record(bad)
    bad=deepcopy(data);q=list(bad['integer_cell']['coefficients']);q[-1]-=1
    bad['integer_cell']['coefficients']=q
    with pytest.raises(ValueError):compile_record(bad)


def test_native_classifier_filter_and_full_LP_controls():
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    bits=np.asarray([[w>>i&1 for i in range(2)] for w in range(4)],dtype=np.int8)
    A=np.column_stack((bits,np.ones(4)))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model(env=env) as model:
            v=model.addMVar(3,lb=-gp.GRB.INFINITY);c=model.addConstr(A@v>=np.ones(4))
            set_classifier_truth(c,np.asarray([0,0,0,1]));model.optimize();assert model.Status==gp.GRB.OPTIMAL
            set_classifier_truth(c,np.asarray([0,1,1,0]));model.optimize();assert model.Status==gp.GRB.INFEASIBLE
        found,_=fixed_conditional_cell(env,bits,np.asarray([0,0,0,1]),2,seconds=5)
        assert found and found['integer_cell']
