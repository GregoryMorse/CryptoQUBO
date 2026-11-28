import pytest
from scripts.synthesize_promoted_carry_relation_cell import audit_cell,solve,verify_parity_family,project_live_parity_family,branch_seed_codes


def test_local_relation_allows_redundant_zero_codes_and_rejects_false_parity():
    # E=(a-b)^2,outputs a,b,one unused input. Parity0 has BOTH00and11zero.
    q=(0,1,1,0,0,-2,0)
    result=audit_cell(1,2,q,0,3)
    assert result and result['all_zero_output_words']==((0,3),(0,3))
    assert audit_cell(1,2,q,3,3) is None


def test_integer_parity_family_is_rechecked_not_trusted_from_rounded_mip_values():
    assert verify_parity_family(6,1,(3,4))
    with pytest.raises(ValueError):verify_parity_family(8,1,(3,4))


def test_conditional_cell_can_be_negative_only_outside_verified_parent_domain():
    # inputs a,t,output z: (z-a)^2-(a-t)^2. Care t=a.
    q=(0,-1,1,2,-2,0,0);parity=8;live=9
    assert audit_cell(2,1,q,parity,live) is None
    cell=audit_cell(2,1,q,parity,live,conditional=True)
    assert cell and cell['global_minimum_integer_energy']==-1
    assert cell['safe_parent_penalty_multiplier']==2
    from sat_qubo.modular_qubo import qubo_energy
    for a in (0,1):
        for t in (0,1):
            for z in (0,1):
                e=2*(a-t)**2+qubo_energy(q,(a,t,z))
                assert e>=0 and (e==0)==(a==t==z)


@pytest.mark.parametrize('outputs',(1,2,3))
def test_partial_branch_seed_respects_requested_parity_but_is_not_certificate(outputs):
    for p,v in enumerate(branch_seed_codes(5,outputs,0x9abcdef0)):
        assert 0<=v<1<<outputs and v.bit_count()%2==((0x9abcdef0>>p)&1)


def test_three_output_full_adder_parity_cell_and_all_zero_codes():
    import itertools
    from scripts.polish_streaming_fixed_leaf import features
    import numpy as np
    _,F=features(np.arange(64,dtype=np.uint64),6)
    energies=[]
    for word in range(64):
        a,b,c,p,t,u=tuple(word>>i&1 for i in range(6))
        energies.append((a+b+c-p-2*t)**2+(t-u)**2)
    point=np.linalg.lstsq(F.astype(float),np.asarray(energies),rcond=None)[0]
    q=tuple(map(int,np.rint(point)))
    cell=audit_cell(3,3,q,150,255)
    assert cell and cell['assignments']==64
    assert all(cell['all_zero_output_words'])


def test_native_three_output_and_conditional_care_models_positive_controls():
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    a=solve(3,3,150,(),255,seconds=10,seed_codes=True)
    assert a['integer_cell']
    b=solve(2,1,8,(),9,seconds=10,conditional=True,seed_codes=True)
    assert b['integer_cell'] and b['integer_cell']['conditional_on_parent_zero_domain']


def test_projection_preserves_entire_live_family_and_removes_absent_directions():
    particular=0b10101010;kernel=(0b11000000,0b00110000,0b00001100,0b00000011)
    live=0b01010101;p,ks=project_live_parity_family(particular,kernel,live)
    def family(p,ks):
        values={p}
        for k in ks:values|={v^k for v in tuple(values)}
        return values
    assert family(p,ks)=={v&live for v in family(particular,kernel)}
    p,ks=project_live_parity_family(128,(128,64,32),3)
    assert p==0 and ks==()


@pytest.mark.parametrize('normalized',(False,True))
def test_native_sparse_care_domain_does_not_constrain_absent_parity(normalized):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    # Only input pattern0 occurs. The others' parity directions are free
    # and must not become mathematical requirements on the local cell.
    result=solve(3,2,128,(128,64,32),1,seconds=10,normalized=normalized)
    assert result['integer_cell']
    assert result['live_parity_variables']==1
    assert result['original_parity_kernel_dimension']==3
    assert result['parity_family_parameters']==0


@pytest.mark.parametrize('normalized',(False,True))
def test_native_joint_small_cell_positive_and_parity_negative_controls(normalized):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    positive=solve(3,2,128,(),255,seconds=10,normalized=normalized)
    assert positive['integer_cell'] and positive['status']=='verified_integer_local_relation'
    # XOR3 with exactly ONE output has no quadratic graph;this control
    # ensures a numerical or relaxation artifact is never called a positive.
    negative=solve(3,1,150,(),255,seconds=10,normalized=normalized)
    assert negative['integer_cell'] is None
    assert negative['status']!='verified_integer_local_relation'
