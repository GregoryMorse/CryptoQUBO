import copy
import pytest
import gurobipy as gp
from pysat.solvers import Solver
from compiler.cnf_cyclic_zero_master import CNF,build_master,decode_model
from scripts.synthesize_joint_cyclic_inverse_cell import solve
from scripts.synthesize_cyclic_cell_geometry_benders import replay_geometry
from tests.test_cyclic_radix_lineage import parents


def assumptions(bits,value):return [v if value>>i&1 else-v for i,v in enumerate(bits)]


@pytest.mark.parametrize('width',[2,3])
@pytest.mark.parametrize('fold_constants',[False,True])
def test_full_bitvector_adder_exhaustively_matches_modular_arithmetic(width,fold_constants):
    c=CNF(fold_constants=fold_constants);A=[c.fresh()for _ in range(width)];B=[c.fresh()for _ in range(width)];out=c.add(A,B)
    with Solver(name='g4',bootstrap_with=c.clauses)as sat:
        for a in range(1<<width):
            for b in range(1<<width):
                assert sat.solve(assumptions=assumptions(A,a)+assumptions(B,b))
                model=set(v for v in sat.get_model()if v>0)
                value=sum((v in model if v>0 else-v not in model)<<i for i,v in enumerate(out))
                assert value==(a+b)%(1<<width)


def test_master_allows_multiple_correct_zeros_and_rejects_wrong_labels():
    cnf,ids=build_master(1,2,4,[0,1],[1,1])
    fixed=assumptions(ids['base'],0)+assumptions(ids['shears'][0],0)
    # Input1 has two correct output words, 01and10. Both may be zero.
    with Solver(name='g4',bootstrap_with=cnf.clauses)as sat:
        assert sat.solve(assumptions=fixed+[ids['zero'][1+(1<<1)],ids['zero'][1+(2<<1)]])
        readout,zeros=decode_model(sat.get_model(),ids)
        assert readout['weights']==[1,1] and len(zeros)>=3
        assert not sat.solve(assumptions=fixed+[ids['zero'][1]])


def test_SAT_arithmetic_geometry_solver_recovers_known_full_inverse_cell():
    _,parent=parents()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=solve(parent,2,env,seconds=4,method='geometry_sat')
    assert result['candidate']is not None and result['candidate']['verification']['unit_pairs']==8
    assert result['SAT_auxiliaries_are_NOT_QUBO_variables']
    replay_geometry(result)
    changed=copy.deepcopy(result);changed['arithmetic_CNF_sha256']='0'*64
    with pytest.raises(ValueError,match='master changed'):replay_geometry(changed)
