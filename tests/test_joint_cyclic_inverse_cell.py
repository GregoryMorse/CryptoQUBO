import copy,json
from pathlib import Path
import gurobipy as gp
import pytest
from scripts.synthesize_joint_cyclic_inverse_cell import problem,solve,run,replay,normalized_parent_seed
from tests.test_cyclic_radix_lineage import parents


def test_joint_readout_recovers_inverse_cell_and_verified_parent_seed():
    _,parent=parents();p=problem(parent,3);s=normalized_parent_seed(parent,p)
    assert s['weights']==[1,1,1]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        seeded=solve(parent,3,env,seconds=3,seed_parent=True)
        compact=solve(parent,2,env,seconds=3)
    for result in(seeded,compact):
        assert result['candidate']is not None
        assert result['candidate']['verification']['unit_pairs']==8
        assert result['candidate']['auxiliary_bits']==0
    assert compact['candidate']['variables']==5


def test_joint_prefix_can_repair_the_fixed_decoder_negative_control():
    R=[2,4,8,16,32,64,0];L=[(pow(1+w,-1,128)-1)%128 for w in R[:-1]]+[64];L[3]=(L[3]+64)%128
    chart=dict(modulus=128,target=1,variables=7,auxiliary_bits=0,left_offset=1,right_offset=1,left_weights=L,right_weights=R)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=solve(chart,1,env,seconds=6,fixed_weights=[1])
    assert result['candidate']is not None
    assert result['candidate']['verification']['unit_pairs']==64


def test_joint_source_and_actual_full_lift_are_replayed(tmp_path,monkeypatch):
    import scripts.synthesize_joint_cyclic_inverse_cell as module
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(module,'ROOT',tmp_path)
    _,parent=parents();source=Path('source.json');source.write_text(json.dumps(dict(source_parent=parent)))
    r=run(source,Path('result.json'),3,seconds=3,seed_parent=True)
    assert replay(r)['source_bound_integer_positive']
    bad=copy.deepcopy(r);bad['records'][0]['chosen_readout']['weights'][0]+=1
    with pytest.raises(ValueError):replay(bad)
