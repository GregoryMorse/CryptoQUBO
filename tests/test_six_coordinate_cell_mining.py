import json
from pathlib import Path
from itertools import combinations
import numpy as np
from compiler.small_cut_facets import cut_to_quadratic
from scripts.polish_streaming_fixed_leaf import features
from scripts.mine_six_coordinate_relation_cell import find_cell,verify_witness


def test_window_mining_uses_all_teacher_patterns_and_finds_a_real_six_coordinate_cell():
    data=json.loads(Path('compiler/data/smapo_cut7_orbit_representatives.json').read_text());rep=data['representatives'][0]
    q=cut_to_quadratic(rep['coefficients'],rep['rhs'],7);_,F=features(range(64),6);E=F.astype(np.int64)@np.asarray(q)
    teacher=np.flatnonzero(E==0).tolist()
    bad=next(w for w in range(64)if E[w]>0 and w^1 in teacher)
    mask=sum(1<<w for w in teacher);result=find_cell(teacher,6,bad,0,np.asarray([q]),np.asarray([mask],dtype=np.uint64),maximum_zeroes=21)
    assert result['witness']and verify_witness(teacher,6,bad,result['witness'])['wrong_word_energy']>0


def test_pattern_refinement_pruning_is_complete_when_every_six_projection_is_too_large():
    teacher=list(range(1,128));bad=0
    for context in combinations(range(1,7),5):
        axes=(0,*context);patterns={sum((w>>i&1)<<j for j,i in enumerate(axes))for w in teacher}
        assert len(patterns)==64
    result=find_cell(teacher,7,bad,0,np.zeros((1,22),dtype=np.int16),np.asarray([0],dtype=np.uint64),maximum_zeroes=21)
    assert result['complete']and result['witness']is None and result['counters']['pattern_count_prunes']>0
