import numpy as np
from scripts.polish_conditional_component_gauge import neighborhood
from scripts.profile_conditional_parent_ratio import evaluate


def test_neighbor_component_rows_are_exact_scalar_energy_differences():
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0);zeros=[0,3]
    D,energy,off,axes=neighborhood([P],Q,3,zeros)
    for block,flips in enumerate(axes):
        for i,zero in enumerate(zeros):
            word=zero
            for axis in flips:word^=1<<axis
            row=block*len(zeros)+i
            assert D[row,0]==evaluate(P,word,3)
            assert energy[row]==evaluate(Q,word,3)
            assert off[row]==(evaluate(P,word,3)>0)
    assert np.all((D[:,0]*4+energy)[off]>=1)
