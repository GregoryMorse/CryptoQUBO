from itertools import product
import numpy as np
import pytest
from scripts.search_six_star_state_projections import partitions,project_codes
from scripts.search_relation_code_field_benders import oracle,replay_code_cut,output_field_matrix


def test_all_six_state_parity_partitions_are_unique_complete_and_preserve_parity():
    columns=tuple(sum((w>>j&1)<<w for w in range(64)) for j in range(6))
    for outputs,count in ((2,31),(3,90),(4,65),(5,15)):
        grammar=tuple(partitions(6,outputs));assert len(grammar)==len(set(grammar))==count
        for partition in grammar:
            codes=project_codes(columns,partition,64)
            assert all((int(c).bit_count()^w.bit_count())%2==0 for w,c in enumerate(codes))


def test_five_output_field_design_matches_actual_output_energy_differences():
    X=np.asarray(tuple(product((0,1),repeat=3)),dtype=np.int8);codes=np.asarray([i*3%32 for i in range(8)],dtype=np.int8)
    G,h=output_field_matrix(X,codes,5);q=np.arange(G.shape[1],dtype=np.int64)-20
    A=np.column_stack((X,np.ones(len(X),dtype=np.int8)))
    def energy(row,code):
        bits=[code>>j&1 for j in range(5)];v=sum(bits[j]*int(A[row]@q[j*4:(j+1)*4]) for j in range(5));k=20
        for i in range(5):
            for j in range(i+1,5):v+=int(q[k])*bits[i]*bits[j];k+=1
        return v
    assert list(G@q)==[energy(row,code)-energy(row,int(codes[row])) for code in range(32) for row in range(8)]


def test_native_fixed_five_output_positive_and_exact_negative_controls():
    gp=pytest.importorskip('gurobipy')
    try:
        env=gp.Env(empty=True);env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed solver required')
    with env:
        X=np.asarray(tuple(product((0,1),repeat=2)),dtype=np.int8)
        positive=oracle(env,X,np.asarray([0,0,0,1],dtype=np.int8),'quadratic',3,outputs=5)
        assert positive['status']=='integer_quadratic_care_graph'
        # One varying output is XOR, with all other outputs fixed zero.
        negative=oracle(env,X,np.asarray([0,1,1,0],dtype=np.int8),'field',3,outputs=5)
        assert negative['status']=='exact_obstruction'
        assert replay_code_cut(X,negative)
