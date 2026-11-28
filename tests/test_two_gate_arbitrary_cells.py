import numpy as np
from scripts.probe_two_gate_arbitrary_cells import control,prepare,exact_cell
from scripts.polish_streaming_fixed_leaf import features


def test_and_control_local_phases_are_complete_modulo_complement(tmp_path):
    control(tmp_path);d=prepare(tmp_path/'source.npz',tmp_path/'carry.json',(0,1))
    assert d['inputs']==2 and d['observed']==[0,1,2,3]
    assert len(d['phase_basis'])==2 and d['complete_parent_affine_local_intersection_rank']==3
    phases=set()
    for code in range(4):
        v=0
        for j,b in enumerate(d['phase_basis']):
            if code>>j&1:v^=b
        assert not(v&1);phases.add(v)
    assert len(phases)==4


def test_exact_arbitrary_cell_audit_checks_global_cube_and_observed_wrong_output():
    _,X=features(np.arange(8,dtype=np.uint64),3)
    q=(0,0,3,1,-2,-2,0)
    good=np.asarray([0,1,2,7]);wrong=np.asarray([4,5,6,3])
    assert exact_cell(q,X,good,wrong)
    assert not exact_cell([0]*7,X,good,wrong)


def test_extra_retained_nonlinear_control_uses_existing_native_port(tmp_path):
    control(tmp_path,extra=True);d=prepare(tmp_path/'source.npz',tmp_path/'carry.json',(0,1),2)
    assert d['inputs']==3 and d['native_input_width']==3
    assert d['extra_retained_control']==2 and d['retained_teacher_indices']==[2]
    assert d['forms'][-1]==[0,0,0,1]
