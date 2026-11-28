import numpy as np
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_dyadic_smaller_digit_lift import make_small_digit_case,phase_census
from scripts.search_dyadic_smaller_digit_faces import candidate_faces
from scripts.probe_dyadic_repeated_input_lift import required


def test_candidate_faces_choose_one_correct_representative_of_every_actual_unit():
    case=make_small_digit_case(compile_shared_inverse_leaf(512))
    census=phase_census(case)
    assert census['arithmetic_admissible_phases']
    for word in census['arithmetic_admissible_phases'][:3]:
        phase=tuple((word>>i)&1 for i in range(13));rhs=required(case,phase);faces=list(candidate_faces(case,phase))
        assert faces
        fingerprints=[]
        for _,selected in faces:
            assert len(selected)==512 and np.all(rhs[selected]==0)
            assert all(int(row) in rows for row,rows in zip(selected,case['groups'].values()))
            fingerprints.append(selected.tobytes())
        assert len(fingerprints)==len(set(fingerprints))
