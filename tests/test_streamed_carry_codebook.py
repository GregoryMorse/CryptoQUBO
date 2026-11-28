from copy import deepcopy
import json
import pytest
from scripts.solve_streamed_carry_codebook import scan,replay_dual,CareOutputOracle
from sat_qubo.modular_qubo import qubo_energy
from random import Random
from scripts.filter_projected_teacher_zero_closure import run as filter_teacher


def test_exact_streamed_primal_scan_checks_entire_care_output_domain():
    data=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=2,outputs=1,input_words=[0,1,2,3],variants=[dict(output_codes=[0,0,0,1])])
    q=[0,0,3,1,-2,-2,0];check=scan(data,0,q,integer=True)
    assert check['complete']and check['checked']==8 and not check['cuts']and check['minimum_margin']==0
    bad=list(q);bad[-1]=-1
    assert scan(data,0,bad,integer=True)['cuts']


def test_streamed_weighted_row_negative_is_replayed_exactly_and_rejects_tampering(tmp_path):
    data=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=3,outputs=1,input_words=list(range(8)),variants=[dict(output_codes=[0]*7+[1])])
    path=tmp_path/'teacher.json';path.write_text(json.dumps(data));proof=filter_teacher(path,0,tmp_path/'negative.json',seconds=10)['certificate']
    certificate=dict(positive_rhs=proof['positive_wrong_weight'],inequality_word_weights=[(proof['wrong_word'],proof['positive_wrong_weight'])],
        zero_word_weights=[(w,-a)for w,a in proof['zero_word_weights']])
    assert replay_dual(data,0,certificate)['all_quadratic_moments_cancel_with_Python_integers']
    bad=deepcopy(certificate);bad['positive_rhs']+=1
    with pytest.raises(ValueError,match='RHS'):replay_dual(data,0,bad)


def test_factored_oracle_matches_independent_scalar_energy_for_all_assignments():
    rng=Random(867);data=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=3,outputs=2,
        input_words=list(range(8)),variants=[dict(output_codes=[i%4 for i in range(8)])])
    oracle=CareOutputOracle(data,0);q=[rng.randrange(-9,10)for _ in range(16)];E=oracle.energies(q,integer=True)
    for i in range(8):
        for j in range(4):assert E[i,j]==qubo_energy(q,tuple((i+(j<<3))>>k&1 for k in range(5)))
    with pytest.raises(ValueError,match='exact integer'):oracle.energies([float(v)for v in q],integer=True)
