import pytest
import json
from pathlib import Path
from compiler.decoder_spectator_quotient import restrict_and_restore_energy,quotient
from sat_qubo.shared_inverse_leaf import shared_leaf_rank,verify_shared_leaf


def original81():
    return dict(modulus=81,target=1,variables=10,auxiliary_bits=0,left_offset=17,right_offset=35,
        left_weights=[2,78,3,9,9,54,54,0,0,0],right_weights=[47,39,69,72,18,27,27,36,27,54],
        coefficients=[0,2,1,1,-1,2,0,1,1,-1,2,1,-2,1,0,0,0,-2,0,1,-1,-1,0,0,-1,-2,-2,-2,-1,0,0,2,-1,-2,0,0,0,-1,2,2,-2,2,-1,2,2,-2,0,0,0,0,0,0,-2,1,1,2])


def test_collective_ternary_rewrite_works_when_each_single_restriction_loses_coverage():
    parent=original81();assert verify_shared_leaf(parent)['unit_pairs']==54
    for i in(5,6):
        with pytest.raises(ValueError,match='missing unit pairs'):restrict_and_restore_energy(parent,[i])
        with pytest.raises(ValueError,match='fiber'):quotient(parent,[i])
    point=restrict_and_restore_energy(parent,[5,6])
    assert shared_leaf_rank(parent)==(10,0,2,1,37,56)
    assert shared_leaf_rank(point)==(10,0,2,1,33,48)
    assert point['verification']['unit_pairs']==54 and len(point['verification']['all_zero_words'])==72
    assert point['spectator_energy_restriction_proof']['whole_fiber_feasibility_equivalence_NOT_claimed']
    assert quotient(parent,[5,6])['proof']['fixed_decoder_QUBO_feasibility_equivalent']


def test_catalog_probe_skips_trivial_zero_variable_entries_and_replays_snapshots(tmp_path,monkeypatch):
    import scripts.probe_collective_spectator_energy as module
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(module,'ROOT',tmp_path)
    trivial=dict(modulus=2,target=1,variables=0,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[],right_weights=[],coefficients=[0])
    source=Path('shared.json');source.write_text(json.dumps(dict(entries=[trivial,original81()])))
    profile=Path('Q2.json');profile.write_bytes(source.read_bytes())
    monkeypatch.setattr(module,'SHARED_CATALOG',source);monkeypatch.setattr(module,'SHARED_MAXQ2_CATALOG',profile)
    result=module.run(Path('output/report.json'))
    assert result['skipped_outside1_to16_variables']==1
    assert module.replay(result)['strict_verified_improvements']==1
