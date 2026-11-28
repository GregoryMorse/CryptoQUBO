from copy import deepcopy
import json
from pathlib import Path
import pytest
from scripts.replay_frontier_dual_face import replay_data


def test_exact_full_support_obstruction_replays_and_tampering_is_rejected():
    source=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round419/two_hop4096.json'
    data=json.loads(source.read_text());result=replay_data(data)
    assert result['forced_single_coupling']['ports']==(8,18)
    assert result['forced_single_coupling']['minimum_coefficient']==4
    bad=deepcopy(data);bad['integer_certificate']['rhs']+=1
    with pytest.raises(AssertionError):replay_data(bad)
    bad=deepcopy(data);bad['integer_certificate']['inequality_word_weights'][0][1]=-1
    with pytest.raises(ValueError):replay_data(bad)


@pytest.mark.parametrize('name',['state8','state18'])
def test_every_split_digit_is_independently_replayed_without_unit_inverse_formula(name):
    source=Path(__file__).resolve().parents[1]/f'research_results/compact_campaign_20261001/round425/{name}_digits.json'
    result=replay_data(json.loads(source.read_text()))
    assert result['exact_digit_family_replay']['admissible_digits']==4094
    assert result['exact_digit_family_replay']['candidate_digits']==[]
    assert result['exact_digit_family_replay']['independent_direct_decoder_sums']
