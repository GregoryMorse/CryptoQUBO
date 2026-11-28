from copy import deepcopy
from pathlib import Path
import hashlib,json
import pytest
from scripts.certify_prime_zero_chart_floor import replay

D=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'


def test_real_cap45_exclusion_replays_exactly_and_handles_tuple_or_JSON_containers():
    path=D/'round831/profile53.json';profile=json.loads(path.read_text());digest=hashlib.sha256(path.read_bytes()).hexdigest()
    report=json.loads((D/'round837/floor53.json').read_text())
    result=replay(report,profile,digest)
    assert result['integer_maxQ_lower_bound']==46 and result['strict_integer_gap']==10386
    in_memory=deepcopy(report)
    for key in('weighted_coefficients','coefficient_shift'):
        in_memory['integer_certificate'][key]=tuple(in_memory['integer_certificate'][key])
    assert replay(in_memory,profile,digest)==result
    corrupt=deepcopy(report);corrupt['integer_certificate']['weighted_coefficients'][0]+=1
    with pytest.raises(ValueError,match='integer replay'):replay(corrupt,profile,digest)
    with pytest.raises(ValueError,match='different'):replay(report,profile,'0'*64)


def test_prime79_current_selected_chart_has_exact_integer_floor2107():
    profile_path=D/'round949/profile79.json';profile=json.loads(profile_path.read_text())
    proof=json.loads((D/'round953/floor79.json').read_text())
    checked=replay(proof,profile,hashlib.sha256(profile_path.read_bytes()).hexdigest())
    assert checked['integer_maxQ_lower_bound']==2107 and checked['strict_integer_gap']>0
    assert max(map(abs,profile['source_coefficients']))==2107
    corrupt=deepcopy(proof);corrupt['integer_certificate']['weighted_coefficients'][0]+=1
    with pytest.raises(ValueError):replay(corrupt,profile,hashlib.sha256(profile_path.read_bytes()).hexdigest())
