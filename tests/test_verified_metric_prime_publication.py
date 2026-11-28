from pathlib import Path
from copy import deepcopy
import json
import pytest
from scripts.publish_verified_metric_prime_gains import reviewed

BASE=Path(__file__).resolve().parents[1]
SOURCE='e3f91a15954a822b67433039405ebef998b2af69077172d4c95910db4717f0b6'


def test_real_metric_gain_is_freshly_cube_audited():
    data=json.loads((BASE/'research_results/compact_campaign_20261001/round1224/proof71.json').read_text())
    old=data['original_entry']
    key,entry,audit=reviewed(data,old,SOURCE)
    assert key==(71,1,False)and max(map(abs,entry[6]))==794 and audit['covered_semantics']==70
    bad=deepcopy(data);bad['legacy_entry'][6][-1]+=1
    with pytest.raises(ValueError):reviewed(bad,old,SOURCE)
    with pytest.raises(ValueError):reviewed(data,old,'0'*64)
