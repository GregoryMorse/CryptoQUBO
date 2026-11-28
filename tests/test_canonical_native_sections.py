import copy
import pytest
from scripts.probe_canonical_native_sections import sections,run,replay
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_three_bit_451_digit_has_exactly_four_coherent_local_sections():
    # Residue weights4,5,1 mod8: labels0,1,2,4,5,6, with two duplicates.
    groups=[[0],[3,4],[7],[1],[2,5],[6]]
    choices=sections(groups);assert len(choices)==4
    branches={(3 if 3 in s['care']else 4,2 if 2 in s['care']else 5)for s in choices}
    assert branches=={(3,2),(3,5),(4,2),(4,5)}
    assert all(len(s['care'])==6 and all(len(set(s['care'])&set(g))==1 for g in groups)for s in choices)


def test_contextual_literal_sections_use_an_existing_coordinate_without_extra_bits():
    base=[[0],[3,4],[7],[1],[2,5],[6]]
    groups=base+[[w+8 for w in g]for g in base]
    choices=sections(groups,4,True)
    assert len(choices)>4 and any(s['policy'].startswith('axis')for s in choices)
    assert all(len(s['care'])==12 and all(len(set(s['care'])&set(g))==1 for g in groups)for s in choices)
    assert all(0<=w<16 for s in choices for w in s['care'])


def test_canonical_section_positive_control_and_source_binding(tmp_path,monkeypatch):
    import scripts.probe_canonical_native_sections as module
    monkeypatch.setattr(module,'ROOT',tmp_path)
    source=tmp_path/'source.json';atomic_json(source,dict(records=[dict(chart=compile_shared_inverse_leaf(13))]))
    result=run(source,tmp_path/'sections.json',maximum=1,seconds=2)
    assert replay(result)['integer_positive_sections_replayed']>=1
    changed=copy.deepcopy(result);changed['source']['sha256']='0'*64
    with pytest.raises(ValueError,match='source changed'):replay(changed)
    changed=copy.deepcopy(result);changed['records']=[]
    with pytest.raises(ValueError,match='omitted'):replay(changed)
