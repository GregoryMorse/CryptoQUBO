from pathlib import Path
import copy,json
import pytest
from scripts.generate_multioutput_relation_cells import verify_catalog


def test_published_multioutput_cells_replay_without_solving_or_research_source_files():
    data=json.loads(Path('sat_qubo/data/qubo_multi_output_relation_cells.json').read_bytes())
    checked=verify_catalog(data)
    assert checked['technology_classes']==153 and checked['full_native_assignments_checked']==9792
    assert sum(e['maxQ']<=2 for e in data['entries'])==27
    assert sum(e['maxQ']==4 for e in data['entries'])==70


def test_technology_mutation_is_not_silently_accepted():
    data=json.loads(Path('sat_qubo/data/qubo_multi_output_relation_cells.json').read_bytes())
    bad=copy.deepcopy(data);bad['entries'][0]['coefficients'][-1]+=1
    with pytest.raises(ValueError):verify_catalog(bad)
