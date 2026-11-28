from pathlib import Path
import json
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import qubo_energy
from scripts.generate_qubo_mod_cache import cache_entry_score


def test_published4096_counted_gain_and_complete_cached_unit_witnesses():
    entry=load_modular_cache()[4096,1,False]
    assert cache_entry_score(entry)<=(36,0,6,1,150,362,24)
    left,right=entry[2:4];n=len(left)+len(right);covered=set()
    for l,r,_ in entry[5]:
        bits=tuple(l>>i&1 for i in range(len(left)))+tuple(r>>i&1 for i in range(len(right)))
        x=sum(a*b for a,b in zip(left,bits[:len(left)]))%4096
        y=sum(a*b for a,b in zip(right,bits[len(left):]))%4096
        assert x*y%4096==1 and qubo_energy(entry[6],bits)==0
        covered.add((x,y))
    assert covered=={(a,pow(a,-1,4096)) for a in range(1,4096,2)}


def test_publication_preserved_unrelated_entries_and_strict_catalog():
    root=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round504'
    report=json.loads((root/'promotion.json').read_text())
    assert report['all_unrelated_entries_unchanged']
    before=load_modular_cache(root/'catalog_before_streamed4096/qubo_mod_n_eq_k.json')
    after=load_modular_cache()
    assert {k:v for k,v in before.items() if k!=(4096,1,False)}=={k:v for k,v in after.items() if k!=(4096,1,False)}
    assert report['strict_maxQ2_catalog_unchanged']
