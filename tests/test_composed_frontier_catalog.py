from pathlib import Path
import hashlib,json
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.factoring_qubo import _compact_modular_auxiliary_count


def test_two_new_catalog_points_match_exact_proved_formulas_and_all_raw_zeroes():
    base=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    # This regression binds the original publication,not an evolving active
    # catalog that can legitimately replace a formula with a strict gain.
    entries=load_modular_cache(base/'round859/catalog_after_composed_frontier.json');promotion=json.loads((base/'round859/promotion.json').read_text())
    for row in promotion['changes']:
        path=Path(__file__).resolve().parents[1]/row['proof'];proof=json.loads(path.read_text());leaf=proof['disjoint_leaf']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==row['proof_sha256']
        m=row['modulus'];entry=entries[m,1,False];left=entry[0]
        assert list(entry[2])==leaf['left_basis']and list(entry[3])==leaf['right_basis']
        assert entry[6]==leaf['coefficients']and not entry[7]and entry[0]+entry[1]==row['variables']
        assert {(a+(b<<left))for a,b,c in entry[5]if c==0}==set(leaf['verification']['all_zero_words'])
        assert len(entry[5])==m//2


def test_current_frontier_catalog_matches_the_reviewed_strict_improvement():
    base=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    record=json.loads((base/'round952/promotion.json').read_text())['changes'][0]
    leaf=json.loads((base/'round948/proof32768.json').read_text())['disjoint_leaf'];entry=load_modular_cache()[32768,1,False]
    assert entry[6]==leaf['coefficients'] and list(entry[2])==leaf['left_basis'] and list(entry[3])==leaf['right_basis']
    assert record['new_score']<record['old_score'] and sum(map(abs,entry[6]))==1983
    assert entry[0]+entry[1]==57 and max(map(abs,entry[6]))==22 and not entry[7]
    assert {a+(b<<entry[0]) for a,b,c in entry[5] if c==0}==set(leaf['verification']['all_zero_words'])


def test_new_unit_leaves_do_not_claim_unavailable_even_gcd_classes():
    for modulus in(16384,32768):
        assert _compact_modular_auxiliary_count(modulus,1)==0
        assert _compact_modular_auxiliary_count(modulus,3)==0
        assert _compact_modular_auxiliary_count(modulus,2)is None
