from copy import deepcopy
from scripts.publish_composed_dyadic_frontier import inventory_only_change


def test_inventory_refresh_may_change_coverage_but_never_verified_encodings_or_other_metadata():
    old=dict(entries=[dict(modulus=2,coefficients=[1,2,3])],format='same',
        coverage_ledger=dict(production_prime_power_k1_relations=[2],covered_moduli=[2],missing_moduli=[],proof='retained'))
    new=deepcopy(old);new['coverage_ledger']['production_prime_power_k1_relations']+=[16384]
    new['coverage_ledger']['missing_moduli']=[16384]
    assert inventory_only_change(old,new)
    bad=deepcopy(new);bad['entries'][0]['coefficients'][0]=99
    assert not inventory_only_change(old,bad)
    bad=deepcopy(new);bad['coverage_ledger']['proof']='changed'
    assert not inventory_only_change(old,bad)
