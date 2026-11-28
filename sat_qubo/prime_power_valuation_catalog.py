"""Native overlapping-port recipes for odd prime-power nonunit targets."""

import json
from pathlib import Path

from .dyadic_routed_valuation import compile_routed_valuation_leaf, prime_power_width, verify_routed_valuation
from .shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint

ODD_VALUATION_CATALOG = Path(__file__).with_name('data') / 'qubo_mod_n_eq_k_odd_valuation_recipes.json'
FORMAT = 'cryptoqubo.odd-prime-power-valuation-recipe-catalog.v1'
ODD_PRIMES = (3,5,7,11,13,17,19)


def target_class(modulus,target):
    if type(modulus) is not int or modulus<3 or type(target) is not int:
        raise ValueError('odd prime-power modulus and integer target required')
    prime=next((p for p in ODD_PRIMES if modulus%p==0),None)
    exponent=prime_power_width(modulus,prime)
    c=target%modulus
    if c==0 or c%prime:
        raise ValueError('nonzero nonunit target required')
    t=0
    while c%prime==0:c//=prime;t+=1
    return prime,exponent-t,t,c


def load_parent(shared,recipe):
    candidates=[row for row in (*shared['entries'],*shared.get('coefficient_frontier_variants',()))
                if row['modulus']==recipe['prime']**recipe['residual_width']
                and inverse_leaf_fingerprint(row)==recipe['parent_leaf_sha256']]
    if not candidates:
        raise ValueError('published unit parent certificate changed or is unavailable')
    return candidates[0]


def compile_odd_valuation_recipe(recipe,shared,*,target_unit=1,bounded_fanout=False):
    parent=load_parent(shared,recipe)
    leaf=compile_routed_valuation_leaf(parent,recipe['valuation'],prime=recipe['prime'],target_unit=target_unit,
                 route=recipe['affine_branch_route'],bounded_fanout=bounded_fanout,
                 preserve_maxq2=recipe['bounded_fanout_preserves_maxq2'] if bounded_fanout else recipe['preserve_maxq2'])
    if leaf['modulus']!=recipe['modulus'] or leaf['target']!=recipe['target']*target_unit%leaf['modulus']:
        raise ValueError('odd recipe target metadata does not match the compiled leaf')
    leaf['verification']=verify_routed_valuation(leaf)
    return leaf


def compile_catalog_odd_valuation_leaf(modulus,target,*,path=ODD_VALUATION_CATALOG,shared_path=SHARED_CATALOG,
                                       bounded_fanout=False):
    """Bind an actual odd prime-power target without duplicating unit multiples."""
    prime,q,t,c=target_class(modulus,target)
    data=json.loads(Path(path).read_bytes())
    if data['format']!=FORMAT:raise ValueError('incorrect odd valuation catalog format')
    entries=[r for r in data['entries'] if (r['modulus'],r['target'])==(modulus,prime**t)]
    if len(entries)!=1:raise ValueError('no unique odd valuation recipe for this target class')
    recipe=entries[0]
    if (recipe['prime'],recipe['residual_width'],recipe['valuation'])!=(prime,q,t):
        raise ValueError('odd recipe class metadata changed')
    return compile_odd_valuation_recipe(recipe,json.loads(Path(shared_path).read_bytes()),
                                        target_unit=c,bounded_fanout=bounded_fanout)
