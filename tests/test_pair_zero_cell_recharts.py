from itertools import combinations
from scripts.rechart_pair_zero_cells import cancellation_hits,chart_columns,hit_descriptor,descriptor_record
from scripts.rechart_collective_release_states import rechart_cases


def test_vector_determinant_screen_matches_all_scalar_pivots_up_to_permutation():
    forms=((0,(1,-1,1,-1,0,0,0,1)),(0,(0,-1,0,0,1,1,-1,1)))
    words=[]
    for w in range(256):
        bits=[w>>i&1 for i in range(8)]
        if all(c+sum(a*b for a,b in zip(row,bits)) in (0,1) for c,row in forms):words.append(w)
    base=dict(width=8,modulus=8,left_weights=(2,4,6,3,2,4,7,6),right_weights=(0,)*8,
              left_offset=1,right_offset=1,selected=words)
    columns=chart_columns(base,forms);got=set()
    for pair,triple,pivots in cancellation_hits(base,forms):
        key,score,derivation=hit_descriptor(base,forms,columns,pair,triple,pivots)
        record=descriptor_record(base,key,score,derivation);got.add(record['id'])
        assert record['case']['width']<base['width']
    scalar,_=rechart_cases(base,forms)
    expected={r['id'] for r in scalar if any(set(d['retired_axes'])-set(d['pivots']) for d in r['derivations'])}
    assert got==expected and got
    # A retired NEW root coordinate without any retired nonpivot old axis
    # is merely a single-root rechart; that grammar was already exhausted.
    single={r['id'] for form in forms for r in rechart_cases(base,(form,))[0]}
    assert {r['id'] for r in scalar}-got<=single


def test_weighted_root_minor_screen_matches_all_unimodular_scalar_pivots():
    forms=((0,(2,1,1,-1,-1,-1)),(0,(1,0,1,0,-1,0)))
    words=[w for w in range(64) if all(c+sum(a*(w>>i&1) for i,a in enumerate(row)) in (0,1) for c,row in forms)]
    base=dict(width=6,modulus=16,left_weights=(14,4,10,12,6,12),right_weights=(0,)*6,
              left_offset=1,right_offset=1,selected=words)
    columns=chart_columns(base,forms)
    got={descriptor_record(base,*hit_descriptor(base,forms,columns,pair,triple,pivots))['id']
         for pair,triple,pivots in cancellation_hits(base,forms)}
    scalar,_=rechart_cases(base,forms)
    assert got=={r['id'] for r in scalar} and got
