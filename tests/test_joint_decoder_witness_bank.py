"""Small exact controls for geometric SAT clause transport."""

import numpy as np

from compiler.joint_decoder_witness_bank import (geometry_effect,one_port_routes,parity_support,
    ranked_compact_seeds,search_bank,shifted_decoder,chart_parity_supports)
from compiler.quotient_witness_separator import parity_conflicts,word_labels


def decoder(offset=1):
    return dict(variables=3,modulus=3,target=1,left_offset=offset,right_offset=offset,
                left_weights=[1,0,0],right_weights=[0,1,1])


def test_half_cube_census_agrees_with_every_naive_shift():
    d=decoder();base=word_labels(d)
    for axis in (0,1,2):
        for branch in (0,1):
            rows,_=one_port_routes(d,axis,branch);got={tuple(r['branch_offset']):r for r in rows}
            fixed=((d['left_offset']+(1-branch)*d['left_weights'][axis])%3,
                   (d['right_offset']+(1-branch)*d['right_weights'][axis])%3)
            for a in range(3):
                for b in range(3):
                    if (a,b)==fixed:continue
                    off=fixed if branch else (a,b);s=1 if branch else -1
                    w=(s*(a-fixed[0])%3,s*(b-fixed[1])%3)
                    labels=word_labels(shifted_decoder(d,axis,dict(offset=off,weight=w)))
                    mask=(np.arange(8)>>axis&1)!=branch
                    assert np.array_equal(labels[mask],base[mask])
                    assert ((a,b) in got)==({1,2}<={int(x) for x in labels})
                    if (a,b) in got:assert got[a,b]['valid_words']==int((labels>=0).sum())


def test_portable_parity_only_blocks_geometries_with_invalid_positive_words():
    neg,pos=parity_support(3,(0,3,5,6))
    L=np.full((3,8),-1,dtype=np.int16)
    L[0,list(neg)]=L[1,list(neg)]=L[2,list(neg)]=(1,2,3,4)
    L[1,list(pos)]=7;L[2,neg[-1]]=1
    assert geometry_effect(L,neg,pos)==([0],[1])
    assert ranked_compact_seeds(L,[neg])==(neg,)


def test_joint_model_finds_real_integer_separator():
    d=decoder();d['right_weights']=[0,1,0]
    # Use one exact known control twice with distinct coordinate labels.
    b=dict(d,left_weights=[0,0,1],right_weights=[1,0,0])
    result=search_bank([d,b],seconds=6,per_chart=1,max_charts=20)
    assert result['status']=='integer_verified_separator' and len(result['zero_witnesses'])==2


def test_bank_closure_uses_exact_degree_two_proof_across_affine_options(monkeypatch):
    import compiler.joint_decoder_witness_bank as module
    d=dict(decoder(),modulus=5);neg,pos=parity_support(3,(0,3,5,6))
    label=np.full(8,-1,dtype=np.int16);label[list(neg)]=[1,2,3,4]
    monkeypatch.setattr(module,'word_labels',lambda _:label)
    result=module.search_bank([d,d],seconds=4,per_chart=.5,max_charts=12,parity_seeds=[neg])
    assert result['status']=='exact_bank_infeasible' and result['closed_decoders']==[0,1]
    assert result['cuts'][0]['excluded_decoders']==[0,1]
    assert result['stats']['cuts_on_multiple_decoders']==1


def test_deferred_unknowns_are_not_promoted_to_decoder_infeasibility(monkeypatch):
    import compiler.joint_decoder_witness_bank as module
    d=decoder();d['right_weights']=[0,1,0]
    monkeypatch.setattr(module,'separate_chart',lambda *args,**kwargs:dict(status='unknown_numerical_or_budget'))
    got=module.search_bank([d],seconds=3,per_chart=.3,max_charts=24,max_deferred_per_decoder=12)
    assert got['status']=='open_finite_bank_NO_CLAIM' and not got['closed_decoders']


def test_batched_trade_enumerator_matches_exact_general_proofs():
    rng=np.random.default_rng(543)
    for _ in range(25):
        chart=sorted(map(int,rng.choice(64,20,replace=False)))
        labels=np.full(64,-1,dtype=np.int16);labels[chart]=np.arange(len(chart))
        expected={(tuple(r['required_zero_points']),tuple(r['implied_zero_points']))
                  for r in parity_conflicts(chart,labels,6,limit=10000)}
        actual=list(chart_parity_supports(chart,labels,6,limit=10000))
        assert len(actual)==len(set(actual)) and set(actual)==expected
