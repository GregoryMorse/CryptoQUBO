"""Deterministic complete unit sections, with no inherited energy requirement."""
from math import gcd
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def paired_words(parent,group_census,rule):
    """Literal complete complementary representatives, with no energy claim."""
    n,m=parent['variables'],parent['modulus'];mask=(1<<n)-1
    if not 1<=n<=20 or rule not in('paired_lex','paired_low_weight','paired_balanced','verified_zero_section'):
        raise ValueError('explicit finite paired arithmetic section rule required')
    if any((2*parent[s+'_offset']+sum(parent[s+'_weights']))%m for s in('left','right')):
        raise ValueError('paired arithmetic rule requires exact negation transport')
    groups=dict(zip(group_census['unit_labels'],group_census['groups']));words=[]
    if set(groups)!={a for a in range(m)if gcd(a,m)==1}:raise ValueError('complete original semantic groups required')
    source_zeros=set(parent.get('verification',{}).get('all_zero_words',()))
    for a in sorted(groups):
        b=(-a)%m
        if a>=b:continue
        options=[w for w in groups[a]if(w^mask)in groups[b]]
        if rule=='verified_zero_section':options=[w for w in options if w in source_zeros and(w^mask)in source_zeros]
        if not options:raise ValueError('source lacks a complete complementary arithmetic section')
        score={'paired_lex':lambda w:(w,),
               'paired_low_weight':lambda w:(w.bit_count(),w),
               'paired_balanced':lambda w:(abs(2*w.bit_count()-n),w),
               'verified_zero_section':lambda w:(w,)}[rule]
        w=min(options,key=score);words.extend((w,w^mask))
    if len(words)!=len(groups):raise ValueError('self-negative units need a separate source profile')
    # Literal arithmetic coverage is checked independently of the group list.
    pairs=set()
    for word in words:
        a,b=[(parent[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(parent[s+'_weights'])))%m for s in('left','right')]
        if a*b%m!=1:raise ValueError('section has an invalid arithmetic representative')
        pairs.add((a,b))
    if pairs!={(a,pow(a,-1,m))for a in groups}:raise ValueError('section lost a unit inverse')
    return sorted(words)


def paired_section(parent,group_census,rule):
    words=paired_words(parent,group_census,rule)
    material={k:parent[k]for k in('modulus','target','variables','auxiliary_bits','left_offset','right_offset','left_weights','right_weights')}
    material.update(mapped_source_zero_words=words,arithmetic_only_NOT_a_QUBO=True,
        source_verified_parent_fingerprint=inverse_leaf_fingerprint(parent),arithmetic_section_rule=rule,
        inherited_source_energy_zeros_required=rule=='verified_zero_section')
    return material
