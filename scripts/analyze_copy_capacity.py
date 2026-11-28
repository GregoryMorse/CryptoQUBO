"""Use exact moment trades to prune COPY-lift placement before QUBO solving.

Duplicating Boolean coordinate i duplicates its linear/quadratic moments;
pairing two copies of i uses the old linear moment because x_i^2=x_i.
Every resulting weighted-row inequality holds for ALL nonzero split digit
weights that contract to the same source. Capacity tests are necessary only.
"""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.split_counted_state_digit import split_state_case
from scripts.polish_streaming_fixed_leaf import atomic_json


def copy_moments(moment,width,left_width,axes):
    if len(moment)!=width*(width+1)//2+1 or any(type(i) is not int or not 0<=i<left_width for i in axes):
        raise ValueError('complete exact moment vector and counted left copy axes required')
    labels=(*range(left_width),*axes,*range(left_width,width))
    pairs=dict(zip(combinations(range(width),2),moment[width:-1]))
    return (*[moment[i] for i in labels],
        *(moment[a] if a==b else pairs[tuple(sorted((a,b)))] for a,b in combinations(labels,2)),moment[-1])


def scalar_vector(case,word):
    n=case['width'];bits=tuple(word>>i&1 for i in range(n));m=case['modulus']
    vector=(*bits,*(bits[i]*bits[j] for i in range(n) for j in range(i+1,n)),1)
    x=(case['left_offset']+sum(w*b for w,b in zip(case['left_weights'],bits)))%m
    y=(case['right_offset']+sum(w*b for w,b in zip(case['right_weights'],bits)))%m
    return vector,int(x*y%m!=1)


def normalize_trade(saved,label):
    base=offset_geometry(4096,saved['seed_source'],frontier=True);proof=saved['integer_certificate']
    if saved.get('state_axis') is None:
        def contract(word):return int(word)
    else:
        split=split_state_case(saved['state_axis'],saved['seed_source'],digit_weights=saved.get('digit_weights'))
        if tuple(split['seed'])!=tuple(saved['seed_core_coefficients']):raise ValueError('split proof source changed')
        mapping=split['state_split']['mapping']
        def contract(word):return sum(((word>>j)&1)<<i for i,j in enumerate(mapping))
    weighted=[0]*len(base['seed']);rhs=0;irows=[];zrows=[]
    for word,multiplier in proof['inequality_word_weights']:
        if type(multiplier) is not int or multiplier<0:raise ValueError('nonnegative exact inequality multiplier required')
        word=contract(word);F,b=scalar_vector(base,word);rhs+=multiplier*b;irows.append((word,multiplier))
        for i,v in enumerate(F):weighted[i]+=multiplier*v
    for word,multiplier in proof['zero_word_weights']:
        word=contract(word)
        if word not in base['selected'] or type(multiplier) is not int:raise ValueError('contracted equality not in source teacher')
        F,b=scalar_vector(base,word)
        if b:raise AssertionError('contracted source teacher is invalid')
        zrows.append((word,multiplier))
        for i,v in enumerate(F):weighted[i]+=multiplier*v
    if rhs<=0:raise ValueError('a positive weighted gap is required')
    return dict(label=label,format='cryptoqubo.source-teacher-weighted-moment-trade.v1',modulus=4096,
        seed_source=base['source'],seed_core_coefficients=base['seed'],teacher_zero_words=base['selected'],
        integer_certificate=dict(rhs=rhs,full_weighted_coefficients=tuple(weighted),
            full_weighted_coefficient_l1=sum(map(abs,weighted)),
            inequality_word_weights=irows,zero_word_weights=zrows),
        exact_scalar_projection_verified=True,scope='Fixed original teacher,invalid energy gap at least1')


def analyze():
    directory=ROOT/'research_results/compact_campaign_20261001'
    inputs=(('positive4',directory/'round419/two_hop4096.json'),
        ('negative4',directory/'round425/state8_digits.json'),
        ('aggregate6',directory/'round425/state18_digits.json'))
    trades=[normalize_trade(json.loads(p.read_text()),label) for label,p in inputs]
    base=offset_geometry(4096,trades[0]['seed_source'],frontier=True);n=base['width'];left=base['unpinned_case']['left_active']
    if any(tuple(t['seed_core_coefficients'])!=tuple(base['seed']) for t in trades):raise ValueError('trade library mixed source charts')
    census=[]
    for count in range(3):
        allowed=[];excluded=[]
        for axes in combinations_with_replacement(range(left),count):
            fixed={};bad=None;bounds=[]
            for trade in trades:
                c=trade['integer_certificate'];moment=copy_moments(c['full_weighted_coefficients'],n,left,axes)
                norm=sum(map(abs,moment));rhs=c['rhs'];bounds.append((trade['label'],rhs,norm))
                if rhs>2*norm:bad=trade['label'];break
                if norm and rhs==2*norm:
                    for i,v in enumerate(moment):
                        if not v:continue
                        needed=2 if v>0 else -2
                        if i in fixed and fixed[i]!=needed:bad='incompatible_exact_faces';break
                        fixed[i]=needed
            if bad:excluded.append(dict(axes=axes,certificate=bad))
            else:allowed.append(dict(axes=axes,necessary_fixed_coefficients=tuple(sorted(fixed.items())),trade_bounds=bounds))
        census.append(dict(extra_digits=count,possible_placements=len(allowed)+len(excluded),
            not_excluded_by_trade_library=allowed,exactly_excluded_placements=excluded))
    output=directory/'round426';output.mkdir(parents=True,exist_ok=True)
    value=dict(format='cryptoqubo.exact-copy-capacity-census.v1',modulus=4096,original_variables=36,
        coefficient_cap=2,source_trades=trades,census=census,all_split_digit_values_covered_by_each_exclusion=True,
        sufficiency_or_global_minimality_claimed=False,uniform_linear_recurrence_proved=False,
        public_catalog_mutated=False)
    atomic_json(output/'copy_capacity.json',value)
    print(dict(census=[dict(extra=r['extra_digits'],total=r['possible_placements'],
        not_excluded=[a['axes'] for a in r['not_excluded_by_trade_library']]) for r in census]),flush=True)
    return value


if __name__=='__main__':analyze()
