"""Solver-independent scalar replay of a coefficient-cap Farkas certificate."""


def replay(chart,care,cap,proof):
    n=chart['variables'];m=chart['modulus'];d=n*(n+1)//2+1
    if not 1<=n<=17 or type(cap)is not int or cap<0 or chart['target']!=1:
        raise ValueError('explicit small nonnegative integer coefficient cap required')
    care=set(care);identity=[0]*d;contradiction=0
    def row(word):
        if type(word)is not int or not 0<=word<1<<n:raise ValueError('literal original Boolean word required')
        bits=[word>>i&1 for i in range(n)]
        return [*bits,*[bits[i]*bits[j]for i in range(n)for j in range(i+1,n)],1]
    def valid(word):
        vals=[(chart[s+'_offset']+sum(a*(word>>i&1)for i,a in enumerate(chart[s+'_weights'])))%m
              for s in('left','right')]
        return vals[0]*vals[1]%m==1
    if len(proof['gap_terms'])>512:raise ValueError('bounded exact certificate support required')
    for term in proof['gap_terms']:
        weight=term['weight'];kind=term['kind']
        if type(weight)is not int or weight<=0:raise ValueError('strict positive inequality multiplier required')
        if kind=='native':
            feature=row(term['word']);bound=int(not valid(term['word']))
        elif kind in('coefficient_lower','coefficient_upper'):
            axis=term['axis']
            if type(axis)is not int or not 0<=axis<d:raise ValueError('literal coefficient axis required')
            feature=[0]*d;feature[axis]=1 if kind=='coefficient_lower'else -1;bound=-cap
        else:raise ValueError('unknown certificate inequality type')
        contradiction+=weight*bound
        for i,v in enumerate(feature):identity[i]+=weight*v
    zeros=proof['zero_rows'];weights=proof['zero_weights']
    if len(zeros)!=len(weights)or len(zeros)>512:raise ValueError('bounded literal zero equations required')
    for word,weight in zip(zeros,weights):
        if word not in care or not valid(word)or type(weight)is not int:raise ValueError('designated valid zero required')
        for i,v in enumerate(row(word)):identity[i]+=weight*v
    if any(identity)or contradiction<=0 or contradiction!=proof['strict_integer_contradiction']:
        raise ValueError('coefficient-cap identity or strict arithmetic contradiction failed')
    return dict(status='independent_scalar_coefficient_cap_conflict_replayed',cap=cap,
        strict_integer_contradiction=contradiction,scope='THISfixeddecodedzerosectionandrawcoefficientcapONLY')
