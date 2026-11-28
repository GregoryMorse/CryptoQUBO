"""Exact Farkas replay for a coefficient cap on a fixed native zero chart."""
from itertools import combinations
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,verify_shared_leaf


def feature_row(width,word):
    bits = [word >> i & 1 for i in range(width)]
    return [*bits,*[bits[i]*bits[j] for i,j in combinations(range(width),2)],1]


def verify(source,certificate):
    n = source['variables']
    cap = certificate['excluded_maxQ_cap']
    rows = certificate['rows']
    d = 1+n*(n+1)//2
    if (type(n) is not int or not 1 <= n <= 14 or type(cap) is not int or not 0 <= cap <= 10000
            or certificate['source_fingerprint'] != inverse_leaf_fingerprint(source)
            or not 1 <= len(rows) <= d+1):
        raise ValueError('bounded source-bound coefficient-cap dual required')
    audit = verify_shared_leaf(source)
    zeros = set(audit['all_zero_words'])
    total = [0]*d
    rhs = 0
    for row in rows:
        kind,index,weight = row['kind'],row['index'],row['weight']
        if type(index) is not int or type(weight) is not int or not weight or abs(weight) >= 2**160:
            raise ValueError('literal bounded nonzero dual weight required')
        if kind in ('cube','zero'):
            if not 0 <= index < 1 << n or kind == 'zero' and index not in zeros:
                raise ValueError('dual row is not an original cube/required zero constraint')
            values = feature_row(n,index)
            x,y = [(source[s+'_offset']+sum(w*(index >> i & 1) for i,w in enumerate(source[s+'_weights'])))%source['modulus']
                   for s in ('left','right')]
            value = int(x*y%source['modulus'] != 1) if kind == 'cube' else 0
        elif kind in ('lower','upper'):
            if not 0 <= index < d:
                raise ValueError('coefficient bound index changed')
            values = [0]*d
            values[index] = 1 if kind == 'lower' else -1
            value = -cap
        else:
            raise ValueError('unknown exact dual row kind')
        if kind != 'zero' and weight < 0:
            raise ValueError('inequality dual weights must be nonnegative')
        total = [a+weight*b for a,b in zip(total,values)]
        rhs += weight*value
    if any(total) or rhs <= 0:
        raise ValueError('exact coefficient-cap dual does not cancel to 0 >= positive')
    return dict(status='exact_fixed_zero_chart_maxQ_lower_bound_verified',excluded_real_coefficient_cap=cap,
        integer_maxQ_lower_bound=cap+1,dual_rows=len(rows),exact_positive_contradiction=rhs,
        unit_invalid_energy_gap_required=1,
        coefficient_constant_INCLUDED=True,independent_integer_row_cancellation_verified=True,
        scope='THISfixeddecoderandpreservedsourcezerochartONLY;notallradices,ANYalternativezerochoices,orallvariable-countencodings.')
