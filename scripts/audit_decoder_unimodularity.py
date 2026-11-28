"""Exact decoder interpolation/rigidity at a fixed verified Boolean chart.

This reconstructs affine L weights from inverse labels and FIXED R decoder;
it does not construct the state functions or a quadratic separator. It also
does not forbid joint changes of L/R labels or a different zero chart.
"""
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import contracted_case
from scripts.polish_streaming_fixed_leaf import atomic_json


def bareiss_determinant(matrix):
    """Independent fraction-free integer determinant, including row pivots."""
    a=[list(row) for row in matrix];n=len(a)
    if not n or any(len(row)!=n or any(type(v) is not int for v in row) for row in a):
        raise ValueError('nonempty exact square integer matrix required')
    sign=1;previous=1
    for k in range(n-1):
        pivot=next((i for i in range(k,n) if a[i][k]),None)
        if pivot is None:return 0
        if pivot!=k:a[k],a[pivot]=a[pivot],a[k];sign=-sign
        value=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                numerator=a[i][j]*value-a[i][k]*a[k][j]
                if numerator % previous:
                    raise AssertionError('Bareiss exact division failed')
                a[i][j]=numerator//previous
            a[i][k]=0
        previous=value
    return sign*a[-1][-1]


def certificate(case):
    from sympy import Matrix
    n=case['width'];m=case['modulus'];pivots={};chosen=[]
    for word in case['selected']:
        value=word|(1 << n)
        while value:
            bit=value.bit_length()-1
            if bit in pivots:value^=pivots[bit]
            else:
                pivots[bit]=value;chosen.append(word);break
    if len(chosen)!=n+1:
        return dict(status='no_full_affine_rank_minor_found',rank_mod2=len(chosen))
    matrix=[[word >> i & 1 for i in range(n)]+[1] for word in chosen]
    determinant=bareiss_determinant(matrix)
    if abs(determinant)!=1:
        return dict(status='odd_minor_NOT_unimodular',minor_words=chosen,determinant=determinant)
    inverse=Matrix(matrix).inv()
    if any(value.q!=1 for value in inverse):raise AssertionError('unimodular inverse was not integral')
    inverse=[list(map(int,list(inverse.row(i)))) for i in range(n+1)]
    targets=[]
    for word in chosen:
        y=(case['right_offset']+sum(w*(word >> i & 1) for i,w in enumerate(case['right_weights']))) % m
        targets.append(pow(y,-1,m))
    reconstructed=[sum(a*b for a,b in zip(row,targets)) % m for row in inverse]
    result=dict(status='exact_unimodular_decoder_interpolation',modulus=m,core_variables=n,
                minor_words=chosen,minor_determinant=determinant,integer_inverse=inverse,
                inverse_labels=targets,reconstructed_left_weights=reconstructed[:-1],
                reconstructed_left_offset=reconstructed[-1],required_teacher_words=case['selected'],
                right_weights=case['right_weights'],right_offset=case['right_offset'],
                fixed_right_decoder_required=True,only_radix_weights_reconstructed=True,
                state_functions_generated=False,quadratic_separator_generated=False,
                full_linear_QUBO_compiler_proved=False,offset_ports_not_removed_from_disjoint_count=True,
                scope='Unique affine L decoder for this fixed R decoder and Boolean chart; '
                      'joint R changes, relabeling or new charts are NOT excluded.')
    result['independent_replay']=verify(result)
    if reconstructed!=list(case['left_weights'])+[case['left_offset']]:
        raise AssertionError('interpolated weights do not equal the source decoder')
    return result


def verify(record):
    n=record['core_variables'];m=record['modulus']
    if type(n) is not int or not 1<=n<=20 or type(m) is not int or not 2<=m<=1 << 20:
        raise ValueError('finite exact decoder dimensions required')
    words=record['required_teacher_words'];minor=record['minor_words']
    if (len(minor)!=n+1 or len(set(minor))!=n+1 or len(set(words))!=len(words) or
            any(type(w) is not int or not 0<=w<1 << n for w in words) or not set(minor)<=set(words)):
        raise ValueError('minor must consist of distinct required teacher rows')
    if (len(record['right_weights'])!=n or type(record['right_offset']) is not int or
            not 0<=record['right_offset']<m or
            any(type(w) is not int or not 0<=w<m for w in record['right_weights'])):
        raise ValueError('canonical fixed right decoder required')
    matrix=[[word >> i & 1 for i in range(n)]+[1] for word in record['minor_words']]
    determinant=bareiss_determinant(matrix)
    if abs(determinant)!=1 or determinant!=record['minor_determinant']:
        raise ValueError('exact unimodular determinant certificate failed')
    inverse=record['integer_inverse']
    if len(inverse)!=n+1 or any(len(row)!=n+1 or any(type(v) is not int for v in row) for row in inverse):
        raise ValueError('exact integer inverse required')
    if any(sum(matrix[i][k]*inverse[k][j] for k in range(n+1))!=int(i==j)
           for i in range(n+1) for j in range(n+1)):
        raise ValueError('stored integer inverse is not a right inverse')
    weights=list(record['reconstructed_left_weights'])+[record['reconstructed_left_offset']]
    if len(weights)!=n+1 or any(type(v) is not int or not 0<=v<m for v in weights):
        raise ValueError('canonical reconstructed decoder required')
    for word in record['required_teacher_words']:
        y=(record['right_offset']+sum(w*(word >> i & 1) for i,w in enumerate(record['right_weights']))) % m
        x=(weights[-1]+sum(w*(word >> i & 1) for i,w in enumerate(weights[:-1]))) % m
        if x*y % m!=1:raise ValueError('reconstructed decoder lost an inverse witness')
    targets=[]
    for word in record['minor_words']:
        y=(record['right_offset']+sum(w*(word >> i & 1) for i,w in enumerate(record['right_weights']))) % m
        targets.append(pow(y,-1,m))
    if targets!=record['inverse_labels'] or any(sum(a*b for a,b in zip(row,targets)) % m!=w
                                              for row,w in zip(inverse,weights)):
        raise ValueError('decoder is not the integer-interpolated inverse')
    return dict(determinant_verified_without_sympy=True,integer_inverse_verified=True,
                all_source_inverse_witnesses_verified=len(record['required_teacher_words']),
                uniqueness_for_fixed_right_and_chart_proved=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-report',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();saved=json.loads(a.source_report.read_text());case=contracted_case(source=saved['source'])
    result=certificate(case);atomic_json(a.output,result)
    print({k:result[k] for k in ('status','minor_determinant','core_variables')},flush=True)
