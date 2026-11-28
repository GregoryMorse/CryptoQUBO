"""Exact coordinate-complement transport for certified positive-atom leaves.

This is an invertible Boolean coordinate change, NOT energy minimization.
The polynomial, BOTH affine readouts, every atom and the complete zero chart
must be transported together. A bare complement never inherits a stale proof.
"""
import copy
import itertools
from compiler.affine_count_circuit import expression,literal
from compiler.certified_cell_program import FORMAT,restrict_atom,verify_leaf_program
from compiler.butterfly_rewriter import program_for
from compiler.zero_chart_dyadic_lift import energy
from sat_qubo.shared_inverse_leaf import complement_shared_leaf,residues


def transform_program(leaf,gauge):
    n=leaf['variables']
    if type(gauge)is not int or not 0<=gauge<1<<n:
        raise ValueError('bounded exact Boolean complement word required')
    program=program_for(leaf)
    aliases=[literal(expression(0,[(i,1)]),gauge>>i&1) for i in range(n)]
    point=complement_shared_leaf(leaf,gauge)
    point['certified_cell_program']=dict(format=FORMAT,variables=n,
        atoms=[restrict_atom(atom,aliases) for atom in program['atoms']])
    verify_leaf_program(point)
    points=[0,*[1<<i for i in range(n)],*[(1<<i)|(1<<j) for i,j in itertools.combinations(range(n),2)]]
    for word in points:
        if energy(point['coefficients'],n,word)!=energy(leaf['coefficients'],n,word^gauge):
            raise ValueError('independent quadratic-basis coordinate-gauge identity failed')
        new=residues(point,[(word>>i)&1 for i in range(n)])
        old=residues(leaf,[((word^gauge)>>i)&1 for i in range(n)])
        if new!=old:
            raise ValueError('coordinate gauge changed an affine residue readout')
    point['coordinate_gauge_basis_points_checked']=len(points)
    return point


def gauged_lift(leaf,gauge):
    if 'affine_port_lift' not in leaf:
        raise ValueError('a typed parent/cell source is required for this proof transport')
    point=transform_program(leaf,gauge)
    payload=copy.deepcopy(leaf['affine_port_lift'])
    if payload.get('post_transforms'):
        if len(payload['post_transforms'])>=24:raise ValueError('bounded ordered typed-transform count required')
        payload['post_transforms'].append(dict(kind='complement',word=gauge))
    else:payload['coordinate_complement']=payload.get('coordinate_complement',0)^gauge
    point['affine_port_lift']=payload
    point.pop('source_affine_port_lift_before_complement',None)
    point['selected_complement_gauge_word']=gauge if payload.get('post_transforms')else payload['coordinate_complement']
    point['coordinate_gauge_is_bijection_NOT_new_unit_arithmetic']=True
    return point


def transport_proof(proof,raw,point,gauge):
    n=point['variables'];result=copy.deepcopy(proof)
    result['all_zero_words']=sorted(w^gauge for w in proof['all_zero_words'])
    for word in result['all_zero_words']:
        if energy(point['coefficients'],n,word):
            raise ValueError('transported native zero has nonzero energy')
        new=residues(point,[(word>>i)&1 for i in range(n)])
        old=residues(raw,[((word^gauge)>>i)&1 for i in range(n)])
        if new!=old:
            raise ValueError('transported zero changed the arithmetic witness')
    if result.get('exact_gap_witness'):
        witness=result['exact_gap_witness']
        for key in ('zero_word','invalid_word'):
            witness[key]^=gauge
        if energy(point['coefficients'],n,witness['invalid_word'])!=witness['energy']:
            raise ValueError('transported exact gap witness changed energy')
    result.update(coordinate_complement=gauge,
        complete_zero_chart_transported_bijectively=True,
        independent_coordinate_gauge_basis_points=point['coordinate_gauge_basis_points_checked'])
    return result


def zero_word_gauge_choice(source,words):
    """Score a supplied zero list exactly; completeness is the caller's proof."""
    import numpy as np
    from sat_qubo.modular_cache import _zero_auxiliary_terms
    n=source['variables'];words=tuple(map(int,words))
    if (not 1<=n<=48 or not 1<=len(words)<=16384 or len(set(words))!=len(words)
            or any(not 0<=w<1<<n for w in words)or sum(map(abs,source['coefficients']))>=2**40):
        raise ValueError('bounded exact zero-word complement census required')
    words=np.asarray(words,dtype=np.uint64)
    constant,linear,pairs=_zero_auxiliary_terms(source['coefficients'],n)
    B=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    J=np.zeros((n,n),dtype=np.int64)
    for (i,j),v in pairs.items():J[i,j]=J[j,i]=v
    BJ=B@J;h=np.asarray(linear,dtype=np.int64)
    if np.any(constant+B@h+np.sum(BJ*B,axis=1)//2):
        raise ValueError('supplied complement census contains a nonzero word')
    L=(1-2*B)*(BJ+h);floor=max(map(abs,pairs.values()),default=0)
    score=min((max(floor,int(np.max(np.abs(row)))),int(np.count_nonzero(row)),
               int(np.sum(np.abs(row))),int(word))for word,row in zip(words,L))
    return score[-1],dict(gauge_word=score[-1],zero_word_gauges_examined=len(words),invariant_pair_coefficient_floor=floor,
        score=[score[0],score[1]+sum(bool(v)for v in pairs.values()),score[2]+sum(map(abs,pairs.values()))],
        maxQ_optimal_in_THIS_fixed_energy_complement_class=score[0]==floor,
        nnz_L1_optimality_only_among_examined_zero_word_gauges=True,global_encoding_optimality_proved=False)


def best_zero_word_gauge(source):
    """Exact finite lex polish; maxQ floor is invariant only in this class."""
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,metrics
    proof=verify_shared_leaf_certificate(source)
    gauge,report=zero_word_gauge_choice(source,proof['all_zero_words'])
    point=gauged_lift(source,gauge);point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point)
    if [point['metrics'][k]for k in('maxQ','nnz','L1')]!=report['score']:
        raise ValueError('independent exact gauge metric reconstruction failed')
    return point,report
