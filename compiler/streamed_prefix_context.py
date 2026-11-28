"""One verified ordered count head, not a fabricated standalone parent leaf."""
import hashlib
import numpy as np
from compiler.streamed_count_context import (PROFILE,PREFIX_PROFILE,PAIR_PREFIX_PROFILE,_validate_problem,_validate_interpolation)
from compiler.integer_count_range import _prepare_affine
from compiler.current_care_technology import pack
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare(context,form):
    parent=context['problem'];_validate_problem(parent)
    A=parent['A'];n=A.shape[1]-1
    if (context.get('profile')!=PROFILE or not 1<=n<=47 or not np.array_equal(context['A'],A)
            or not np.array_equal(context['B'],A[:,1:]) or len(form)!=n+1
            or any(type(v) is not int for v in form) or sum(map(abs,form))>=2**20):
        raise ValueError('bounded verified parent and literal prefix count required')
    values=A@np.asarray(form,dtype=np.int64)
    if np.any((values<0)|(values>3)):raise ValueError('prefix outside0..3 on COMPLETE parent care')
    high=values//2
    if not context['affine'].reduce(pack(high))[0]:
        raise ValueError('prefix high bit is already physical-affine; no new coordinate needed')
    augmented=np.column_stack((A,high)).astype(np.int64)
    problem=_prepare_affine(augmented)
    problem.update(profile=PREFIX_PROFILE,source_fingerprint=context['source_fingerprint'],
        source_modulus=parent['source_modulus'],prefix_parent_problem=parent,prefix_form=tuple(form),
        sequential_prefix_is_NOT_standalone_catalog_leaf=True)
    _validate(problem)
    physical=[(1 << len(augmented))-1,*map(pack,augmented[:,1:].T)]
    affine=BinarySpan(tuple(physical))
    if len(affine.basis)!=n+2:raise ValueError('prefix did not add an independent affine coordinate')
    return dict(profile=PREFIX_PROFILE,A=augmented,B=augmented[:,1:],problem=problem,
        affine=affine,physical=physical,carry=context['carry'],labels=context['labels'],
        prefix_form=list(form),parent_physical_variables=n,source_fingerprint=context['source_fingerprint'],
        sequential_prefix_is_NOT_standalone_catalog_leaf=True,
        prefix_truth_sha256=hashlib.sha256(high.astype('u1').tobytes()).hexdigest())


def _validate(problem):
    _validate_interpolation(problem,PREFIX_PROFILE)
    parent=problem['prefix_parent_problem'];_validate_problem(parent)
    form=problem['prefix_form'];A=parent['A']
    if (problem.get('sequential_prefix_is_NOT_standalone_catalog_leaf') is not True
            or problem['source_fingerprint']!=parent['source_fingerprint']
            or problem['source_modulus']!=parent['source_modulus']
            or len(form)!=A.shape[1] or any(type(v) is not int for v in form)
            or sum(map(abs,form))>=2**20 or problem['A'].shape!=(len(A),A.shape[1]+1)):
        raise ValueError('prefix interpolation lost its original parent binding')
    values=A@np.asarray(form,dtype=np.int64)
    if (np.any((values<0)|(values>3)) or not np.array_equal(problem['A'][:,:-1],A)
            or not np.array_equal(problem['A'][:,-1],values//2)):
        raise ValueError('sequential prefix changed its COMPLETE original zero graph')


class PrefixCountRangeOracle(SymbolicCountRangeOracle):
    def __init__(self,problem):
        _validate(problem)
        self._initialize(problem,maximum_rows=16384,maximum_dyadic_denominator=16)


def prepare_pair(context,forms):
    """Two charged parent-defined states, not a recursive fake leaf."""
    parent=context['problem'];_validate_problem(parent)
    A=parent['A'];n=A.shape[1]-1
    if (context.get('profile')!=PROFILE or not 1<=n<=46 or len(forms)!=2
            or not np.array_equal(context['A'],A) or not np.array_equal(context['B'],A[:,1:])
            or any(len(f)!=n+1 or any(type(v) is not int for v in f) or sum(map(abs,f))>=2**20 for f in forms)):
        raise ValueError('bounded original parent and exactlyTWO literal prefix forms required')
    totals=A@np.asarray(forms,dtype=np.int64).T
    if np.any((totals<0)|(totals>3)):raise ValueError('two prefixes outside0..3 on COMPLETE original care')
    augmented=np.column_stack((A,totals//2)).astype(np.int64)
    physical=[(1 << len(A))-1,*map(pack,augmented[:,1:].T)]
    affine=BinarySpan(tuple(physical))
    if len(affine.basis)!=n+3:raise ValueError('two prefix states must addTWO independent affine coordinates')
    problem=_prepare_affine(augmented)
    problem.update(profile=PAIR_PREFIX_PROFILE,source_fingerprint=context['source_fingerprint'],
        source_modulus=parent['source_modulus'],prefix_parent_problem=parent,
        prefix_forms=tuple(tuple(f) for f in forms),sequential_prefix_is_NOT_standalone_catalog_leaf=True)
    _validate_pair(problem)
    return dict(profile=PAIR_PREFIX_PROFILE,A=augmented,B=augmented[:,1:],problem=problem,
        affine=affine,physical=physical,carry=context['carry'],labels=context['labels'],
        prefix_forms=[list(f) for f in forms],parent_physical_variables=n,
        source_fingerprint=context['source_fingerprint'],sequential_prefix_is_NOT_standalone_catalog_leaf=True)


def _validate_pair(problem):
    _validate_interpolation(problem,PAIR_PREFIX_PROFILE)
    parent=problem['prefix_parent_problem'];_validate_problem(parent)
    A=parent['A'];forms=problem['prefix_forms']
    if (problem.get('sequential_prefix_is_NOT_standalone_catalog_leaf') is not True
            or problem['source_fingerprint']!=parent['source_fingerprint']
            or problem['source_modulus']!=parent['source_modulus'] or len(forms)!=2
            or any(len(f)!=A.shape[1] or any(type(v) is not int for v in f)
                or sum(map(abs,f))>=2**20 for f in forms)
            or problem['A'].shape!=(len(A),A.shape[1]+2)):
        raise ValueError('two-prefix interpolation lost its original parent binding')
    totals=A@np.asarray(forms,dtype=np.int64).T
    if (np.any((totals<0)|(totals>3)) or not np.array_equal(problem['A'][:,:-2],A)
            or not np.array_equal(problem['A'][:,-2:],totals//2)):
        raise ValueError('two-prefix context changed its COMPLETE original zero graph')


class PairPrefixCountRangeOracle(SymbolicCountRangeOracle):
    def __init__(self,problem):
        _validate_pair(problem)
        self._initialize(problem,maximum_rows=16384,maximum_dyadic_denominator=16)
