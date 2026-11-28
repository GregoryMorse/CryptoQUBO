"""One0..7count cell exposes TWO charged bits to later ordered cells."""
import numpy as np
from compiler.streamed_count_context import PROFILE,COUNTER_PREFIX_PROFILE,_validate_problem,_validate_interpolation
from compiler.integer_count_range import _prepare_affine
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare(context,form):
    parent=context['problem'];_validate_problem(parent);A=parent['A'];n=A.shape[1]-1
    if (context.get('profile')!=PROFILE or not 1<=n<=46 or not np.array_equal(context['A'],A)
            or not np.array_equal(context['B'],A[:,1:]) or len(form)!=n+1
            or any(type(v) is not int for v in form) or sum(map(abs,form))>=2**20):
        raise ValueError('bounded original parent and literal TWO-output counter required')
    S=A@np.asarray(form,dtype=np.int64)
    if np.any((S<0)|(S>7)):raise ValueError('counter prefix outside COMPLETE0..7 range')
    augmented=np.column_stack((A,(S >> 1)&1,(S >> 2)&1)).astype(np.int64)
    physical=[(1 << len(A))-1,*map(pack,augmented[:,1:].T)]
    affine=BinarySpan(tuple(physical))
    if len(affine.basis)!=n+3:
        raise ValueError('counter prefix needs TWO independent physical-affine bits in this profile')
    problem=_prepare_affine(augmented)
    problem.update(profile=COUNTER_PREFIX_PROFILE,source_fingerprint=context['source_fingerprint'],
        source_modulus=parent['source_modulus'],prefix_parent_problem=parent,counter_form=tuple(form),
        sequential_prefix_is_NOT_standalone_catalog_leaf=True)
    validate(problem)
    return dict(profile=COUNTER_PREFIX_PROFILE,A=augmented,B=augmented[:,1:],problem=problem,
        affine=affine,physical=physical,carry=context['carry'],labels=context['labels'],
        source_fingerprint=context['source_fingerprint'],counter_form=list(form),
        sequential_prefix_is_NOT_standalone_catalog_leaf=True)


def validate(problem):
    _validate_interpolation(problem,COUNTER_PREFIX_PROFILE)
    parent=problem['prefix_parent_problem'];_validate_problem(parent)
    A=parent['A'];form=problem['counter_form']
    if (problem.get('sequential_prefix_is_NOT_standalone_catalog_leaf') is not True
            or problem['source_fingerprint']!=parent['source_fingerprint']
            or problem['source_modulus']!=parent['source_modulus'] or len(form)!=A.shape[1]
            or any(type(v) is not int for v in form) or sum(map(abs,form))>=2**20
            or problem['A'].shape!=(len(A),A.shape[1]+2)):
        raise ValueError('two-output prefix lost its original parent/minor binding')
    S=A@np.asarray(form,dtype=np.int64)
    if (np.any((S<0)|(S>7)) or not np.array_equal(problem['A'][:,:-2],A)
            or not np.array_equal(problem['A'][:,-2],(S >> 1)&1)
            or not np.array_equal(problem['A'][:,-1],(S >> 2)&1)):
        raise ValueError('two-output prefix changed its COMPLETE original zero graph')


class CounterPrefixRangeOracle(SymbolicCountRangeOracle):
    def __init__(self,problem):
        validate(problem)
        self._initialize(problem,maximum_rows=16384,maximum_dyadic_denominator=16)


def normalize(context,augmented,form,point):
    """Normalize suffixes using the common two-head machinery, not fake0..3prefixes."""
    validate(augmented['problem'])
    if not np.array_equal(augmented['A'][:,:-2],context['A']) or list(form)!=augmented['counter_form']:
        raise ValueError('counter identity changed source context or form')
    A=augmented['A'];old=context['B'].shape[1];groups={}
    for raw in point['count_forms']:
        if len(raw)!=old+3 or any(type(v) is not int for v in raw) or sum(map(abs,raw))>=2**20:
            raise ValueError('bounded augmented suffix form required')
        S=A@np.asarray(raw,dtype=np.int64)
        if np.any((S<0)|(S>3)):raise ValueError('counter suffix outside COMPLETE0..3 range')
        code=augmented['affine'].reduce(pack(S//2))[0]
        if code:groups.setdefault(code,[]).append(list(raw))
    score=lambda f:(max(map(abs,f)),sum(map(abs,f)),tuple(f))
    fs=[min(v,key=score) for v in groups.values() if len(v)%2]
    truth=context['carry']
    for f in fs:truth^=pack((A@np.asarray(f,dtype=np.int64))//2)
    rem,code=augmented['affine'].reduce(truth)
    if rem or 2+len(fs)>8:raise ValueError('two-output prefix carry/state budget failed')
    phase=[code >> i&1 for i in range(old+3)]
    modes=['carry' if bit else 'orbit' for bit in phase[-2:]]+['carry']*len(fs)
    blocks=[dict(form=list(form),weights=[2,4]),
        *(dict(form=[*f,*([0]*j)],weights=[2]) for j,f in enumerate(fs))]
    return dict(kind='FULL_CARE_two_output_prefix_identity_NEEDS_sequential_QUBO_certificate',
        blocks=blocks,phase=phase[:old+1],head_modes=modes,charged_count_outputs=2+len(fs),
        prefix_reused_by_suffix=any(any(f[-2:]) for f in fs),
        full_integer_ranges_and_carry_replayed=True,explicit_physical_state_cost_includes_BOTH_prefix_bits=True)
