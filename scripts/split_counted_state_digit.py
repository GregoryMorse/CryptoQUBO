"""Expose one redundant L digit at an exact-dual-identified state port.

w*x becomes (w-2)*x+2*z, with the nonnegative COPY penalty(x-z)^2.
When COPY holds the decoder is unchanged; otherwise the energy has gap1.
Thus any verified seed remains valid by integer composition, with exactly
one extra COUNTED radix digit, not a hidden auxiliary. Resynthesized points
must still pass the full new cube. This does not guarantee a Q2 separator.
"""
from itertools import combinations
import numpy as np
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_routed_copy_inverse_leaf import rows
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.certify_supported_offset_obstruction import integer_obstruction
from scripts.analyze_frontier_dual_faces import face_implications


def split_state_case(axis,source=None,*,digit_weights=None):
    base=offset_geometry(4096,source,frontier=True);old=base['unpinned_case'];n=base['width'];na=old['left_active']
    axes=(axis,) if type(axis) is int else tuple(axis)
    if not 1<=len(axes)<=2 or any(type(i) is not int or not 0<=i<na or not base['left_weights'][i] or base['right_weights'][i] for i in axes):
        raise ValueError('one honest L-only state digit required')
    digits=(2,)*len(axes) if digit_weights is None else tuple(digit_weights)
    if len(digits)!=len(axes) or any(type(d) is not int or not 0<d<4096 for d in digits):raise ValueError('one nonzero canonical weight per added radix digit required')
    if any((base['left_weights'][i]-sum(d for a,d in zip(axes,digits) if a==i))%4096==0 for i in axes):raise ValueError('split would turn an old state into an auxiliary')
    count=len(axes);mapping=tuple(i if i<na else i+count for i in range(n));clones=tuple(range(na,na+count));width=n+count
    def insert(weights,value):return (*weights[:na],*((value,)*count),*weights[na:])
    lw=list((*base['left_weights'][:na],*digits,*base['left_weights'][na:]))
    for i in set(axes):lw[i]=(lw[i]-sum(d for a,d in zip(axes,digits) if a==i))%4096
    rw=insert(base['right_weights'],0)
    expanded=restrict_coefficients(base['seed'],tuple((i,0,1) for i in mapping),width)
    c,linear,pairs=_zero_auxiliary_terms(expanded,width);linear=list(linear);pairs=dict(pairs)
    cells=[]
    for i in sorted(set(axes)):
        ports=(i,*(clone for a,clone in zip(axes,clones) if a==i));cells.append(ports)
        for port in ports:linear[port]+=1
        if len(ports)==2:
            pair=tuple(sorted(ports));pairs[pair]=pairs.get(pair,0)-2
        else:
            for pair in combinations(sorted(ports),2):pairs[pair]=pairs.get(pair,0)-1
    seed=tuple(_zero_auxiliary_vector(c,linear,pairs))
    selected=tuple(sorted(sum(((w>>i)&1)<<j for i,j in enumerate(mapping))+sum(((w>>a)&1)<<clone for a,clone in zip(axes,clones)) for w in base['selected']))
    core=dict(old);core.update(width=old['width']+count,left_active=na+count,
        left_weights=tuple(lw[:old['width']+count]),right_weights=tuple(rw[:old['width']+count]))
    case=dict(base,width=width,left_weights=tuple(lw),right_weights=tuple(rw),seed=seed,
        selected=selected,original_core_variables=old['width']+count,offset_one_ports=(n-2+count,n-1+count),unpinned_case=core,
        extra_coordinates='state-copy',state_split=dict(axes=axes,clones=clones,digit_weights=digits,old_width=n,mapping=mapping,copy_cells=cells),
        original_offset_case=base,seed_proof='exact old polynomial pullback plus nonnegative two/three-port COPY cells',
        emitted_hidden_auxiliary_bits=0)
    # Coefficientwise COPY contraction, not a sample-based assertion.
    inverse=[None]*width
    for i,j in enumerate(mapping):inverse[j]=(i,0,1)
    for a,clone in zip(axes,clones):inverse[clone]=(a,0,1)
    if count==1:case['state_split'].update(axis=axes[0],clone=clones[0])
    if restrict_coefficients(seed,tuple(inverse),n)!=tuple(base['seed']):raise AssertionError('COPY-equal polynomial changed')
    _,F,b=rows(case,selected)
    if np.any(b) or np.any(F.astype(np.int64)@np.asarray(seed)):raise AssertionError('split lost source unit witnesses')
    return case


def lifted_Q2_face(case,old_proof):
    """Lift a verified weighted-row trade onto the COPY-equal hyperplane."""
    proof=old_proof['integer_certificate'];mapping=case['state_split']['mapping']
    axes=case['state_split']['axes'];clones=case['state_split']['clones'];old=case['original_offset_case']
    if tuple(old_proof['seed_core_coefficients'])!=tuple(old['seed']):raise ValueError('same source dual required')
    def lift(word):
        return sum(((word>>i)&1)<<j for i,j in enumerate(mapping))+sum(((word>>a)&1)<<clone for a,clone in zip(axes,clones))
    iw=tuple(lift(int(w)) for w,v in proof['inequality_word_weights']);lam=tuple(int(v) for w,v in proof['inequality_word_weights'])
    zw=tuple(lift(int(w)) for w,v in proof['zero_word_weights']);mu=tuple(int(v) for w,v in proof['zero_word_weights'])
    if not set(zw)<=set(case['selected']):raise ValueError('lifted equality outside teacher')
    _,F,b=rows(case,iw);_,Z,zb=rows(case,zw)
    if np.any(zb):raise AssertionError('lifted teacher is arithmetically false')
    exact=integer_obstruction(F,b,Z,lam,mu,cap=2)
    result=face_implications(exact['rhs'],exact['weighted_coefficients'],tuple(range(len(case['seed']))),2)
    return dict(rhs=exact['rhs'],weighted_coefficient_l1=exact['weighted_coefficient_l1'],
        weighted_coefficients=exact['weighted_coefficients'],**result,
        inequality_word_weights=tuple(zip(iw,lam)),zero_word_weights=tuple(zip(zw,mu)),
        inequality_words=tuple(w for w,v in zip(iw,lam) if v>0),
        tight_words=tuple(w for w,v in zip(iw,lam) if v>0) if result['exact_saturated_face'] else (),coefficient_cap=2,
        exact_integer_identity_verified=True,scope='Fixed COPY-lifted source teacher only')


def merged_Q2_faces(case,library):
    components=[lifted_Q2_face(case,trade) for trade in library['source_trades']]
    fixed={};tight=set();inequalities=set()
    for face in components:
        if face['strict_integer_obstruction']:raise ValueError('an exact source trade excludes this COPY placement atcap2')
        inequalities.update(face['inequality_words']);tight.update(face['tight_words'])
        for i,v in face['fixed_coefficients']:
            if i in fixed and fixed[i]!=v:raise ValueError('incompatible exact saturated faces exclude this COPY placement')
            fixed[i]=v
    return dict(components=components,fixed_coefficients=tuple(sorted(fixed.items())),
        tight_words=tuple(sorted(tight)),inequality_words=tuple(sorted(inequalities)),coefficient_cap=2,
        exact_integer_identities_verified=True,source_trade_count=len(components),
        scope='Necessary conditions for the fixed COPY-lifted source teacher,not a feasibility certificate')
