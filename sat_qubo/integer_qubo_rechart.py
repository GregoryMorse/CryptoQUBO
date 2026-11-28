"""Exact integer-affine coordinate pullbacks of certified nonnegative QUBOs.

No solver is used. This changes coordinates on a finite Boolean zero chart;
it neither extends the modulus nor proves an all-width multiplication family.
Semantic coverage is a separate obligation: discarded non-Boolean images may
be redundant representatives, but every required semantic group must survive.
All vectors use linears, lexicographic pairs, constant LAST.
"""
from __future__ import annotations

import itertools
import math

from .modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def _width(coefficients):
    if any(type(value) is not int for value in coefficients):
        raise ValueError('exact integer QUBO coefficients required')
    discriminant=1+8*(len(coefficients)-1);root=math.isqrt(discriminant)
    if root*root!=discriminant or (root-1)%2:
        raise ValueError('invalid quadratic coefficient count')
    return (root-1)//2


def _integer_coordinate_parts(coefficients,node,addends,offset=0):
    """Raw Q(t), domain polynomial t(t-1), and a safe analytic weight.

    The raw polynomial alone is NOT a nonnegativity certificate.
    """
    n=_width(coefficients);addends=tuple(addends)
    if type(node) is not int or not 0<=node<n or type(offset) is not int:
        raise ValueError('integer existing coordinate and offset required')
    if not addends or any(type(i) is not int or not 0<=i<n or i==node or
            type(sign) is not int or sign==0 for i,sign in addends):
        raise ValueError('nonzero integer addends on other existing coordinates required')
    if len({i for i,_ in addends})!=len(addends):
        raise ValueError('addend coordinates must be distinct')
    constant,old_linear,old_pairs=_zero_auxiliary_terms(coefficients,n)
    row=[value for pair,value in old_pairs.items() if node in pair]
    slope_min=old_linear[node]+sum(value for value in row if value<0)
    slope_max=old_linear[node]+sum(value for value in row if value>0)
    bound=max(abs(slope_min),abs(slope_max));weight=(bound+2)//2
    inverse=((node,1),*((i,-sign) for i,sign in addends));inverse_constant=-offset
    linear=[0]*n;pairs={}

    def expression(i):
        return (inverse_constant,inverse) if i==node else (0,((i,1),))

    def add_product(i,j,value):
        if i==j:linear[i]+=value
        else:
            key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+value

    for i,value in enumerate(old_linear):
        c,terms=expression(i);constant+=value*c
        for j,sign in terms:linear[j]+=value*sign
    for (i,j),value in old_pairs.items():
        ci,ei=expression(i);cj,ej=expression(j);constant+=value*ci*cj
        for k,sign in ei:linear[k]+=value*cj*sign
        for k,sign in ej:linear[k]+=value*ci*sign
        for a,sa in ei:
            for b,sb in ej:add_product(a,b,value*sa*sb)
    bare=tuple(_zero_auxiliary_vector(constant,linear,pairs))
    domain_constant=inverse_constant*inverse_constant-inverse_constant
    domain_linear=[0]*n;domain_pairs={}
    for i,sign in inverse:
        domain_linear[i]+=2*inverse_constant*sign+sign*sign-sign
    for (i,si),(j,sj) in itertools.combinations(inverse,2):
        domain_pairs[tuple(sorted((i,j)))]=2*si*sj
    domain=tuple(_zero_auxiliary_vector(domain_constant,domain_linear,domain_pairs))
    return bare,domain,dict(node=node,addends=addends,output_offset=offset,
        inverse_integer_offset=inverse_constant,slope_min=slope_min,slope_max=slope_max,
        slope_bound=bound,integer_domain_penalty_weight=weight,variables_added=0,
        coefficient_solver_used=False,requires_certified_nonnegative_source=True,
        semantic_coverage_requires_separate_check=True,uniform_width_recurrence_proved=False)


def integer_coordinate_pullback(coefficients,node,addends,offset=0,*,gauge_mask=None,optimize=False):
    """Compile z'=z+sum(s_i*x_i)+offset without adding a variable.

    REQUIRES a separately certified nonnegative source Q on its Boolean cube.
    The inverse old coordinate t=z'-sum(s_i*x_i)-offset is integer; other old
    coordinates remain Boolean. Its slope A is affine in those coordinates.
    Let B=max(|min A|,|max A|), K=ceil((B+1)/2). Outside{0,1},
    Q(t)>=-B*dist(t,{0,1}) and t(t-1)>=2*dist(t,{0,1}). Thus
    Q(t)+K*t(t-1)>=1 there. Inside{0,1}, the penalty vanishes.
    Zeros are EXACTLY the Boolean pullback of old zeros; no hidden new zeros.
    """
    bare,domain,proof=_integer_coordinate_parts(coefficients,node,addends,offset)
    weight=proof['integer_domain_penalty_weight']
    if gauge_mask is not None:
        bare=boolean_coordinate_gauge(bare,gauge_mask)
        domain=boolean_coordinate_gauge(domain,gauge_mask)
        proof['Boolean_gauge_mask']=tuple(gauge_mask)
    if optimize:
        result,chosen,line_proof=optimal_integer_domain_weight(bare,domain,weight)
        proof.update(analytic_domain_penalty_weight=weight,
                     integer_domain_penalty_weight=chosen,coefficient_line_proof=line_proof)
        return result,proof
    return tuple(a+weight*b for a,b in zip(bare,domain)),proof


def boolean_root_coordinate_pullback(coefficients,node,row,offset=0,*,optimize=True):
    """Construct Q in u=offset+row*z for an existing +/-1 pivot.

    Source nonnegativity is REQUIRED. This preserves exactly those source
    zeros where u is Boolean; source-zero coverage must be checked separately.
    Neither additional variables nor a coefficient solver are used. A negative
    pivot is handled by compiling v=1-u and then complementing that coordinate.
    The safe domain repair may increase coefficients and interactions.
    """
    n=_width(coefficients);row=tuple(row)
    if (len(row)!=n or type(node) is not int or not 0<=node<n
            or any(type(v) is not int for v in row) or row[node] not in (-1,1)
            or type(offset) is not int):
        raise ValueError('aligned integer affine form with a +/-1 pivot required')
    sign=row[node];constant=offset if sign==1 else 1-offset
    addends=tuple((i,sign*v) for i,v in enumerate(row) if i!=node and v)
    if not addends:raise ValueError('nontrivial root coordinate required')
    mask=tuple(int(i==node) for i in range(n)) if sign==-1 else None
    result,proof=integer_coordinate_pullback(coefficients,node,addends,constant,
        gauge_mask=mask,optimize=optimize)
    proof.update(original_root_offset=offset,original_root_row=row,
        negative_pivot_output_complemented=sign==-1)
    return result,proof


def unimodular_pair_pullback_parts(coefficients,pivots,forms):
    """Exact joint integer-affine substitution, before domain repair.

    Returns bare Q(t), both t_i(t_i-1) penalties, and a safe COMMON weight.
    Unlike sequential bare substitutions, this does not fold an intermediate
    t_j**2 to t_j before t_j becomes an integer. Source nonnegativity is a
    required independent premise. No states, solver, or modulus lift added.
    """
    n=_width(coefficients);pivots=tuple(pivots);forms=tuple((c,tuple(a)) for c,a in forms)
    if (len(pivots)!=2 or len(set(pivots))!=2 or any(type(i) is not int or not 0<=i<n for i in pivots)
            or len(forms)!=2 or any(type(c) is not int or len(a)!=n or any(type(v) is not int for v in a) for c,a in forms)):
        raise ValueError('two aligned exact integer coordinate forms required')
    i,j=pivots;(c,A),(d,B)=forms;det=A[i]*B[j]-A[j]*B[i]
    if abs(det)!=1:raise ValueError('integer-unimodular pivot pair required')
    inverse=((B[j]//det,-A[j]//det),(-B[i]//det,A[i]//det))
    expressions=[(0,tuple(int(k==axis) for k in range(n))) for axis in range(n)]
    for axis,(a,b) in zip(pivots,inverse):
        row=[-a*x-b*y for x,y in zip(A,B)];row[i]=a;row[j]=b
        expressions[axis]=(-a*c-b*d,tuple(row))
    constant,linear,pairs=_zero_auxiliary_terms(coefficients,n)
    bare_constant=constant;bare_linear=[0]*n;bare_pairs={}
    def product(left,right,value,out_linear,out_pairs):
        lc,la=left;rc,ra=right
        for k in range(n):out_linear[k]+=value*(lc*ra[k]+rc*la[k]+la[k]*ra[k])
        for k,l in itertools.combinations(range(n),2):
            q=value*(la[k]*ra[l]+la[l]*ra[k])
            if q:out_pairs[k,l]=out_pairs.get((k,l),0)+q
        return value*lc*rc
    for axis,value in enumerate(linear):
        offset,row=expressions[axis];bare_constant+=value*offset
        for k,a in enumerate(row):bare_linear[k]+=value*a
    for (a,b),value in pairs.items():
        if value:bare_constant+=product(expressions[a],expressions[b],value,bare_linear,bare_pairs)
    bare=tuple(_zero_auxiliary_vector(bare_constant,bare_linear,bare_pairs));domains=[];slopes=[];incidents=[]
    for axis in pivots:
        offset,row=expressions[axis];dl=[-a for a in row];dp={}
        dc=-offset+product(expressions[axis],expressions[axis],1,dl,dp)
        domains.append(tuple(_zero_auxiliary_vector(dc,dl,dp)))
        coupled=[value for key,value in pairs.items() if axis in key]
        low=linear[axis]+sum(v for v in coupled if v<0);high=linear[axis]+sum(v for v in coupled if v>0)
        slopes.append(max(abs(low),abs(high)))
        incidents.append(sum(abs(value) for key,value in pairs.items() if axis in key and all(k in pivots for k in key)))
    # Round each integer t to its nearest Boolean endpoint: t=b+delta.
    # Q(t)>=-sum(H_i*|delta_i|)-sum(G_i*delta_i**2)/2, while
    # t_i(t_i-1)=delta_i**2+|delta_i|. This conservative weight gives
    # strict positivity whenever either old coordinate is non-Boolean.
    weight=max(h+g+1 for h,g in zip(slopes,incidents))
    proof=dict(pivots=pivots,forward_forms=forms,inverse_old_forms=tuple(expressions[k] for k in pivots),
        determinant=det,source_slope_absolute_bounds=tuple(slopes),nonboolean_pair_incident_bounds=tuple(incidents),
        analytic_common_domain_weight=weight,requires_certified_nonnegative_source=True,variables_added=0,
        coefficient_solver_used=False,semantic_coverage_requires_separate_check=True,uniform_width_recurrence_proved=False)
    return bare,tuple(domains),proof


def _penalty_score(coefficients):
    return (max(map(abs,coefficients),default=0),sum(x!=0 for x in coefficients),sum(map(abs,coefficients)))


def optimal_integer_domain_weight(bare,domain,minimum):
    """Exact max|Q|/nnz/L1 optimum along Q(t)+K*t(t-1), integer K>=minimum.

    This is ONE coefficient line, not global QUBO coefficient optimality.
    Norm feasibility is an intersection of integer intervals, so bisection
    gives its exact least norm. Zero crossings and endpoints suffice for the
    nnz/L1 tiebreaks; no integer solver or long scan of K is needed.
    """
    if (len(bare)!=len(domain) or type(minimum) is not int or minimum<0
        or any(type(x) is not int for x in (*bare,*domain)) or not any(domain)):
        raise ValueError('matching exact integer coefficient vectors and nonnegative minimum required')

    def interval(cap):
        low=minimum;high=None
        for a,b in zip(bare,domain):
            if not b:
                if abs(a)>cap:return None
                continue
            if b<0:a,b=-a,-b
            low=max(low,-((cap+a)//b))
            limit=(cap-a)//b
            high=limit if high is None else min(high,limit)
            if high<low:return None
        return low,high

    incumbent=tuple(a+minimum*b for a,b in zip(bare,domain))
    lower=0;upper=_penalty_score(incumbent)[0]
    while lower<upper:
        middle=(lower+upper)//2
        if interval(middle) is None:lower=middle+1
        else:upper=middle
    low,high=interval(lower);candidates={low,high}
    for a,b in zip(bare,domain):
        if b:
            floor=(-a)//b
            candidates.update(max(low,min(high,k)) for k in (floor,floor+1))
    weight=min(candidates,key=lambda k:(_penalty_score(tuple(a+k*b for a,b in zip(bare,domain))),k))
    result=tuple(a+weight*b for a,b in zip(bare,domain))
    return result,weight,dict(minimum_feasible_weight=minimum,
        exact_optimal_norm=lower,optimal_norm_weight_interval=(low,high),
        coefficient_line_lex_optimal=True,globally_coefficient_optimal=False)


def _integer_cube_energies(coefficients,bits):
    import numpy as np
    n=bits.shape[1];energy=np.full(len(bits),coefficients[-1],dtype=np.int64)
    for i,value in enumerate(coefficients[:n]):
        if value:energy+=value*bits[:,i]
    k=n
    for i in range(n):
        for j in range(i+1,n):
            value=coefficients[k];k+=1
            if value:energy+=value*bits[:,i]*bits[:,j]
    return energy


def exact_integer_coordinate_pullback(coefficients,node,addends,offset=0,*,maximum_width=20,chunk=4096,gauge_mask=None):
    """Finite exact penalty tightening, then solver-free one-line coefficient polish.

    Stream the complete new Boolean cube. With D=t(t-1)>0 outside the old
    integer domain, K >= ceil((1-Q(t))/D) is necessary and sufficient for
    strictly positive outside energies. Inside energies are separately checked.
    Taking the maximum proves the least NONNEGATIVE integer domain weight.
    The chosen K may be larger to optimize max|Q|, nnz, then L1 exactly.

    No semantic completeness is inferred, no modulus is extended, and this
    enumeration is deliberately capped; it is not a scalable all-width proof.
    """
    import numpy as np
    n=_width(coefficients)
    if maximum_width not in (12,20) or n>maximum_width or not 1<=chunk<=16384:
        raise ValueError('finite width/chunk budget required')
    bare,domain,proof=_integer_coordinate_parts(coefficients,node,addends,offset)
    if max(map(abs,(*bare,*domain)),default=0)>10**9:
        raise ValueError('compiled integer energy vector exceeds safe evaluation bound')
    minimum=0;critical=None;inside_min=None;outside_count=0
    for start in range(0,1<<n,chunk):
        words=np.arange(start,min(start+chunk,1<<n),dtype=np.uint64)
        bits=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        energy=_integer_cube_energies(bare,bits);d=_integer_cube_energies(domain,bits)
        if np.any(d<0):raise AssertionError('integer domain polynomial must be nonnegative')
        inside=energy[d==0]
        if len(inside):
            local=int(inside.min());inside_min=local if inside_min is None else min(inside_min,local)
            if local<0:raise ValueError('source pullback has negative energy inside the Boolean integer domain')
        outside=np.flatnonzero(d>0);outside_count+=len(outside)
        if len(outside):
            requirements=(d[outside]-energy[outside])//d[outside]
            index=int(np.argmax(requirements));needed=int(requirements[index])
            if needed>minimum:
                minimum=needed;at=int(outside[index])
                critical=dict(word=int(words[at]),bare_energy=int(energy[at]),domain_value=int(d[at]))
    if minimum>proof['integer_domain_penalty_weight']:
        raise AssertionError('certified source violates the analytic safe-weight bound')
    if gauge_mask is not None:
        bare=boolean_coordinate_gauge(bare,gauge_mask)
        domain=boolean_coordinate_gauge(domain,gauge_mask)
        proof['Boolean_gauge_mask']=tuple(gauge_mask)
        proof['critical_witness_coordinates']='before Boolean gauge'
    result,chosen,line_proof=optimal_integer_domain_weight(bare,domain,minimum)
    if max(map(abs,result),default=0)>10**9:
        raise ValueError('optimal integer energy vector exceeds safe evaluation bound')
    proof.update(analytic_domain_penalty_weight=proof['integer_domain_penalty_weight'],
        integer_domain_penalty_weight=chosen,minimum_domain_penalty_weight=minimum,
        critical_weight_witness=critical,exact_cube_assignments=1<<n,
        exact_outside_assignments=outside_count,minimum_inside_energy=inside_min,
        outside_energy_margin_lower_bound=1,new_cube_nonnegativity_proved=True,
        penalty_method='complete integer cube plus exact one-dimensional lex optimization',
        coefficient_line_proof=line_proof)
    return result,proof


def boolean_coordinate_gauge(coefficients,mask):
    """Exact x=mask+(1-2*mask)*x' substitution, with no semantic assumptions."""
    n=_width(coefficients);mask=tuple(mask)
    if len(mask)!=n or any(value not in (0,1) for value in mask):
        raise ValueError('one Boolean complement bit per coordinate required')
    constant,linear,pairs=_zero_auxiliary_terms(coefficients,n)
    constant+=sum(value*bit for value,bit in zip(linear,mask));changed=dict(pairs)
    for (i,j),value in pairs.items():
        linear[i]+=value*mask[j];linear[j]+=value*mask[i]
        constant+=value*mask[i]*mask[j]
        changed[i,j]=value*(1-2*mask[i])*(1-2*mask[j])
    return tuple(_zero_auxiliary_vector(constant,
        [value*(1-2*bit) for value,bit in zip(linear,mask)],changed))


def permute_qubo_coordinates(coefficients,new_to_old):
    n=_width(coefficients);order=tuple(new_to_old)
    if sorted(order)!=list(range(n)):
        raise ValueError('coordinate permutation required')
    constant,linear,pairs=_zero_auxiliary_terms(coefficients,n)
    changed={(i,j):pairs[tuple(sorted((order[i],order[j])))] for i,j in itertools.combinations(range(n),2)}
    return tuple(_zero_auxiliary_vector(constant,[linear[i] for i in order],changed))
