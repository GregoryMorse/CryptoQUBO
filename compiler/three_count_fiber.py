"""Replace three equal joint decoder columns by two exact count bits.

Minimize the old energy inside each population-count fiber. Boundary
Möbius coefficients decide whether any four-code count labeling preserves
quadratic energy. Addresses feasibility before selecting coefficient size.
"""
from itertools import permutations

import numpy as np

from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def exact_count_fiber(leaf,group,*,boundary_limit=14):
    n=leaf['variables'];m=leaf['modulus'];group=tuple(sorted(group));removed=set(group)
    if (len(group)!=3 or len(removed)!=3 or not 0<=group[0]<group[-1]<n<=64
            or not 1<=boundary_limit<=15 or sum(map(abs,leaf['coefficients']))>=1<<45):
        raise ValueError('bounded triple count kernel required')
    v=tuple(leaf[s+'_weights'][group[0]] for s in ('left','right'))
    if v==(0,0) or any(tuple(leaf[s+'_weights'][i] for s in ('left','right'))!=v for i in group):
        raise ValueError('three equal nonzero joint decoder columns required')
    C,L,P=_zero_auxiliary_terms(leaf['coefficients'],n)
    inner={i:k for k,i in enumerate(group)}
    keep=[i for i in range(n) if i not in removed];outer={i:k for k,i in enumerate(keep)}
    P0={(outer[i],outer[j]):int(z) for (i,j),z in P.items() if z and i not in removed and j not in removed}
    boundary=sorted({b if a in removed else a for (a,b),z in P.items() if z and ((a in removed)^(b in removed))})
    report=dict(group=list(group),boundary=boundary,candidates=[]);k=len(boundary)
    if k>boundary_limit:return dict(report,status='boundary_budget')
    places={i:j for j,i in enumerate(boundary)};w=np.arange(1<<k,dtype=np.int64)
    B=(w[:,None]>>np.arange(k))&1;S=(np.arange(8,dtype=np.int64)[:,None]>>np.arange(3))&1
    constant=S@np.array([L[i] for i in group],dtype=np.int64)
    mat=np.zeros((3,k),dtype=np.int64)
    for (i,j),z in P.items():
        if not z:continue
        if i in removed and j in removed:constant+=z*S[:,inner[i]]*S[:,inner[j]]
        elif i in removed:mat[inner[i],places[j]]=z
        elif j in removed:mat[inner[j],places[i]]=z
    E=(S@mat@B.T)+constant[:,None]
    transform=np.stack([E[S.sum(axis=1)==count].min(axis=0) for count in range(4)])
    # Do not confound cubic boundary terms with the choice of count code.
    for bit in range(k):
        high=(w>>bit)&1==1;transform[:,high]-=transform[:,w[high]^(1<<bit)]
    for mask in range(1,1<<k):
        degree=mask.bit_count();values=transform[:,mask]
        if (degree>2 and np.any(values)) or (degree==2 and np.any(values!=values[0])):
            return dict(report,status='boundary_mobius_obstruction',first_mask=mask,
                        first_obstruction=values.tolist())
    u=len(keep)
    for by_code in permutations(range(4)):
        a,b,c,d=by_code
        if any((a+d-b-c)*w%m for w in v):continue
        ordered=transform[list(by_code)]
        if any(ordered[0,1<<j]+ordered[3,1<<j]!=ordered[1,1<<j]+ordered[2,1<<j] for j in range(k)):
            continue
        coeff=ordered[:,0];new_C=int(C+coeff[0]);new_L=[int(L[i]) for i in keep]+[int(coeff[1]-coeff[0]),int(coeff[2]-coeff[0])]
        new_P=dict(P0);new_P[u,u+1]=int(coeff[3]-coeff[2]-coeff[1]+coeff[0])
        for j,i in enumerate(boundary):
            col=ordered[:,1<<j];idx=outer[i];new_L[idx]+=int(col[0]);new_P[idx,u]=int(col[1]-col[0]);new_P[idx,u+1]=int(col[2]-col[0])
        for j,i in enumerate(boundary):
            for t in range(j+1,k):
                ij=outer[i],outer[boundary[t]];new_P[ij]=new_P.get(ij,0)+int(ordered[0,(1<<j)|(1<<t)])
        q=list(map(int,_zero_auxiliary_vector(new_C,new_L,new_P)))
        child=dict(modulus=m,target=1,variables=n-1,coefficients=q,
                   count_fiber=dict(old_axes=list(group),count_at_new_codes=list(by_code),coupling_boundary=boundary),
                   construction_type='exact_three_bit_population_fiber_minimum')
        for s,z in zip(('left','right'),v):
            child[s+'_offset']=(leaf[s+'_offset']+a*z)%m
            child[s+'_weights']=[leaf[s+'_weights'][i] for i in keep]+[(b-a)*z%m,(c-a)*z%m]
        child['auxiliary_bits']=sum(not a and not b for a,b in zip(child['left_weights'],child['right_weights']))
        report['candidates'].append(child)
    return dict(report,status='quadratic_count_fiber' if report['candidates'] else 'no_compatible_count_code')
