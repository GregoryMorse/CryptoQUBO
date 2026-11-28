"""Solver-free Boolean variable elimination when its exact local min is quadratic.

For Q=Q_rest+x_v*(a+sum_j b_j*x_j), tabulate min(0,a+sum b*x)
on at most six neighbors and perform an exact integer Mobius transform.
Only a genuinely quadratic result is emitted. In particular a zero-Ising-
field node of degree three always passes. Arithmetic readouts and semantic
coverage are separate obligations; dropping a wire alone is not a leaf.
"""
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def eliminate(coefficients,variables,axis):
    if (type(variables)is not int or not 2<=variables<=24 or type(axis)is not int
            or not 0<=axis<variables or any(type(v)is not int for v in coefficients)):
        raise ValueError('bounded literal integer QUBO and elimination coordinate required')
    constant,linear,pairs=_zero_auxiliary_terms(coefficients,variables)
    incident={j if i==axis else i:v for(i,j),v in pairs.items()if v and axis in(i,j)}
    neighbors=sorted(incident)
    if len(neighbors)>6:raise ValueError('local exact projection profile limited to six neighbors')
    values=[min(0,linear[axis]+sum(incident[j]*(w>>i&1)for i,j in enumerate(neighbors)))
            for w in range(1<<len(neighbors))]
    transform=list(values)
    for i in range(len(neighbors)):
        for word in range(len(transform)):
            if word>>i&1:transform[word]-=transform[word^(1<<i)]
    higher=[dict(mask=i,degree=i.bit_count(),coefficient=v)for i,v in enumerate(transform)if v and i.bit_count()>2]
    result=dict(status='local_minimum_is_NOT_quadratic',coefficients=None,source_variables=variables,
        variables=variables-1,removed_axis=axis,neighbors=neighbors,conditional_linear_coefficient=linear[axis],
        incident_coefficients=[incident[j]for j in neighbors],local_minimum_table=values,
        exact_Mobius_coefficients=transform,nonquadratic_terms=higher,coefficient_solver_used=False,
        semantic_readout_and_coverage_verified_here=False)
    if higher:return result
    kept=[i for i in range(variables)if i!=axis];index={i:j for j,i in enumerate(kept)}
    updated=[linear[i]for i in kept]
    edges={(index[i],index[j]):v for(i,j),v in pairs.items()if axis not in(i,j)and v}
    constant+=transform[0]
    for mask,value in enumerate(transform[1:],1):
        if not value:continue
        at=[index[neighbors[i]]for i in range(len(neighbors))if mask>>i&1]
        if len(at)==1:updated[at[0]]+=value
        else:
            key=tuple(sorted(at));edges[key]=edges.get(key,0)+value
    result.update(status='exact_local_minimum_quadratic_identity',
        coefficients=list(map(int,_zero_auxiliary_vector(constant,updated,edges))),retained_source_coordinates=kept)
    return result


def eliminate_block(coefficients,variables,axes):
    """Joint exact minimum over <=4 states with <=10 boundary coordinates.

    Intermediate one-state minima need NOT be quadratic. At most16384
    local assignments are enumerated; only the FINAL polynomial is tested.
    This is an energy identity, not an arithmetic-readout certificate.
    """
    import numpy as np
    axes=list(axes)
    if (type(variables)is not int or not 3<=variables<=24 or not 2<=len(axes)<=4
            or len(set(axes))!=len(axes)or any(type(i)is not int or not 0<=i<variables for i in axes)
            or len(axes)>=variables or any(type(v)is not int for v in coefficients)
            or sum(map(abs,coefficients))>=1<<40):
        raise ValueError('bounded literal joint minimum block required')
    constant,linear,pairs=_zero_auxiliary_terms(coefficients,variables);removed=set(axes)
    boundary=sorted({j if i in removed else i for(i,j),v in pairs.items()if v and ((i in removed)^(j in removed))})
    if len(boundary)>10:raise ValueError('joint minimum boundary exceeds ten retained coordinates')
    T=np.asarray([[(w>>i)&1 for i in range(len(axes))]for w in range(1<<len(axes))],dtype=np.int64)
    B=np.asarray([[(w>>i)&1 for i in range(len(boundary))]for w in range(1<<len(boundary))],dtype=np.int64)
    if not boundary:B=np.empty((1,0),dtype=np.int64)
    at={v:i for i,v in enumerate(axes)};bt={v:i for i,v in enumerate(boundary)}
    local=T@np.asarray([linear[i]for i in axes],dtype=np.int64)
    coupling=np.zeros((len(axes),len(boundary)),dtype=np.int64)
    for(i,j),value in pairs.items():
        if not value:continue
        if i in removed and j in removed:local+=value*T[:,at[i]]*T[:,at[j]]
        elif i in removed:coupling[at[i],bt[j]]+=value
        elif j in removed:coupling[at[j],bt[i]]+=value
    values=(local[:,None]+T@coupling@B.T).min(axis=0).tolist();transform=list(values)
    for i in range(len(boundary)):
        for word in range(len(transform)):
            if word>>i&1:transform[word]-=transform[word^(1<<i)]
    higher=[dict(mask=i,degree=i.bit_count(),coefficient=int(v))for i,v in enumerate(transform)if v and i.bit_count()>2]
    result=dict(status='joint_minimum_is_NOT_quadratic',coefficients=None,source_variables=variables,
        variables=variables-len(axes),removed_axes=axes,boundary=boundary,local_minimum_table=values,
        exact_Mobius_coefficients=transform,nonquadratic_terms=higher,
        local_assignments_checked=len(T)*len(B),coefficient_solver_used=False,
        semantic_readout_and_coverage_verified_here=False)
    if higher:return result
    kept=[i for i in range(variables)if i not in removed];index={i:j for j,i in enumerate(kept)}
    updated=[linear[i]for i in kept];edges={(index[i],index[j]):v for(i,j),v in pairs.items()if i not in removed and j not in removed and v}
    constant+=int(transform[0])
    for mask,value in enumerate(transform[1:],1):
        if not value:continue
        positions=[index[boundary[i]]for i in range(len(boundary))if mask>>i&1]
        if len(positions)==1:updated[positions[0]]+=int(value)
        else:
            key=tuple(sorted(positions));edges[key]=edges.get(key,0)+int(value)
    result.update(status='exact_joint_minimum_quadratic_identity',
        coefficients=list(map(int,_zero_auxiliary_vector(constant,updated,edges))),retained_source_coordinates=kept)
    return result
