"""Full integer kernel from a verified bounded rational RREF.

Integer native coefficients have integer free coordinates z. Pivot
integrality is exactly N*z=0 modD. Constructive prime-congruence lifting
generates ALL such free coordinates, not just cleared rational generators.
"""
import numpy as np
from scripts.recover_dyadic_zero_lattice import prime_congruence_lattice,exact_determinant


def from_rref(Z,integer_rref,denominator,pivots):
    Z=np.asarray(Z,dtype=np.int64);R=np.asarray(integer_rref,dtype=np.int64);D=denominator
    if(Z.ndim!=2 or R.ndim!=2 or R.shape[1]!=Z.shape[1]or len(R)!=len(pivots)
       or Z.shape[1]>1024 or len(Z)>4096 or type(D)is not int or not 1<=D<=4096
       or np.max(np.abs(Z),initial=0)>16 or np.max(np.abs(R),initial=0)>10**6):
        raise ValueError('bounded exact native RREF required')
    d=Z.shape[1];free=[i for i in range(d)if i not in pivots];f=len(free)
    if f>512 or len(set(pivots))!=len(pivots)or any(type(i)is not int or not 0<=i<d for i in pivots):raise ValueError('invalid bounded free/pivot coordinates')
    if not np.array_equal(R[:,pivots],D*np.eye(len(pivots),dtype=np.int64))or np.any(Z[:,pivots]@R!=D*Z):
        raise ValueError('RREF does not recover every original zero equation')
    N=np.zeros((d,f),dtype=np.int64)
    for j,col in enumerate(free):N[col,j]=D
    for i,col in enumerate(pivots):N[col]=-R[i,free]
    if np.any(Z@N):raise ValueError('numerator kernel does not annihilate all original zeros')
    remaining=D;factors=[]
    for p in(2,3,5,7,11,13,17,19,23,29,31):
        while remaining%p==0:remaining//=p;factors.append(p)
    if remaining!=1:raise ValueError('RREF denominator has an unsupported prime factor')
    H=np.eye(f,dtype=np.int64);divisor=1;index=1;levels=[]
    for p in factors:
        image=N@H.T
        if np.any(image%divisor):raise ValueError('prime lift lost previous divisibility')
        K,step=prime_congruence_lattice(image//divisor,p);H=K@H;divisor*=p;index*=step['triangular_lattice_index']
        if np.max(np.abs(H),initial=0)>10**6:raise ValueError('native congruence lift height guard reached')
        levels.append(dict(divisor=divisor,**step))
    raw=H@N.T
    if np.any(raw%D):raise ValueError('native integrality congruence failed')
    B=raw//D
    if np.max(np.abs(B),initial=0)>10**6 or np.any(Z@B.T):raise ValueError('full native lattice failed exact zero replay')
    if abs(exact_determinant(B[:,free].tolist()))!=index:raise ValueError('free-coordinate determinant differs from congruence index')
    return B,dict(denominator=D,pivot_columns=pivots,free_columns=free,prime_lift_levels=levels,
                  free_coordinate_lattice_index=index,full_integer_kernel_proved=True,
                  every_original_zero_equation_recovered=True,
                  argument='Every integral native vector has integral free coordinates;each constructive congruence lift imposes precisely the next prime divisor ofN*z. The free projection determinant independently matches their product index.')
