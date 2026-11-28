"""Round in an exact zero lattice, using tight energy rows as a metric."""

import numpy as np


def candidates(basis,incumbent,relaxation,rows,margins,*,scales=(0.,.18,.55),steps=40):
    """Integer points proposed near a real segment; no feasibility claim.

    Energy rows near the boundary on that segment get extra weight in the
    nearest-plane metric. Only the metric is floating point: the resulting
    point is the exact integer incumbent plus integer multiples of the
    supplied lattice rows. The consumer must audit the full Boolean cube.
    """
    B=np.asarray(basis,dtype=np.int64);q=np.asarray(incumbent,dtype=np.int64)
    lp=np.asarray(relaxation,dtype=np.float64);F=np.asarray(rows,dtype=np.int64);rhs=np.asarray(margins,dtype=np.int64)
    if (B.ndim!=2 or not len(B) or B.shape[1]!=len(q) or len(q)>211 or len(lp)!=len(q)
            or F.ndim!=2 or F.shape!=(len(rhs),len(q)) or len(F)>12000
            or np.max(np.abs(B),initial=0)>1000000 or np.max(np.abs(q),initial=0)>1000000
            or np.any((F!=0)&(F!=1)) or not np.all(np.isfinite(lp)) or not 2<=steps<=100):
        raise ValueError('bounded integer lattice and margin data required')
    exact_slack=F@q-rhs;relaxed_slack=F@lp-rhs
    # Start with the rows simultaneously tight (or nearly tight), then
    # consider the relaxation/anchor bottlenecks near the whole line.
    order=np.lexsort((np.minimum(exact_slack,relaxed_slack),np.maximum(exact_slack,relaxed_slack)))[:192]
    A=F[order];slack=np.maximum(0,np.maximum(exact_slack[order],relaxed_slack[order]))
    base_weights=1/(1+slack)
    target=lp-q;seen=set()
    for scale in scales:
        if not 0<=scale<=2:raise ValueError('bounded finite energy metric required')
        if scale:
            AW=A.astype(float)*((scale*base_weights)[:,None])
            extended=np.column_stack((B,B@AW.T));weighted=np.r_[target,AW@target]
        else:extended=B.astype(float);weighted=target
        Q,R=np.linalg.qr(extended.T,mode='reduced')
        if np.any(np.abs(np.diag(R))<1e-10):raise ValueError('lattice basis numerically singular')
        projected=Q.T@weighted
        for blend in np.linspace(.025,1,steps):
            goal=projected*blend;a=np.zeros(len(B),dtype=np.int64)
            for i in reversed(range(len(B))):
                x=(goal[i]-R[i,i+1:]@a[i+1:])/R[i,i]
                if abs(x)>10**8:raise ValueError('unreliable rounding coordinate magnitude')
                a[i]=int(round(x))
            row=tuple(map(int,q+a@B))
            if row not in seen:seen.add(row);yield row
