"""Whitened band directions and exact necessary variance-ratio exclusions.

For count weights(2,q),q>=4,T=2*S-(q+3) has |T|<=q-1 on parity1
and |T|>=q+1 on parity0. If(q+1)^2*E1[ZZ']-(q-1)^2*E0[ZZ']
is positive definite,no affine count with those labels can work.
Floating eigenvalues only choose directions/which exact test to attempt.
An exclusion requires exact positive leading minors by fraction-free LDL.
"""
import numpy as np


def positive_definite_certificate(matrix):
    M=np.asarray(matrix)
    if (M.ndim!=2 or M.shape[0]!=M.shape[1] or not 1<=len(M)<=41
            or M.dtype.kind not in 'iu' or not np.array_equal(M,M.T)):
        raise ValueError('bounded exact symmetric integer matrix required')
    a=[list(map(int,row)) for row in M];previous=1;minors=[]
    for k in range(len(a)):
        pivot=a[k][k]
        if pivot<=0:return None
        minors.append(pivot)
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                numerator=pivot*a[i][j]-a[i][k]*a[k][j]
                if numerator%previous:raise ValueError('fraction-free leading-minor division failed')
                a[i][j]=a[j][i]=numerator//previous
        previous=pivot
    return dict(strict_positive_definite=True,positive_leading_principal_minors=minors,
                all_fraction_free_divisions_verified=True)


def prepare(B,H):
    B=np.asarray(B,dtype=np.int64);H=np.asarray(H,dtype=np.int64)
    if (B.ndim!=2 or not 1<=len(B)<=8192 or not 1<=B.shape[1]<=40
            or H.shape!=(len(B),) or np.any((B!=0)&(B!=1)) or np.any((H!=0)&(H!=1))
            or not np.any(H==0) or not np.any(H==1)):
        raise ValueError('bounded literal features and both label classes required')
    Z=np.column_stack((np.ones(len(B),dtype=np.int64),2*B-1));Z0=Z[H==0];Z1=Z[H==1]
    n0,n1=len(Z0),len(Z1);G0=Z0.T@Z0;G1=Z1.T@Z1;pooled=n1*G0+n0*G1
    vals,vecs=np.linalg.eigh(pooled.astype(float));tol=max(1.,float(vals[-1]))*1e-12
    if np.any(vals<=tol):
        return dict(Z=Z,n0=n0,n1=n1,G0=G0,G1=G1,directions=[],
                    status='pooled_covariance_numerically_singular_NOT_exclusion')
    W=vecs/np.sqrt(vals)[None,:];M=W.T@(n1*G0)@W
    eigenvalues,eigenvectors=np.linalg.eigh((M+M.T)/2)
    directions=[]
    for flip in (0,1):
        order=np.argsort(eigenvalues)[::-1] if not flip else np.argsort(eigenvalues)
        for i in order[:3]:
            mu=float(eigenvalues[i]);ratio=(mu/max(1e-15,1-mu) if not flip else (1-mu)/max(1e-15,mu))
            theta=W@eigenvectors[:,i]
            directions.append(dict(output_phase=flip,variance_ratio=ratio,
                                   theta=list(map(float,theta)),pooled_eigenvalue=mu))
    return dict(Z=Z,n0=n0,n1=n1,G0=G0,G1=G1,directions=directions,
                status='whitened_generalized_variance_directions_NOT_feasibility')


def exclusion(problem,large_weight,*,output_phase=0):
    q=large_weight
    if type(q)is not int or not 4<=q<=16 or output_phase not in (0,1):
        raise ValueError('reviewed two-output weights(2,q),q4..16,and output phase required')
    n0,n1,G0,G1=(problem[k] for k in ('n0','n1','G0','G1'))
    if output_phase:n0,n1,G0,G1=n1,n0,G1,G0
    D=(q+1)**2*n0*G1-(q-1)**2*n1*G0
    numerical=np.linalg.eigvalsh(D.astype(float));scale=max(1.,float(np.max(np.abs(numerical))))
    if float(numerical[0])<=1e-10*scale:return None
    proof=positive_definite_certificate(D)
    if proof is None:return None
    return dict(weights=[2,q],output_phase=output_phase,
        exact_variance_ratio_obstruction=True,positive_definite_certificate=proof,
        scope='THIS literal labeling/features and two-output adjacent-root weights,not all QUBOs.')
