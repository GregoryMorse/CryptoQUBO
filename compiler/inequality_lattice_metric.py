"""Exact metric embeddings for inequality-aware integer-lattice rounding.

For a row basis B and selected inequality rows A, append weight*(A*B.T).T.
LLL on this embedding changes coordinates unimodularly but does not change
the native lattice. Its Euclidean metric now measures coefficient movement
AND energy movement on the selected inequalities. This is a heuristic for
finding a point, never an inequality/feasibility certificate.
"""
import numpy as np


def embed(basis,inequalities,weight):
    B=np.asarray(basis);A=np.asarray(inequalities)
    if(not np.issubdtype(B.dtype,np.integer)or not np.issubdtype(A.dtype,np.integer)
       or B.ndim!=2 or A.ndim!=2 or A.shape[1]!=B.shape[1]
       or type(weight)is not int or not 1<=weight<=64
       or B.shape[0]>512 or B.shape[1]>1024 or len(A)>512
       or np.max(np.abs(B),initial=0)>10**6 or np.max(np.abs(A),initial=0)>16):
        raise ValueError('bounded exact integer metric embedding required')
    B=B.astype(np.int64);A=A.astype(np.int64)
    return np.c_[B,weight*(A@B.T).T]


def embedded_target(target,inequalities,weight):
    target=np.asarray(target,dtype=float);A=np.asarray(inequalities,dtype=np.int64)
    if target.ndim!=1 or A.ndim!=2 or A.shape[1]!=len(target)or not np.all(np.isfinite(target)):
        raise ValueError('finite compatible target required')
    return np.r_[target,weight*(A@target)]


def verify_transform(original,metric,transformation,reduced,inequalities,weight):
    """Exact native replay; determinant is checked with integer arithmetic."""
    from scripts.recover_dyadic_zero_lattice import exact_determinant
    B=np.asarray(original,dtype=np.int64);C=np.asarray(metric,dtype=np.int64)
    U=np.asarray(transformation,dtype=np.int64);D=np.asarray(reduced,dtype=np.int64)
    if(U.shape!=(len(B),len(B))or np.max(np.abs(U),initial=0)>10**7
       or np.max(np.abs(B),initial=0)>10**6 or np.max(np.abs(C),initial=0)>10**10):
        raise ValueError('finite exact transformation envelope exceeded')
    exact_type=object if int(np.max(np.abs(U),initial=0))*int(np.max(np.abs(C),initial=0))*len(B)>1<<62 else np.int64
    if abs(exact_determinant(U.tolist()))!=1 or np.any(U.astype(exact_type)@C.astype(exact_type)!=D):
        raise ValueError('metric reduction did not preserve the full lattice')
    native_exact=U.astype(exact_type)@B.astype(exact_type)
    if max(map(abs,native_exact.flat),default=0)>10**6:raise ValueError('native reduced basis height exceeds exact envelope')
    native=np.asarray(native_exact,dtype=np.int64)
    if np.any(embed(native,np.asarray(inequalities,dtype=np.int64),weight)!=D):
        raise ValueError('reduced metric is not the lift of its native basis')
    return native


def reduce_metric(basis,inequalities,weight):
    from fpylll import IntegerMatrix,LLL
    C=embed(basis,inequalities,weight);matrix=IntegerMatrix.from_matrix(C.tolist())
    change=IntegerMatrix.identity(len(C))
    LLL.reduction(matrix,change,delta=.75,method='proved')
    U=[[int(change[i,j])for j in range(len(C))]for i in range(len(C))]
    D=[[int(matrix[i,j])for j in range(matrix.ncols)]for i in range(matrix.nrows)]
    native=verify_transform(basis,C,U,D,inequalities,weight)
    return native,np.asarray(D,dtype=np.int64),dict(metric_weight=weight,inequality_rows=len(inequalities),
        exact_unimodular_native_replay=True,full_original_lattice_preserved=True)


def nearest_coordinates(basis,target,decomposition,random=None):
    """Nearest plane; optional randomized rounding of each QR coordinate."""
    Q,R=decomposition;projected=Q.T@np.asarray(target,dtype=float)
    coordinates=np.zeros(len(basis),dtype=np.int64)
    for i in range(len(basis)-1,-1,-1):
        if abs(R[i,i])<1e-10:raise ValueError('numerically singular metric basis')
        x=(projected[i]-R[i,i+1:]@coordinates[i+1:])/R[i,i]
        if random is None:coordinates[i]=round(float(x))
        else:
            low=np.floor(x);coordinates[i]=int(low+(random.random()<x-low))
        if abs(coordinates[i])>10**7:raise ValueError('finite nearest-plane coordinate guard exceeded')
    return coordinates
