"""Sparse shared-gradient constraints for quadratic flip neighborhoods.

At a zeroz,gi=(1-2zi)*(ai+sum_j bij*zj). Single-flip energy is gi;
two-flip energy is gi+gj+bij*(1-2zi)*(1-2zj). Gradient variables are
OFFLINE coefficient-solver helpers,not additional physical QUBO bits.
"""
from itertools import combinations
import numpy as np
from scipy import sparse


def geometry(zeros,n):
    if not 1<=n<=44 or not 1<=len(zeros)<=4096 or any(type(w)is not int or not 0<=w<1<<n for w in zeros):
        raise ValueError('bounded literal Boolean zero words required')
    words=np.asarray(zeros,dtype=np.uint64)
    bits=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int8)
    return words,bits,1-2*bits


def gradient_map(zeros,n):
    words,bits,sign=geometry(zeros,n);m=len(words);d=n*(n+1)//2+1
    pair_index={pair:n+j for j,pair in enumerate(combinations(range(n),2))}
    rows=[];cols=[];values=[];points=np.arange(m,dtype=np.int32)
    for i in range(n):
        at=points*n+i;rows.append(at);cols.append(np.full(m,i,dtype=np.int32));values.append(sign[:,i])
        for j in range(n):
            if i==j:continue
            active=np.flatnonzero(bits[:,j]).astype(np.int32)
            rows.append(at[active]);cols.append(np.full(len(active),pair_index[min(i,j),max(i,j)],dtype=np.int32));values.append(sign[active,i])
    matrix=sparse.coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(m*n,d),dtype=np.int8).tocsr()
    single_words=(words[:,None]^(np.uint64(1)<<np.arange(n,dtype=np.uint64))).ravel()
    single_rhs=(~np.isin(single_words,words)).astype(np.int8)
    return matrix,single_rhs


def pair_batch(zeros,n,start,stop,columns=None):
    words,bits,sign=geometry(zeros,n);m=len(words);d=n*(n+1)//2+1;pairs=list(combinations(range(n),2))
    if not 0<=start<=stop<=len(pairs):raise ValueError('valid pair window required')
    columns=d+m*n if columns is None else columns
    if columns<d+m*n:raise ValueError('gradient columns missing')
    chosen=pairs[start:stop];count=len(chosen)*m
    if not count:return sparse.csr_matrix((0,columns),dtype=np.int8),np.zeros(0,dtype=np.int8),np.zeros(0,dtype=np.uint64)
    ii=np.repeat([p[0]for p in chosen],m);jj=np.repeat([p[1]for p in chosen],m);points=np.tile(np.arange(m),len(chosen))
    qcols=np.repeat(n+np.arange(start,stop),m)
    indices=np.column_stack((qcols,d+points*n+ii,d+points*n+jj)).ravel().astype(np.int32)
    data=np.column_stack((sign[points,ii]*sign[points,jj],np.ones(count,dtype=np.int8),np.ones(count,dtype=np.int8))).ravel()
    matrix=sparse.csr_matrix((data,indices,np.arange(0,3*count+1,3,dtype=np.int32)),shape=(count,columns))
    changed=words[points]^(np.uint64(1)<<ii.astype(np.uint64))^(np.uint64(1)<<jj.astype(np.uint64))
    rhs=(~np.isin(changed,words)).astype(np.int8)
    return matrix,rhs,changed


def coordinate_bounds(containment_coordinates,cap,denominator=16):
    U=np.asarray(containment_coordinates)
    if U.ndim!=2 or U.shape[0]!=U.shape[1]or U.shape[0]>512 or not np.issubdtype(U.dtype,np.integer)or not 1<=cap<=256 or denominator<1:
        raise ValueError('bounded exact inverse free-coordinate certificate required')
    # Use Python integers so even the proof-side bound cannot overflow.
    return np.asarray([cap*sum(abs(int(v))for v in U[:,j])//denominator for j in range(U.shape[1])],dtype=np.int64)
