"""At most three original equations witnessing two-column nonmembership."""
import numpy as np
from compiler.dyadic_coordinate_windows import batch_dyadic_two_column_span,batch_medium_dyadic_two_column_span


def negative_rows(first,second,target,modulus):
    A=np.asarray(first,dtype=np.int64)%modulus;B=np.asarray(second,dtype=np.int64)%modulus
    T=np.asarray(target,dtype=np.int64)%modulus
    if (A.ndim!=1 or B.shape!=A.shape or not 1<=len(A)<=2048 or T.ndim!=2
            or T.shape[0]!=len(A)or T.shape[1]not in(1,2)):
        raise ValueError('bounded two-column arithmetic equation system required')
    full,_=batch_medium_dyadic_two_column_span(A[None,:],B[None,:],T,modulus)
    if full[0]:return None
    def ideal(values,m):return min((int(v)&-int(v)for v in values if v),default=m)
    divisor=ideal(np.concatenate((A,B)),modulus)
    bad=np.flatnonzero(np.any(T%divisor,axis=1))
    if len(bad):rows=[int(bad[0])]
    else:
        at=next((i,side)for i in range(len(A))for side,v in enumerate((A[i],B[i]))if(v//divisor)&1)
        i,side=at;m=modulus//divisor;X,Y=(A,B)if side==0 else(B,A)
        X=X//divisor;Y=Y//divisor;rhs=T//divisor;inv=pow(int(X[i]),-1,m)
        residual=(Y-X*inv*Y[i])%m;wanted=(rhs-X[:,None]*inv*rhs[i])%m
        d=ideal(residual,m);bad=np.flatnonzero(np.any(wanted%d,axis=1))
        if len(bad):rows=sorted({i,int(bad[0])})
        else:
            j=next(j for j,v in enumerate(residual)if(v//d)&1);reduced=m//d
            coefficient=(wanted[j]//d*pow(int(residual[j]//d),-1,reduced))%reduced
            bad=np.flatnonzero(np.any((residual[:,None]*coefficient-wanted)%m,axis=1))
            if not len(bad):raise ValueError('full nonmembership lost its arithmetic contradiction')
            rows=sorted({i,j,int(bad[0])})
    replay,_=batch_dyadic_two_column_span(A[None,rows],B[None,rows],T[rows],modulus)
    if replay[0]or len(rows)>3:raise ValueError('small native-row arithmetic obstruction did not replay')
    return rows
