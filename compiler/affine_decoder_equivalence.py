"""Canonical geometry for ANY-witness affine modular inverse searches.

Only proven symmetries: physical-coordinate NOT/permutation, exchanging the
two decoded ports, and (X,Y)->(uX,u^-1Y) for a modular unit u. Witness
sections and energy coefficients are deliberately absent from this key.
Equal keys justify deduplicating feasibility QUESTIONS, not transporting
an infeasibility certificate or claiming a timed-out question is resolved.
"""
import hashlib,json,math


def canonical_decoder_geometry(chart):
    return _canonical_decoder_geometry(chart,maximum_variables=15)


def canonical_medium_decoder_geometry(chart):
    """Explicit17-coordinate profile; legacy15-coordinate guard unchanged."""
    return _canonical_decoder_geometry(chart,maximum_variables=17)


def _canonical_decoder_geometry(chart,*,maximum_variables):
    m=chart['modulus'];n=chart['variables'];target=chart.get('target',1)
    if (maximum_variables not in(15,17)or type(m)is not int or not 2<=m<=4096
            or type(n)is not int or not 0<=n<=maximum_variables):
        raise ValueError('bounded integer decoder geometry required')
    L=tuple(chart['left_weights']);R=tuple(chart['right_weights'])
    if len(L)!=n or len(R)!=n or any(type(v)is not int for v in (*L,*R,chart['left_offset'],chart['right_offset'],target)):
        raise ValueError('aligned exact integer affine decoder ports required')
    best=None
    for u in range(1,m):
        if math.gcd(u,m)!=1:continue
        inverse=pow(u,-1,m)
        for swap in (False,True):
            A,B=(R,L)if swap else(L,R)
            a,b=(chart['right_offset'],chart['left_offset'])if swap else(chart['left_offset'],chart['right_offset'])
            a=a*u%m;b=b*inverse%m;columns=[];offset_group={(0,0)}
            for x,y in zip(A,B):
                x=x*u%m;y=y*inverse%m
                if ((-x)%m,(-y)%m)<(x,y):
                    a=(a+x)%m;b=(b+y)%m;x=(-x)%m;y=(-y)%m
                elif (x,y)!= (0,0)and ((-x)%m,(-y)%m)==(x,y):
                    # Order-two columns keep their sign under NOT, but still
                    # move the affine offsets. Their joint subgroup has <=4 elements.
                    offset_group|={((s+x)%m,(t+y)%m)for s,t in tuple(offset_group)}
                columns.append((x,y))
            a,b=min(((a+s)%m,(b+t)%m)for s,t in offset_group)
            signature=(a,b,tuple(sorted(columns)))
            if best is None or signature<best:best=signature
    return (m,n,target%m,best)


def decoder_geometry_key(chart):
    return hashlib.sha256(json.dumps(canonical_decoder_geometry(chart),separators=(',',':')).encode()).hexdigest()


def medium_decoder_geometry_key(chart):
    return hashlib.sha256(json.dumps(canonical_medium_decoder_geometry(chart),separators=(',',':')).encode()).hexdigest()


def apply_decoder_transform(chart,witness):
    """Exact symbolic cube-NOT/permutation and unit-port transformation.

    New bit j represents old bit new_to_old[j] XOR its saved NOT bit.
    These operations preserve unrestricted QUBO existence and full unit
    coverage. They do NOT in general preserve a raw maxQ coefficient cap.
    """
    m,n=chart['modulus'],chart['variables'];u=witness['unit'];swap=witness['swap']
    mask=witness['complement_mask'];order=witness['new_to_old']
    if(type(u)is not int or not 0<u<m or math.gcd(u,m)!=1 or type(swap)is not bool or
       type(mask)is not int or not 0<=mask<1<<n or len(order)!=n or
       any(type(i)is not int for i in order)or sorted(order)!=list(range(n))):
        raise ValueError('exact modular-unit/cube gauge witness required')
    A,B=(chart['right_weights'],chart['left_weights'])if swap else(chart['left_weights'],chart['right_weights'])
    a,b=(chart['right_offset'],chart['left_offset'])if swap else(chart['left_offset'],chart['right_offset'])
    v=pow(u,-1,m);A=[x*u%m for x in A];B=[y*v%m for y in B]
    a=(a*u+sum(x for i,x in enumerate(A)if mask>>i&1))%m
    b=(b*v+sum(y for i,y in enumerate(B)if mask>>i&1))%m
    columns=[[(1-2*(mask>>i&1))*A[i]%m,(1-2*(mask>>i&1))*B[i]%m]for i in order]
    return [m,n,chart.get('target',1)%m,[a,b,columns]]


def canonical_decoder_witness(chart):
    """Construct, rather than merely hash, a verified route to canonical geometry."""
    return _canonical_decoder_witness(chart,canonical_decoder_geometry)


def canonical_medium_decoder_witness(chart):
    return _canonical_decoder_witness(chart,canonical_medium_decoder_geometry)


def _canonical_decoder_witness(chart,canonical):
    wanted=canonical(chart);m,n=chart['modulus'],chart['variables']
    L,R=chart['left_weights'],chart['right_weights']
    for u in range(1,m):
        if math.gcd(u,m)!=1:continue
        inverse=pow(u,-1,m)
        for swap in(False,True):
            A,B=(R,L)if swap else(L,R)
            a,b=(chart['right_offset'],chart['left_offset'])if swap else(chart['left_offset'],chart['right_offset'])
            a=a*u%m;b=b*inverse%m;columns=[];mask=0;offset_group={(0,0):0}
            for i,(x,y)in enumerate(zip(A,B)):
                x=x*u%m;y=y*inverse%m
                if((-x)%m,(-y)%m)<(x,y):
                    a=(a+x)%m;b=(b+y)%m;x=(-x)%m;y=(-y)%m;mask|=1<<i
                elif(x,y)!=(0,0)and((-x)%m,(-y)%m)==(x,y):
                    for(s,t),phase in tuple(offset_group.items()):
                        key=((s+x)%m,(t+y)%m);value=phase^(1<<i)
                        offset_group[key]=min(offset_group.get(key,value),value)
                columns.append((x,y))
            pair,phase=min(offset_group.items(),key=lambda item:((a+item[0][0])%m,(b+item[0][1])%m,item[1]))
            signature=((a+pair[0])%m,(b+pair[1])%m,tuple(sorted(columns)))
            if signature!=wanted[3]:continue
            order=sorted(range(n),key=lambda i:(columns[i],i))
            result=dict(unit=u,swap=swap,complement_mask=mask^phase,new_to_old=order,
                        canonical_geometry=json.loads(json.dumps(wanted)))
            if apply_decoder_transform(chart,result)!=result['canonical_geometry']:
                raise AssertionError('constructed canonical gauge failed exact decoder replay')
            return result
    raise AssertionError('canonical geometry has no constructing symmetry witness')
