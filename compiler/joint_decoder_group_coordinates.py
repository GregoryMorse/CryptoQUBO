"""Finite two-port subgroup recoding, arithmetic only, never an energy lift.

Generalizes the existing pure-port cyclic recoder to a subgroup of BOTH
residue ports. Group order <=256 and exponent <=16 keep the enumeration
small. Extra dyadic digits may be retained to help a NEW separator.
"""
import hashlib
import json
from itertools import product
from math import gcd,lcm


def order(column,modulus):
    return lcm(*(modulus//gcd(v,modulus)for v in column))


def subgroup(columns,modulus):
    if (type(modulus)is not int or not 4<=modulus<=65536 or modulus&(modulus-1)
            or not 1<=len(columns)<=14
            or any(len(c)!=2 or any(type(v)is not int or not 0<=v<modulus for v in c)for c in columns)):
        raise ValueError('bounded literal dyadic two-port subgroup required')
    H={(0,0)}
    for c in columns:
        size=order(c,modulus)
        if size>16:raise ValueError('local subgroup exponent exceeds16')
        H={((a+j*c[0])%modulus,(b+j*c[1])%modulus)for a,b in H for j in range(size)}
        if len(H)>256:raise ValueError('local subgroup order exceeds256')
    if len(H)<2:raise ValueError('nontrivial decoder subgroup required')
    return sorted(H)


def bases(columns,modulus,maximum=4):
    if type(maximum)is not int or not 1<=maximum<=16:raise ValueError('finite basis portfolio required')
    H=subgroup(columns,modulus);seen=set();candidates=[]
    for c in [*columns,*H]:
        c=tuple(c)
        if c!=(0,0)and c not in seen:seen.add(c);candidates.append(c)
    exponent=max(order(c,modulus)for c in H);answers=[]
    for g in candidates:
        if order(g,modulus)!=exponent:continue
        if exponent==len(H):answers.append((g,))
        else:
            for h in candidates:
                if exponent*order(h,modulus)!=len(H):continue
                pairs={((a*g[0]+b*h[0])%modulus,(a*g[1]+b*h[1])%modulus)
                       for a in range(exponent)for b in range(order(h,modulus))}
                if len(pairs)==len(H):answers.append((g,h))
                if len(answers)>=maximum:break
        if len(answers)>=maximum:break
    if not answers:raise ValueError('small subgroup has no verified one/two-generator direct product basis')
    return H,answers


def local_radices(cyclic_order):
    if type(cyclic_order)is not int or not 2<=cyclic_order<=16 or cyclic_order&(cyclic_order-1):
        raise ValueError('small cyclic dyadic factor required')
    binary=[1<<i for i in range(cyclic_order.bit_length()-1)]
    # One extra physical digit, obtained by splitting a dyadic weight.
    expanded=sorted([*binary[:-1],binary[-1]//2,binary[-1]//2])if cyclic_order>2 else [1,1]
    return [binary,expanded]


def project(chart,axes,generators,radices,base=(0,0)):
    n,m=chart['variables'],chart['modulus'];axes=sorted(axes)
    if (not 2<=n<=20 or chart.get('arithmetic_only_NOT_a_QUBO')is not True or'coefficients'in chart
            or not 2<=len(axes)<=14 or len(set(axes))!=len(axes)
            or any(type(i)is not int or not 0<=i<n for i in axes)):
        raise ValueError('explicit small arithmetic-only group chart required')
    columns=[(chart['left_weights'][i],chart['right_weights'][i])for i in axes]
    H=subgroup(columns,m);generators=[tuple(g)for g in generators];base=tuple(base)
    if (not 1<=len(generators)<=2 or len(generators)!=len(radices)or base not in H
            or any(g not in H for g in generators)):
        raise ValueError('literal local subgroup basis and affine base required')
    if len(H)!=product_size(generators,m):raise ValueError('direct product orders do not match subgroup')
    basis_pairs={tuple(sum(a*g[j]for a,g in zip(coords,generators))%m for j in range(2))
                 for coords in product(*(range(order(g,m))for g in generators))}
    if basis_pairs!=set(H):raise ValueError('local generators are not a bijective subgroup basis')
    new_columns=[]
    for g,radix in zip(generators,radices):
        size=order(g,m)
        if (not 1<=len(radix)<=5 or any(type(w)is not int or not 0<w<size for w in radix)
                or {sum(w*(word>>i&1)for i,w in enumerate(radix))%size for word in range(1<<len(radix))}!=set(range(size))):
            raise ValueError('local radix must cover its entire cyclic factor')
        new_columns.extend(tuple(w*v%m for v in g)for w in radix)
    kept=[i for i in range(n)if i not in axes];new_n=len(kept)+len(new_columns)
    if not 1<=new_n<n:return None
    lookup={}
    for word in range(1<<len(new_columns)):
        value=tuple((base[j]+sum(c[j]*(word>>i&1)for i,c in enumerate(new_columns)))%m for j in range(2))
        lookup.setdefault(value,word)
    if set(lookup)!=set(H):raise ValueError('group digit lookup lost an element')
    offsets=[(chart[s+'_offset']+base[j])%m for j,s in enumerate(('left','right'))]
    changed=[*( (chart['left_weights'][i],chart['right_weights'][i])for i in kept),*new_columns]
    care=chart['mapped_source_zero_words']
    if (not care or len(care)>16384 or any(type(w)is not int or not 0<=w<1<<n for w in care)):
        raise ValueError('bounded literal complete original care required')
    mapped=[]
    for word in care:
        local=tuple(sum(c[j]*(word>>i&1)for i,c in zip(axes,columns))%m for j in range(2))
        new=sum((word>>i&1)<<j for j,i in enumerate(kept))|(lookup[local]<<len(kept))
        before=[(chart[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(chart[s+'_weights'])))%m for s in('left','right')]
        after=[(offsets[j]+sum(c[j]*(new>>i&1)for i,c in enumerate(changed)))%m for j in range(2)]
        if before!=after:raise ValueError('two-port group recoding changed an original decoded pair')
        mapped.append(new)
    fields=('modulus','target','variables','auxiliary_bits','left_offset','right_offset','left_weights','right_weights','mapped_source_zero_words')
    identity={k:chart[k]for k in fields};identity['format']='cryptoqubo.arithmetic-coordinate-chart.v1'
    return dict(modulus=m,source_variables=n,proposed_variables=new_n,source_is_arithmetic_only=True,
        source_arithmetic_fingerprint=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        axes=axes,generators=[list(g)for g in generators],local_radices=radices,group_order=len(H),
        group_factor_orders=[order(g,m)for g in generators],group_base=list(base),
        left_offset=offsets[0],right_offset=offsets[1],left_weights=[c[0]for c in changed],right_weights=[c[1]for c in changed],
        mapped_source_zero_words=sorted(set(mapped)),separator_constructed=False,quadraticity_NOT_assumed=True,
        construction_type='small_two_port_direct_product_group_recoding')


def product_size(generators,modulus):
    result=1
    for g in generators:result*=order(g,modulus)
    return result


def complement_centering_bases(chart,axes,new_columns):
    """All subgroup translations making BOTH new ports complement-negating.

    If C=2*offset+sum(old columns), the recoded center is
    C + 2*base - sum(replaced columns) + sum(new columns).
    Enumerate the already bounded subgroup, never divide by two in a
    dyadic ring. This chooses arithmetic coordinates, NOT a QUBO energy.
    """
    n,m=chart['variables'],chart['modulus'];axes=list(axes)
    if (not 2<=n<=20 or chart.get('arithmetic_only_NOT_a_QUBO')is not True or'coefficients'in chart
            or not 2<=len(axes)<=14 or len(set(axes))!=len(axes)
            or any(type(i)is not int or not 0<=i<n for i in axes)
            or not 1<=len(new_columns)<=14
            or any(len(c)!=2 or any(type(v)is not int or not 0<=v<m for v in c)for c in new_columns)):
        raise ValueError('bounded literal arithmetic recoding columns required')
    old=[(chart['left_weights'][i],chart['right_weights'][i])for i in axes]
    H=subgroup(old,m)
    if any(tuple(c)not in H for c in new_columns):raise ValueError('new columns must belong to the source subgroup')
    rhs=[]
    for j,side in enumerate(('left','right')):
        center=(2*chart[side+'_offset']+sum(chart[side+'_weights']))%m
        rhs.append((sum(c[j]for c in old)-sum(c[j]for c in new_columns)-center)%m)
    return [list(b)for b in H if all((2*b[j]-rhs[j])%m==0 for j in range(2))]
