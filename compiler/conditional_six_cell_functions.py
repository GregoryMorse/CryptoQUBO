"""Complete finite one-output function synthesis on a small input care domain.

Use five existing Boolean coordinates and one counted output. For <=16
observed input patterns,enumerate every Boolean output function by bitsets.
A globally nonnegative quadratic is a positive sum of published facet rays.
A function is feasible in that cone iff every wrong output is excluded by
some facet that vanishes on ALL its required graph points. Facets need not
be functional individually. This computes the entire function library with
no LP,SAT,or coefficient bound. Necessity uses published cone completeness.
"""
from collections import deque
from itertools import combinations
from math import gcd
import numpy as np

_CANONICAL={}
_ALL=(1<<32)-1
_FLIP_MASKS=[sum(1<<x for x in range(32)if not x>>j&1)for j in range(5)]
_SWAP_MASKS=[(sum(1<<x for x in range(32)if(x>>j&1)and not(x>>(j+1)&1)),
    sum(1<<x for x in range(32)if not(x>>j&1)and(x>>(j+1)&1)))for j in range(4)]


def synthesize_five_input_function(atlas,care,truth):
    """One function on up to32input patterns;off-care zeros are permitted.

    Unlike the complete-library constructor,this needs no2^(#care) table.
    None means only this published global-nonnegative cone excludes it.
    """
    truth&=care;wanted=(care^truth)|(truth<<32);bad=truth|((care^truth)<<32);Z=atlas['zero_masks'];Q=atlas['coefficients']
    allowed=np.flatnonzero((Z&np.uint64(wanted))==np.uint64(wanted))
    closure=int(np.bitwise_and.reduce(Z[allowed],initial=np.uint64((1<<64)-1)))
    if closure&bad:return None
    remaining=bad;selected=[];q=np.zeros(22,dtype=np.int64)
    while remaining:
        gains=[(remaining&~int(Z[i])).bit_count()for i in allowed];gain=max(gains)
        candidates=[int(i)for i,g in zip(allowed,gains)if g==gain]
        index=min(candidates,key=lambda i:(int(np.max(np.abs(q+Q[i]))),int(np.count_nonzero(q+Q[i])),int(np.sum(np.abs(q+Q[i])))))
        selected.append(index);q+=Q[index];remaining&=int(Z[index])
    values=list(map(int,q));D=max(1,gcd(*values));values=[a//D for a in values]
    for word in range(64):
        bits=[word>>j&1 for j in range(6)]
        energy=values[-1]+sum(a*b for a,b in zip(values[:6],bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(6),2),values[6:-1]))
        if energy<0:raise ValueError('fixed-function facet sum is not globally nonnegative')
        x=word&31
        if care>>x&1 and(energy==0)!=((word>>5)==(truth>>x&1)):raise ValueError('fixed-function cell graph failed')
    return dict(coefficients=values,source_facet_ids=selected,source_facet_denominator=D,all64Boolean_energies_verified=True)


def canonical_input_domain(mask):
    """Exact NPN INPUT orbit;return canonical mask and old->new literals."""
    if type(mask)is not int or not 0<mask<1<<32:raise ValueError('nonempty five-input domain required')
    if mask in _CANONICAL:return _CANONICAL[mask]
    initial=(tuple(range(5)),(0,)*5);seen={mask:initial};queue=deque([mask])
    while queue:
        current=queue.popleft();perm,phase=seen[current]
        for j in range(9):
            p=list(perm);f=list(phase)
            if j<5:
                lo=_FLIP_MASKS[j];step=1<<j;changed=((current&lo)<<step)|((current&(_ALL^lo))>>step);f[j]^=1
            else:
                i=j-5;up,down=_SWAP_MASKS[i];step=1<<i
                changed=(current&(_ALL^(up|down)))|((current&up)<<step)|((current&down)>>step)
                p[i],p[i+1]=p[i+1],p[i];f[i],f[i+1]=f[i+1],f[i]
            if changed not in seen:seen[changed]=(tuple(p),tuple(f));queue.append(changed)
    canonical=min(seen);pc,fc=seen[canonical]
    for node,(pr,fr)in seen.items():
        inverse={axis:j for j,axis in enumerate(pr)};p=tuple(inverse[pc[j]]for j in range(5));f=tuple(fr[p[j]]^fc[j]for j in range(5))
        _CANONICAL[node]=(canonical,p,f)
    return _CANONICAL[mask]


class ConditionalSixCellFunctions:
    def __init__(self,atlas,care_mask):
        if not 1<=care_mask.bit_count()<=16:raise ValueError('one-to-sixteen observed input patterns required')
        self.care=care_mask;self.patterns=[x for x in range(32)if care_mask>>x&1];self.arity=len(self.patterns)
        Q=atlas['coefficients'];zeros=atlas['zero_masks'];A=zeros&np.uint64((1<<32)-1);B=zeros>>np.uint64(32);U=np.uint64(care_mask)
        valid=np.flatnonzero(((A|B)&U)==U);signatures={}
        for index in valid:
            one=int(B[index]&~A[index]&U);zero=int(A[index]&~B[index]&U)
            if not(one|zero):continue
            f1=sum((one>>x&1)<<j for j,x in enumerate(self.patterns));f0=sum((zero>>x&1)<<j for j,x in enumerate(self.patterns));key=(f1,f0)
            previous=signatures.get(key)
            if previous is None:signatures[key]=int(index)
            else:
                def quality(i):return(int(np.max(np.abs(Q[i]))),int(np.count_nonzero(Q[i])),int(np.sum(np.abs(Q[i]))),i)
                if quality(int(index))<quality(previous):signatures[key]=int(index)
        self.signatures=[(f1,f0,index)for(f1,f0),index in signatures.items()];self.atlas=atlas
        size=1<<self.arity;ids=np.arange(size,dtype=np.uint32);all_functions=(1<<size)-1
        planes=[int.from_bytes(np.packbits((ids>>j)&1,bitorder='little').tobytes(),'little')for j in range(self.arity)]
        covered=[0]*self.arity
        for f1,f0,index in self.signatures:
            admitted=all_functions;forced=f1|f0
            for j in range(self.arity):
                if forced>>j&1:admitted&=planes[j]if f1>>j&1 else all_functions^planes[j]
            for j in range(self.arity):
                if forced>>j&1:covered[j]|=admitted
        feasible=all_functions
        for values in covered:feasible&=values
        self.functions=feasible;self.feasible_count=feasible.bit_count()

    def function_ids(self):
        bits=self.functions
        while bits:
            low=bits&-bits;yield low.bit_length()-1;bits^=low

    def construct(self,function):
        if not 0<=function<1<<self.arity or not(self.functions>>function&1):raise ValueError('function is outside this published complete conditional cone')
        q=None;identity=None;chosen=[];all_values=(1<<self.arity)-1
        if function in(0,all_values):
            q=[0]*22;q[5]=1 if function==0 else -1;q[-1]=0 if function==0 else 1
            identity='y'if function==0 else'1-y'
        else:
            for axis in range(5):
                literal=sum((x>>axis&1)<<j for j,x in enumerate(self.patterns))
                if function not in(literal,literal^all_values):continue
                negate=function!=literal;q=[0]*22;q[axis]=q[5]=-1 if negate else 1;q[-1]=int(negate)
                position=6+list(combinations(range(6),2)).index((axis,5));q[position]=2 if negate else -2
                identity=f'(y+input{axis}-1)^2'if negate else f'(y-input{axis})^2';break
        if q is None:
            eligible=[(f1|f0,index)for f1,f0,index in self.signatures if function&f1==f1 and not function&f0]
            uncovered=all_values;Q=self.atlas['coefficients']
            while uncovered:
                cover,index=max(eligible,key=lambda p:((p[0]&uncovered).bit_count(),-int(np.max(np.abs(Q[p[1]]))),-int(np.count_nonzero(Q[p[1]]))))
                if not cover&uncovered:raise ValueError('function-library facet coverage identity failed')
                chosen.append(index);uncovered&=~cover
            q=[sum(int(Q[i,j])for i in chosen)for j in range(22)]
        divisor=max(1,gcd(*q));q=[a//divisor for a in q]
        for word in range(64):
            bits=[word>>i&1 for i in range(6)];energy=q[-1]+sum(a*b for a,b in zip(q[:6],bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(6),2),q[6:-1]))
            if energy<0:raise ValueError('summed facet cell has negative Boolean energy')
            x=word&31
            if self.care>>x&1:
                expected=function>>self.patterns.index(x)&1
                if (energy==0)!=((word>>5)==expected):raise ValueError('summed facet cell failed exact conditional function graph')
        return dict(coefficients=q,source_facet_ids=chosen,source_facet_denominator=divisor,
            explicit_polynomial_identity=identity,output_can_be_fixed_or_directly_aliased=identity is not None,
            all64Boolean_energies_verified=True,
            exactly_one_correct_output_on_every_care_input=True,coefficient_optimality_NOT_claimed=True)
