"""Source-verified geometry and reconstruction for a block-two rewrite."""
from dataclasses import dataclass

import numpy as np

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.two_bit_tangent_lift import construct,verify
from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4,planes,tangent4
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics,shared_leaf_rank


def digits(w,j):return (w[0]>>j&1)+2*(w[1]>>j&1)


def times4(w,k):
    if k==0:return ZERO
    if k==1:return w
    if k==2:return 0,w[0]
    if k==3:return neg4(w)
    raise ValueError('one mod-four digit required')


@dataclass(frozen=True)
class Atom:
    axes:tuple
    mask:int
    offset:int
    bits:int

    def spec(self,k):return dict(axes=list(self.axes),mask=self.mask,offset=self.offset,weight=k)


class Context:
    def __init__(self,source):
        old=source['affine_port_lift'];self.parent=parent=old['parent'];self.M=m=parent['modulus'];self.d=d=parent['variables']
        if source['modulus']!=4*m or m!=32768 or not 1<=d<=40:raise ValueError('the bounded block-two frontier required')
        chart=dict(certified_chart(parent),modulus=m)
        self.B=B=chart['B'];self.ordinary=[(1<<len(B))-1,*map(pack,B.T)]
        self.base=Mod4Basis();self.tags=[]; self.columns=[]; self.kernels={}
        L,R=chart['L'],chart['R'];self.target=planes(-L*((L*R-1)//m)%4)
        for i,v in enumerate(self.ordinary):self.install((v,0),('affine',i))
        for k in range(8,15):
            D=1<<k;cols,_,K=tangent4(chart,D,with_kernel=True);self.kernels[D]=K
            for i,v in enumerate(cols):self.install(v,('translation',D,i))
        self.incumbent=tuple((self.atom(tuple(a['axes']),a['mask'],a['offset']),a['weight']) for a in old['spec']['cells'])
        if self.base.solve(self.residual(self.incumbent))[0]!=ZERO:
            raise ValueError('source correction fails the original free-block equations')

    def install(self,v,tag):
        self.base.insert(v);self.tags.append(tag);self.columns.append(v)

    def atom(self,axes,mask,offset):
        sums=(self.B[:,axes]^[(mask>>i)&1 for i in range(len(axes))]).sum(axis=1)-offset
        if np.any((sums<0)|(sums>3)):raise ValueError('count lost its full parent range')
        return Atom(axes,mask,offset,pack(sums//2))

    def residual(self,items):
        carry=self.target
        for a,k in items:carry=add4(carry,neg4(times4((a.bits,0),k)))
        return carry

    def rebuild(self,items):
        items=list(items);res,w=self.base.solve(self.residual(items))
        if res!=ZERO or w is None:raise AssertionError('proposed block rewrite failed exact ring replay')
        d,m=self.d,self.M;phase=[0]*(d+1);tr={D:[0]*(2*(d+1)) for D in self.kernels}
        for j,tag in enumerate(self.tags):
            k=digits(w,j)
            if not k:continue
            if tag[0]=='affine':phase[tag[1]]=(phase[tag[1]]+k)%4
            elif tag[0]=='twice':
                i=tag[1];a,p=items[i];items[i]=(a,(p+2*k)%4)
            else:
                _,D,col=tag
                tr[D]=[(a-k*int(b))%(4*(m//D)) for a,b in zip(tr[D],self.kernels[D][:,col])]
        spec=dict(phase=phase,cells=[a.spec(k) for a,k in items if k],
            translations=[dict(D=D,left=v[:d+1],right=v[d+1:]) for D,v in tr.items() if any(v)])
        block=construct(self.parent,spec);p=verify(block);block['metrics']=metrics(block)
        block['verification']={k:v for k,v in p.items() if k!='all_zero_words'}
        return dict(rank=shared_leaf_rank(block),certificate=block)

    def report(self):
        return dict(status='running',modulus=self.M,next_modulus=4*self.M,parent_variables=self.d,
            parent_fingerprint=inverse_leaf_fingerprint(self.parent),attempts=[],best=None)
