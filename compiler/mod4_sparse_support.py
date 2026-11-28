"""Exact fixed-support Z4 sparsification by low- and high-plane cosets."""
from compiler.two_bit_tangent_module import add4,neg4
from scripts.probe_carry_quadratic_rank import relation_coset


def words(anchor,kernel):
    """Gray order: each next family member differs by one kernel row."""
    yield anchor
    v=anchor
    for k in range(1,1<<len(kernel)):
        j=(k&-k).bit_length()-1;v^=kernel[j]
        yield v


class SparseSupport:
    def __init__(self,free,cols):
        if not 1<=len(cols)<=20:raise ValueError('bounded fixed weighted support required')
        self.reduce,self.even=free.quotient();self.cols=tuple(cols)
        self.low=tuple(self.reduce(v)[0] for v in cols)
        self.high=tuple(self.even(v[0]) for v in cols)

    def kernel(self,maximum=4096):
        """All exact zero relations of this bounded support, as digit planes."""
        _,_,K,_=relation_coset(self.low,0); result=[]
        for odd in words(0,K):
            rest=(0,0)
            for i,c in enumerate(self.cols):
                if odd>>i&1:rest=add4(rest,neg4(c))
            lo,h=self.reduce(rest)
            if lo:raise AssertionError('kernel low plane did not vanish')
            tail,u,F,_=relation_coset(self.high,h)
            if tail:continue
            if len(result)+(1<<len(F))>maximum:raise ValueError('fixed-support kernel guard')
            result.extend((odd,v) for v in words(u,F))
        return result

    def solve(self,target,*,maximum_choices=400000):
        residual,z,K,_=relation_coset(self.low,self.reduce(target)[0]); examined=0
        if residual:return None,dict(complete=True,choices=0)
        best=None;weight=len(self.cols)+1
        for odd in words(z,K):
            if examined>=maximum_choices:break
            if odd.bit_count()>=weight:continue
            rest=target;p=odd
            while p:
                j=(p&-p).bit_length()-1;p^=1<<j;rest=add4(rest,neg4(self.cols[j]))
            lo,high=self.reduce(rest)
            if lo:raise AssertionError('selected low coset retained a low residual')
            tail,u,F,_=relation_coset(self.high,high)
            if tail:
                examined+=1;continue
            for even in words(u,F):
                if examined>=maximum_choices:break
                examined+=1
                v=odd.bit_count()+(even&~odd).bit_count()
                if v<weight:best=(odd,even);weight=v
            if not weight:break
        if best is None:return None,dict(complete=examined<maximum_choices,choices=examined)
        return tuple((best[0]>>i&1)+2*(best[1]>>i&1) for i in range(len(self.cols))),dict(
            complete=examined<maximum_choices,choices=examined,minimum_count=weight)
