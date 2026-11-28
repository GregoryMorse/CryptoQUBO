"""Complete integer-affine Boolean roots of tiny AND2/Maj3 graph cells.

Root inputs cost no state only on a certified cell graph. The finite
enumeration is exact:an invertible affine minor determines the unique
possible coefficients for each assignment of its Boolean values.
"""
from functools import lru_cache
from itertools import product


@lru_cache(maxsize=2)
def integer_gate_roots(kind):
    from sympy import Matrix
    if kind not in('and','majority'):raise ValueError('AND2 or Maj3 graph required')
    inputs=2 if kind=='and'else 3;width=inputs+1;rows=[]
    for bits in product((0,1),repeat=inputs):
        out=int(all(bits))if kind=='and'else int(sum(bits)>=2)
        rows.append((1,*bits,out))
    A=Matrix(rows);independent=A.T.rref()[1]
    if len(independent)!=width+1:raise ValueError('full affine rank of tiny graph required')
    inverse=A[list(independent),:].inv();answer=set()
    for labels in product((0,1),repeat=width+1):
        c=inverse*Matrix(labels)
        if any(v.q!=1 for v in c):continue
        values=tuple(int(v)for v in A*c)
        if any(v not in(0,1)for v in values)or len(set(values))==1:continue
        form=tuple(map(int,c));other=(1-form[0],*(-v for v in form[1:]))
        answer.add(min(form,other))
    expected=7 if kind=='and'else 8
    if len(answer)!=expected:raise ValueError('complete tiny-graph integer root count differs')
    return tuple(sorted(answer))


def compose_gate_roots(kind,forms,output,width):
    """Substitute existing affine inputs and an actual counted gate output."""
    forms=tuple((c,tuple(row))for c,row in forms);inputs=2 if kind=='and'else 3
    if(kind not in('and','majority')or len(forms)!=inputs or not 0<=output<width
            or any(len(row)>output or any(type(v)is not int for v in(c,*row))for c,row in forms)):
        raise ValueError('aligned exact affine gate inputs and existing output coordinate required')
    answer=[]
    for coefficients in integer_gate_roots(kind):
        constant=coefficients[0];row=[0]*width
        for a,(c,values)in zip(coefficients[1:-1],forms):
            constant+=a*c
            for i,b in enumerate(values):row[i]+=a*b
        row[output]+=coefficients[-1];answer.append((constant,tuple(row)))
    return tuple(answer)
