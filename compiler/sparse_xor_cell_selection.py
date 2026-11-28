"""Exact sparse coordinates for a finite Boolean cell-syndrome problem.

Choose ORIGINAL independent cell columns, preferring simpler physical-port
products. Reduced echelon vectors can turn one-edge cells into dense codes;
an original-column basis retains their sparsity. Every emitted coordinate
is independently reconstructed before any optimizer sees it.
"""
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def coordinates(values,target,priorities=None):
    values=tuple(values)
    if not values or len(values)>40000 or len(set(values))!=len(values) or any(type(v)is not int or v<=0 or v.bit_length()>8192 for v in values):
        raise ValueError('finite distinct nonzero cell syndromes required')
    if type(target)is not int or target<0 or target.bit_length()>8192:
        raise ValueError('exact target syndrome required')
    if priorities is None:
        priorities=[0]*len(values)
    if len(priorities)!=len(values):
        raise ValueError('aligned basis priorities required')
    order=sorted(range(len(values)),key=lambda i:(priorities[i],i))
    raw=BinarySpan(tuple(values[i] for i in order))
    # A newly inserted independent column has the largest provenance bit
    # in its echelon entry. It never contains a later source column.
    chosen=sorted({order[provenance.bit_length()-1] for _,provenance in raw.basis.values()})
    originals=tuple(values[i] for i in chosen);span=BinarySpan(originals)
    if len(span.basis)!=len(chosen) or len(chosen)!=len(raw.basis):
        raise ValueError('original-column basis is not independent and complete')
    codes=[]
    for v in (*values,target):
        rem,code=span.reduce(v)
        if rem:
            if len(codes)==len(values):
                return None
            raise ValueError('cell disappeared from its own exact span')
        rebuilt=0
        for j,b in enumerate(originals):
            if code>>j&1:
                rebuilt^=b
        if rebuilt!=v:
            raise ValueError('independent original syndrome reconstruction failed')
        codes.append(code)
    rows=[[] for _ in chosen]
    for j,code in enumerate(codes[:-1]):
        while code:
            bit=code&-code;rows[bit.bit_length()-1].append(j);code^=bit
    return dict(basis_indices=chosen,codes=codes[:-1],target=codes[-1],rows=rows,
        rank=len(chosen),nonzeros=sum(map(len,rows)),
        maximum_column_nonzeros=max(map(int.bit_count,codes[:-1]),default=0))
