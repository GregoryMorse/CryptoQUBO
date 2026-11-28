"""Coefficient-free local MAJ counts in an exact characteristic coset.

Every weight-three mask has the globally valid count S=x_i+x_j+x_k.
Enumerate these cheap primitives before integer-searching 2048 parities.
The resulting finite-bank cover is not an arbitrary-circuit optimum.
"""
from itertools import combinations
from compiler.odd_count_characteristic import quotient_code
from compiler.two_count_clique_linearization import pair_rows,clique
from compiler.bounded_syndrome_cover import minimum_cover
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def local_characteristic_majorities(problem,code):
    n=problem['width']
    records=[]
    for axes in combinations(range(n),3):
        mask=sum(1 << i for i in axes)
        if quotient_code(problem,mask)!=code:continue
        f=[0]+[int(i in axes) for i in range(n)]
        records.append(dict(mask=mask,axes=list(axes),form=f,
            global_0_to_3_range_by_three_Boolean_inputs=True))
    return records


def finite_cover(quadratic,width,old,wanted,records):
    rows=pair_rows(quadratic,width)
    labels=[*old,*[clique(rows,r['mask']) for r in records]]
    chosen={}
    for i,v in enumerate(labels):
        if v:chosen.setdefault(v,i)
    labels=list(chosen)
    span=BinarySpan(tuple(labels))
    rem,_=span.reduce(wanted)
    result=dict(bank_unique_nonzero_counts=len(labels),bank_syndrome_rank=len(span.basis),
        old_count_forms=len(old),globally_valid_local_majorities=len(records),
        scope='THISfiniteoldcountbankplusALLphysicalweight3countsinthegivencharacteristiccoset. Notallcountforms/circuits.')
    if rem:
        dual=1 << (rem.bit_length()-1)
        for p in sorted(span.basis):
            if (dual&span.basis[p][0]).bit_count()%2:dual^=1 << p
        if any((dual&v).bit_count()%2 for v in labels) or (dual&wanted).bit_count()%2!=1:
            raise ValueError('finite local-majority bank dual failed exact original replay')
        return dict(result,status='target_OUTSIDE_entire_finite_characteristic_MAJ_bank',dual=dual,selected=None)
    if len(labels)>64:
        return dict(result,status='finite_cover64generator_guard_NOT_exclusion',selected=None)
    coords=BinarySpan(tuple(v[0] for _,v in sorted(span.basis.items())))
    generators=[coords.reduce(v)[1] for v in labels]
    solved=minimum_cover(generators,coords.reduce(wanted)[1])
    word=solved['word']
    selected=None if word is None else [chosen[labels[i]] for i in range(len(labels)) if word >> i & 1]
    if selected is not None:
        value=0
        for i in selected:value^=([*old,*[clique(rows,r['mask']) for r in records]])[i]
        if value!=wanted:raise ValueError('local-majority exact cover lost its original count identity')
    return dict(result,status=solved['status'],minimum=None if word is None else word.bit_count(),selected=selected,
        exact_cover=solved)
