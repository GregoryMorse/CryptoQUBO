"""Compare complete root families in arithmetic-prefix rather than chart indices.

Order witnesses by (Y mod(M/8)-1)/2,so child Shannon cofactors use the actual
new arithmetic digit. Recognize inherited functions and comparable parent-root
pairs. Comparable cofactors give a one-Maj/AND/OR functional lift; this does
NOT bound the number of retained states or prove a compact QUBO recurrence.
"""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def arithmetic_truths(census):
    case=census['case'];H=case['modulus']//8;size=H//2;labels={}
    for word in case['selected']:
        y=(case['right_offset']+sum(a*(word>>i&1) for i,a in enumerate(case['right_weights'])))%H
        if not y%2 or (y-1)//2 in labels:raise ValueError('one witness per odd arithmetic prefix required')
        labels[(y-1)//2]=word
    if set(labels)!=set(range(size)):raise ValueError('complete arithmetic prefix coverage required')
    truths=[]
    for c,row in census['root_functions']:
        values=[c+sum(a*(labels[j]>>i&1) for i,a in enumerate(row)) for j in range(size)]
        if any(v not in (0,1) for v in values):raise ValueError('root not Boolean in arithmetic order')
        truths.append(sum(v<<j for j,v in enumerate(values)))
    return tuple(truths),size


def classify_cofactors(parent,child,size):
    mask=(1<<size)-1;lookup={0:dict(constant=0),mask:dict(constant=1)}
    for i,v in enumerate(parent):
        lookup[v]=dict(root=i,complemented=False);lookup[v^mask]=dict(root=i,complemented=True)
    affine=BinarySpan((mask,*parent));pairs={}
    for i,a in enumerate(parent):
        for j in range(i+1,len(parent)):
            derivative=a^parent[j];pairs.setdefault(min(derivative,derivative^mask),[]).append((i,j))
    rows=[];counts=Counter()
    for i,v in enumerate(child):
        first=v&mask;second=v>>size;f=lookup.get(first);g=lookup.get(second)
        if first==second:kind='inherited_parent_root' if f is not None else 'new_low_digit_only_function'
        elif first^second==mask:kind='new_digit_XOR_parent_root' if f is not None else 'new_digit_XOR_nonparent_function'
        elif f is not None and g is not None:
            kind='one_MAJ_comparable_parent_roots' if not(first&~second) or not(second&~first) else 'incomparable_parent_root_cofactors'
        elif f is not None or g is not None:kind='only_one_parent_root_cofactor'
        else:kind='neither_cofactor_in_parent_root_family'
        counts[kind]+=1
        derivative=first^second;quotient='not_one_common_selector_gate_mod_parent_affine';witness=None
        if derivative in (0,mask) and not affine.reduce(first)[0]:quotient='affine_parent_plus_new_digit'
        elif derivative in lookup and not affine.reduce(first)[0]:
            quotient='one_AND_new_digit_parent_root_mod_affine';witness=lookup[derivative]
        else:
            for a,b in pairs.get(min(derivative,derivative^mask),()):
                residual=first^(parent[a]&parent[b]);rem,code=affine.reduce(residual)
                if rem:continue
                phase=int(derivative!=(parent[a]^parent[b]))
                if ((parent[a]|parent[b])^residual^(mask if phase else 0))!=second:
                    raise ValueError('claimed common-selector majority cofactor identity failed')
                quotient='one_MAJ_new_digit_parent_roots_mod_affine';witness=dict(parent_roots=(a,b),
                    affine_parent_mask=code,new_digit_phase=phase);break
        rows.append(dict(child_root=i,kind=kind,zero_cofactor=f,one_cofactor=g,
            zero_cofactor_sha256=hashlib.sha256(str(first).encode()).hexdigest(),
            one_cofactor_sha256=hashlib.sha256(str(second).encode()).hexdigest(),
            derivative_parent_function=lookup.get(derivative),affine_quotient_lift=quotient,quotient_witness=witness,
            zero_le_one=not bool(first&~second),one_le_zero=not bool(second&~first)))
    return rows,dict(counts)


def run(parent_path,child_path,output):
    started=time.monotonic();parent=json.loads(parent_path.read_text());child=json.loads(child_path.read_text())
    if child['case']['modulus']!=2*parent['case']['modulus']:raise ValueError('successive dyadic widths required')
    P,size=arithmetic_truths(parent);C,next_size=arithmetic_truths(child)
    if next_size!=2*size:raise ValueError('child arithmetic prefix width did not increase by one')
    rows,counts=classify_cofactors(P,C,size)
    quotient_counts=dict(Counter(r['affine_quotient_lift']for r in rows))
    result=dict(format='cryptoqubo.complete-root-arithmetic-cofactor-census.v1',status='all_child_root_cofactors_exactly_classified',
        parent_sha256=hashlib.sha256(parent_path.read_bytes()).hexdigest(),child_sha256=hashlib.sha256(child_path.read_bytes()).hexdigest(),
        parent_modulus=parent['case']['modulus'],child_modulus=child['case']['modulus'],parent_roots=len(P),child_roots=len(C),
        arithmetic_prefix_labels_per_parent=size,counts=counts,affine_quotient_lift_counts=quotient_counts,rows=rows,
        labels='Actual odd Y residues modulo M/8,not solver variable indices or primitive-generator offsets',
        functional_one_gate_identity_ONLY_for_comparable_parent_root_cofactors=True,
        affine_quotient_lifts_only_make_parent_XOR_terms_free_for_top_digit_decoder_NOT_general_gate_inputs=True,
        QUBO_state_count_or_uniform_recurrence_proved=False,public_catalog_mutated=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],counts=counts,quotient_counts=quotient_counts,seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('parent','child','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.parent,a.child,a.output)
