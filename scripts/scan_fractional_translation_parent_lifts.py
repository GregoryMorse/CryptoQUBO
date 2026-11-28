"""Solver-free fractional-linear recodings of a verified dyadic parent.

For even C,translate X to X+C and Y to Y/(1+C*Y). This permutes all unit
inverse pairs and keeps the SAME nonnegative quadratic polynomial. Interpolate
the new odd Y labels in the existing Boolean coordinate span modulo M/2.
Only exact successful fits survive;full source-zero orbit coverage is checked.
The free high8-orbit is preserved since every odd square is1mod8. This changes
semantic labels,unlike the same-label decoder freedom ruled out by full rank.
Search the new next-carry quotient for at most3direct AND/majority cells.
"""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import hashlib
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank,gate_coefficients
from scripts.certify_promoted_scalar_monotonicity import profile
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def invert_odd_matrix(matrix,modulus):
    A=np.asarray(matrix,dtype=np.int64).copy();n=len(A);B=np.eye(n,dtype=np.int64)
    if A.shape!=(n,n) or modulus<2 or modulus&(modulus-1):raise ValueError('square matrix and dyadic modulus required')
    A%=modulus
    for j in range(n):
        pivot=next((i for i in range(j,n) if A[i,j]&1),None)
        if pivot is None:raise ValueError('matrix has no odd determinant')
        A[[j,pivot]]=A[[pivot,j]];B[[j,pivot]]=B[[pivot,j]]
        inv=pow(int(A[j,j]),-1,modulus);A[j]=A[j]*inv%modulus;B[j]=B[j]*inv%modulus
        for i in range(n):
            if i!=j:
                factor=int(A[i,j]);A[i]=(A[i]-factor*A[j])%modulus;B[i]=(B[i]-factor*B[j])%modulus
    if np.any(A!=np.eye(n,dtype=np.int64)) or np.any(np.asarray(matrix,dtype=np.int64)@B%modulus!=np.eye(n,dtype=np.int64)):
        raise ValueError('exact modular matrix inverse failed replay')
    return B


def interpolation(base):
    words=base['selected'];n=base['width'];chosen=[];pivots={}
    for index,word in enumerate(words):
        row=1|(word<<1)
        while row:
            p=row.bit_length()-1
            if p in pivots:row^=pivots[p]
            else:pivots[p]=row;chosen.append(index);break
        if len(chosen)==n+1:break
    if len(chosen)!=n+1:raise ValueError('this interpolation lane requires full affine rank overF2')
    A=np.asarray([[1,*(w>>j&1 for j in range(n))] for w in words],dtype=np.int64)
    q=base['modulus']//2;B=invert_odd_matrix(A[chosen],q)
    return A,tuple(chosen),B


def translated_parent(source,base,C,system):
    m=base['modulus'];n=base['width'];H=m//8
    if type(C) is not int or not 0<=C<m or C%2:raise ValueError('canonical even translation required')
    A,chosen,B=system
    x=np.asarray([(base['left_offset']+sum(v*(w>>j&1) for j,v in enumerate(base['left_weights'])))%m for w in base['selected']],dtype=np.int64)
    target=np.asarray([pow((int(v)+C)%m,-1,m) for v in x],dtype=np.int64)
    rhs=(target-1)//2;coeff=B@rhs[list(chosen)]%(m//2)
    if np.any(A@coeff%(m//2)!=rhs):return None
    new=dict(source);left=(base['left_offset']+C)%m;right=int((1+2*coeff[0])%m)
    new['left_offset']=(source['left_offset']+C)%m;new['right_offset']=right
    weights=list(source['right_weights'])
    for axis,value in zip(base['active_source_axes'],coeff[1:]):weights[axis]=int(2*value%m)
    new['right_weights']=tuple(weights)
    child=dict(base,left_offset=left,right_offset=right,right_weights=tuple(int(2*v%m) for v in coeff[1:]))
    child['parent']=dict(base['parent'],source=new)
    covered=set()
    for i,w in enumerate(base['selected']):
        y=(right+sum(v*(w>>j&1) for j,v in enumerate(child['right_weights'])))%m
        if y!=int(target[i]):raise ValueError('fractional interpolation failed exact label replay')
        oldy=(base['right_offset']+sum(v*(w>>j&1) for j,v in enumerate(base['right_weights'])))%m
        for high in range(8):
            xx=(int(x[i])+C-H*high)%m;yy=(y+H*high)%m
            if xx*yy%m!=1 or yy!=pow((int(x[i])-H*high+C)%m,-1,m):
                raise ValueError('fractional map failed source orbit identity')
            if yy!=((oldy+H*high)*pow(1+C*(oldy+H*high),-1,m))%m:
                raise ValueError('fractional-linear and translated-inverse labels differ')
            covered.add((xx,yy))
    if covered!={(a,pow(a,-1,m)) for a in range(1,m,2)}:raise ValueError('translated parent lost a unit pair')
    if any(not a and not b for a,b in zip(new['left_weights'],new['right_weights'])):raise ValueError('recoding created a hidden auxiliary')
    proof=dict(even_translation=C,source_QUBO_unchanged=True,all_source_zero_high_orbit_pairs_checked=len(covered),
        left_rule='X+C',right_rule='Y/(1+C*Y)',same_label_uniqueness_NOT_violated=True)
    new['fractional_translation_proof']=proof;child['parent']['source']=new
    return new,child,proof


def run(sources,parent,output,*,seconds=90,max_cells=3,source_override=None):
    if parent not in (128,256,512,1024,2048,4096) or not 1<=seconds<=120 or not 0<=max_cells<=4:
        raise ValueError('bounded finite fractional parent scan required')
    start=time.monotonic()
    if source_override is None:
        data=json.loads(sources.read_text());source=next(s for s in data['sources'] if s['modulus']==parent)
    else:
        source=source_override
        if source['modulus']!=parent:raise ValueError('constructed source modulus differs from requested parent')
    base=audited_active_core(source);system=interpolation(base);deadline=start+seconds
    records=[];positives=[];report=dict(format='cryptoqubo.fractional-translation-parent-lifts.v1',source=source,
        parent_modulus=parent,status='running',records=records,constructed_lifts=positives,
        explicit_constructed_parent=source_override is not None,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,solver_used=False)
    original=promoted_geometry(base);bank,_=direct_gate_bank(original['columns'],original['span']);items=list(bank.items());pairs={}
    if max_cells>=2:
        for i,(a,_) in enumerate(items):
            for j in range(i+1,len(items)):
                if len(pairs)>=1500000:raise ValueError('bounded direct-cell pair table exceeded')
                pairs.setdefault(a^items[j][0],(i,j))
    cache={};quotients=set();source_ports=2+sum(bool(v) for v in source['left_weights'])+sum(bool(v) for v in source['right_weights'])
    for C in range(0,parent,2):
        if time.monotonic()>=deadline:report['status']='deadline_partial_translation_scan';break
        got=translated_parent(source,base,C,system)
        if got is None:continue
        new,child,proof=got;g=promoted_geometry(child);target=g['span'].reduce(g['carry'])[0];quotients.add(target)
        if target in cache:cells=cache[target]
        else:
            cells=None
            if not target:cells=[]
            elif max_cells>=1 and target in bank:cells=[bank[target]]
            elif max_cells>=2 and target in pairs:cells=[items[i][1] for i in pairs[target]]
            elif max_cells>=3:
                for i,(a,cell) in enumerate(items):
                    pair=pairs.get(target^a)
                    if pair is not None and i not in pair:cells=[cell,*(items[j][1] for j in pair)];break
            if cells is None and max_cells>=4:
                for index,(a,ij) in enumerate(pairs.items()):
                    if index%16384==0 and time.monotonic()>=deadline:break
                    other=pairs.get(target^a)
                    if other is not None and len(set((*ij,*other)))==4:
                        cells=[items[i][1] for i in (*ij,*other)];break
                if time.monotonic()>=deadline:report['status']='deadline_partial_direct_four_cell_search';break
            cache[target]=cells
        necessary=profile(child)
        row=dict(C=C,physical_parent_ports=2+sum(bool(v) for v in new['left_weights'])+sum(bool(v) for v in new['right_weights']),
            one_state_complete_chart_excluded=necessary['fixed_inherited_chart_one_new_half_digit_excluded'],
            direct_cells=None if cells is None else len(cells),proof=proof,
            carry_quotient_SHA256=hashlib.sha256(target.to_bytes((len(g['words'])+7)//8,'little')).hexdigest())
        records.append(row)
        if cells and row['physical_parent_ports']+2+len(cells)>min(44,source_ports+6):
            row['not_exported']='exceeds_original_parent_plus_six_fully_counted_ports'
        elif cells:
            inputs=child['width']+1;k=len(cells);width=inputs+k;q=[0]*(width*(width+1)//2+1)
            for j,cell in enumerate(cells):q=[int(a+b) for a,b in zip(q,gate_coefficients(cell,inputs+j,width))]
            parity=0
            for cell in cells:parity^=cell.column
            care=tuple((w,int(parity>>i&1)) for i,w in enumerate(g['words']))
            gate_sum=[dict(kind=c.kind,inputs=c.inputs) for c in cells]
            record=dict(source=new,input_axes=tuple(range(inputs)),outputs=k,integer_cell=dict(coefficients=tuple(q)),
                parity_by_live_pattern=care,nonnegative_gate_sum=gate_sum)
            built=compile_record(record,exact_local_minimum=True)
            positives.append(dict(C=C,cells=[dict(kind=c.kind,inputs=c.inputs) for c in cells],cell=record,compiled=built))
        if len(records)%16==0:
            report['seconds']=time.monotonic()-start;atomic_json(output,report)
    else:report['status']='complete_all_even_translations'
    report.update(seconds=time.monotonic()-start,admissible_affine_recodings=len(records),translations_tested_through=C,
        direct_pair_table_entries=len(pairs),unique_parent_carry_quotients=len(quotients))
    atomic_json(output,report);print({k:report[k] for k in ('status','admissible_affine_recodings','seconds')},'lifts',len(positives),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);parents=p.add_mutually_exclusive_group(required=True)
    parents.add_argument('--sources',type=Path);parents.add_argument('--seed',type=Path)
    p.add_argument('--seed-C',type=int,default=0)
    p.add_argument('--parent',type=int);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--max-cells',type=int,default=4)
    a=p.parse_args()
    if a.seed:
        d=json.loads(a.seed.read_text());row=next(x for x in d['constructed_lifts'] if x['C']==a.seed_C)
        source=compile_record(row['cell'],exact_local_minimum=True)['shared_leaf']
        if a.parent is not None and a.parent!=source['modulus']:raise ValueError('seed child modulus mismatch')
        result=run(None,source['modulus'],a.output,seconds=a.seconds,max_cells=a.max_cells,source_override=source)
        result.update(root_seed=a.seed.as_posix(),root_seed_C=a.seed_C);atomic_json(a.output,result)
    else:
        if a.parent is None:p.error('--parent is required for a source bundle')
        run(a.sources,a.parent,a.output,seconds=a.seconds,max_cells=a.max_cells)
