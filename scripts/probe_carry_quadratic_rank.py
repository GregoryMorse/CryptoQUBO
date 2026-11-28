"""Rank-directed carry synthesis modulo the exact parent care relations.

Compute the COMPLETE GF2 affine-quadratic relation kernel on the finite
parent care chart. Greedily reduce alternating rank inside the resulting
coset; this heuristic is not a rank lower bound. Each low-rank form supplies
a small rowspace in which root-AND/Maj gate synthesis is finite and cheap.
All identities are replayed as full truth vectors. No QUBO positivity or
uniform-width theorem follows without the separate conditional compiler.
"""
from pathlib import Path
from itertools import combinations
from random import Random
import argparse,hashlib,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_affine_root_product_carry import prepare_inputs,affine_and_penalty,small_sum
from scripts.probe_affine_root_majority_carry import affine_majority_penalty,minimum_activation_phase
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.compile_conditional_promoted_carry import promoted_port_accounting
from scripts.polish_streaming_fixed_leaf import atomic_json


def relation_coset(columns,target):
    basis={};kernel=[]
    for j,column in enumerate(columns):
        value=column;code=1<<j
        while value:
            pivot=value.bit_length()-1
            if pivot not in basis:
                basis[pivot]=(value,code);break
            v,c=basis[pivot];value^=v;code^=c
        if not value:kernel.append(code)
    code=0
    for p in sorted(basis,reverse=True):
        if target>>p&1:
            v,c=basis[p];target^=v;code^=c
    return target,code,kernel,len(basis)


def matrix_rows(code,width):
    rows=[0]*width
    for k,(i,j) in enumerate(combinations(range(width),2)):
        if code>>k&1:rows[i]^=1<<j;rows[j]^=1<<i
    return tuple(rows)


def matrix_code(rows):
    if any(row>>i&1 for i,row in enumerate(rows)) or any((rows[i]>>j&1)!=(rows[j]>>i&1) for i,j in combinations(range(len(rows)),2)):
        raise ValueError('exact alternating binary matrix required')
    return sum((rows[i]>>j&1)<<k for k,(i,j) in enumerate(combinations(range(len(rows)),2)))


def rank(rows):
    basis={}
    for value in rows:
        while value:
            p=value.bit_length()-1
            if p not in basis:basis[p]=value;break
            value^=basis[p]
    return len(basis)


def wedge(a,b,width):
    return sum((((a>>i&1)&(b>>j&1))^((a>>j&1)&(b>>i&1)))<<k
               for k,(i,j) in enumerate(combinations(range(width),2)))


def gate_bank_for_rowspace(rows,roots):
    width=len(rows);raw=BinarySpan(tuple(rows))
    vectors=tuple(raw.basis[p][0] for p in sorted(raw.basis))
    R=BinarySpan(vectors);k=len(vectors)
    exterior=tuple(wedge(a,b,width) for a,b in combinations(vectors,2))
    residual,target=BinarySpan(exterior).reduce(matrix_code(rows))
    if residual:raise ValueError('alternating matrix not in exterior square of its rowspace')
    root_masks=[sum((a&1)<<i for i,a in enumerate(row)) for _,row in roots]
    classes={};inside=[]
    for i,value in enumerate(root_masks):
        remainder,coordinate=R.reduce(value);classes.setdefault(remainder,[]).append((i,coordinate))
        if not remainder:inside.append((i,coordinate))
    bank={}
    def add(kind,indices,a,b):
        value=wedge(a,b,k)
        if not value:return
        cost=sum(abs(v) for i in indices for v in (roots[i][0],*roots[i][1]))
        record=dict(kind=kind,indices=indices,cost=cost)
        if value not in bank or cost<bank[value]['cost']:bank[value]=record
    for (i,a),(j,b) in combinations(inside,2):add('and',(i,j),a,b)
    for group in classes.values():
        for (i,a),(j,b),(t,c) in combinations(group,3):add('majority',(i,j,t),a^b,a^c)
    return bank,target,dict(rank=k,root_coset_groups=len(classes),roots_inside_rowspace=len(inside),
                           gates=len(bank),compressed_quadratic_coefficients=k*(k-1)//2)


def run(reference,geometry,library,output,*,case_index=0,seconds=80,seed=750):
    if not 10<=seconds<=150:raise ValueError('finite rank-search budget required')
    started=time.monotonic();deadline=started+seconds
    source,base,g,roots,root_columns=prepare_inputs(reference,geometry,library,case_index)
    n=len(g['columns']);pairs=tuple(combinations(range(n),2))
    columns=tuple(g['span'].reduce(g['columns'][i]&g['columns'][j])[0] for i,j in pairs)
    residual,particular,kernel,dimension=relation_coset(columns,g['span'].reduce(g['carry'])[0])
    report=dict(format='cryptoqubo.carry-quadratic-rank.v1',status='searching',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),case_index=case_index,
        parent_modulus=base['modulus'],next_modulus=g['modulus'],variables=n,
        quadratic_columns=len(columns),quadratic_quotient_dimension=dimension,kernel_dimension=len(kernel),
        complete_finite_GF2_relation_kernel=True,quadratic_carry_exists=not bool(residual),
        best_rank_found=None,rank_is_upper_bound_NOT_minimum=True,trace=[],gate_attempts=[],
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    if residual:report['status']='exact_carry_outside_parallel_quadratic_span';save();return report
    K=[matrix_rows(code,n) for code in kernel];rng=Random(seed);seen=set();best=None;winner=None;attempts=0
    initial=matrix_rows(particular,n);global_best=initial;global_code=particular
    def score(rows):return rank(rows),sum(v.bit_count() for v in rows)//2
    def try_gate(rows,code):
        nonlocal winner,attempts
        r=rank(rows)
        if r>8 or code in seen:return
        seen.add(code);bank,target,info=gate_bank_for_rowspace(rows,roots)
        # rank6/8 requires at least3/4 rank-two forms in this fixed global
        # polynomial. small_sum also checks smaller combinations exactly.
        cells,decision=small_sum(bank,target,maximum=4,shortlist=1400,deadline=min(deadline,time.monotonic()+2))
        attempts+=1;report['gate_attempts'].append(dict(**info,decision=decision))
        if cells is None:return
        parity=0
        for cell in cells:
            cs=[root_columns[i] for i in cell['indices']]
            parity^=(cs[0]&cs[1]) if cell['kind']=='and' else ((cs[0]&cs[1])^(cs[0]&cs[2])^(cs[1]&cs[2]))
        if g['span'].reduce(g['carry']^parity)[0]:raise ValueError('low-rank gate combination failed full carry truth replay')
        phase=minimum_activation_phase(base,g,g['carry']^parity);k=len(cells);inputs=n;width=n+k
        terms=[];descriptors=[]
        for j,cell in enumerate(cells):
            forms=tuple(roots[i] for i in cell['indices']);kind=cell['kind']
            terms.append(affine_and_penalty(*forms,inputs+j,width) if kind=='and' else affine_majority_penalty(forms,inputs+j,width))
            descriptors.append(dict(kind=kind,forms=forms))
        q=tuple(sum(v) for v in zip(*terms));winner=dict(cells=descriptors,phase=phase,
            port_accounting=promoted_port_accounting(base,phase,k),local_cell_maxQ=max(map(abs,q)),
            identity_is_NOT_yet_a_compiled_leaf=True,
            cell_record=dict(source=source,input_axes=tuple(range(n)),outputs=k,affine_phase=phase,
                integer_cell=dict(coefficients=q),parity_by_live_pattern=tuple((w,parity>>j&1) for j,w in enumerate(g['words']))))
    for restart in range(1000):
        if time.monotonic()>=deadline-1:break
        code=global_code if restart%3==0 else particular
        if restart:
            for index in rng.sample(range(len(kernel)),min(len(kernel),rng.randrange(1,10))):code^=kernel[index]
        rows=matrix_rows(code,n)
        for descent in range(30):
            current=score(rows);chosen=None;order=list(range(len(kernel)));rng.shuffle(order)
            for i in order:
                candidate=tuple(a^b for a,b in zip(rows,K[i]));quality=score(candidate)
                if quality<current:current=quality;chosen=(candidate,code^kernel[i])
                if time.monotonic()>=deadline-1:break
            if chosen is None:break
            rows,code=chosen
            if best is None or current<best:
                best=current;global_best=rows;global_code=code
                report.update(best_rank_found=current[0],best_quadratic_terms=current[1],best_pair_mask=code)
                report['trace'].append(dict(restart=restart,rank=current[0],terms=current[1]))
                save()
            try_gate(rows,code)
            if winner or time.monotonic()>=deadline-1:break
        try_gate(rows,code)
        if winner:break
    code=global_code;truth=0
    for j,column in enumerate(columns):
        if code>>j&1:truth^=column
    if truth!=g['span'].reduce(g['carry'])[0]:raise ValueError('rank heuristic left the exact relation coset')
    report.update(status='exact_rank_directed_carry_identity' if winner else 'finite_rank_search_NOT_infeasibility',
        best_alternating_matrix_rows=global_best,best_pair_mask=global_code,
        best_rank_found=rank(global_best),rank_is_upper_bound_NOT_minimum=True,
        best_form_full_parent_truth_replayed=True,gate_attempt_count=attempts)
    if winner:report.update(winner)
    save();print(dict(status=report['status'],rank=report['best_rank_found'],kernel=len(kernel),
        attempts=attempts,port_accounting=report.get('port_accounting'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','geometry','library','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--case-index',type=int,default=0);p.add_argument('--seconds',type=float,default=80);p.add_argument('--seed',type=int,default=750)
    a=p.parse_args();run(a.reference,a.geometry,a.library,a.output,case_index=a.case_index,seconds=a.seconds,seed=a.seed)
