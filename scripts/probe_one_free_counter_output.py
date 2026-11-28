"""Replace2..6carry gates by a counter with ONE genuinely free output.

One popcount-quotient bit may already have an exact integer-affine Boolean
lift in the existing inputs. It costs no state ONLY after exact rational
minor recovery and full care replay. The other bit then uses one globally
nonnegative adjacent-root penalty,not a guessed cost annotation.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_counter_carry_windows import prepare_counter_case
from scripts.expand_rank_aligned_root_pool import exact_affine_minor
from compiler.affine_root_counter import binary_counter_columns
from compiler.affine_root_qubo import adjacent_root_penalty,affine_count_gate_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase
from sat_qubo.modular_qubo import qubo_energy


def run(reference,carry,output,*,seconds=80):
    if not 10<=seconds<=120:raise ValueError('bounded10..120second one-free-counter probe required')
    started=time.monotonic();deadline=started+seconds
    ref,old,base,g,items,columns=prepare_counter_case(reference,carry,deadline=deadline);n=len(g['columns'])
    A,rows,N,D=exact_affine_minor(g['words'],n);cache={};fit_count=0;integer_count=0
    def fit(value):
        nonlocal fit_count,integer_count
        if value in cache:return cache[value]
        fit_count+=1;rhs=np.asarray([value>>i&1 for i in rows],dtype=np.int64);raw=N@rhs;answer=None
        if not np.any(raw%D):
            integers=raw//D;integer_count+=1
            truth=np.asarray([value>>i&1 for i in range(len(g['words']))],dtype=np.int64)
            if np.array_equal(A@integers,truth):answer=(int(integers[0]),tuple(map(int,integers[1:])))
        if len(cache)<20000:cache[value]=answer
        return answer
    wanted={}
    for size in range(2,len(columns)+1):
        for group in combinations(range(len(columns)),size):
            value=0
            for i in group:value^=columns[i]
            value=g['span'].reduce(value)[0]
            if value not in wanted or len(group)>len(wanted[value]):wanted[value]=group
    counts={};complete=True;best=None;matches=0;affine_candidates=0
    for size in(4,5,6):
        counts[size]=0
        for indices in combinations(range(len(items)),size):
            counts[size]+=1
            if counts[size]%1024==0 and time.monotonic()>=deadline:complete=False;break
            quotient=binary_counter_columns(items[i][0]for i in indices)
            residues=tuple(g['span'].reduce(v)[0]for v in quotient)
            for free in(0,1):
                new=1-free
                if residues[free]or residues[new]not in wanted:continue
                affine_candidates+=1;form=fit(quotient[free])
                if form is None:continue
                group=wanted[residues[new]];matches+=1
                quality=(-len(group),sum(abs(v)for v in(form[0],*form[1])),indices,free)
                if best is None or quality<best[0]:best=(quality,group,indices,free,form,quotient[new])
        if not complete:break
    result=dict(format='cryptoqubo.one-free-output-counter-window.v1',
        status='no_match_in_this_finite_one_free_counter_family_NOT_general_infeasibility',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        candidate_counts_by_fanin=counts,complete_unphased4to6input_scan_on_existing_root_pool=complete,
        existing_input_roots=len(items),free_bit_GF2_affine_candidates=affine_candidates,
        unique_exact_real_affine_fits=fit_count,integer_minor_solutions=integer_count,verified_counter_replacements=matches,
        exact_minor_rows=rows,exact_minor_inverse_denominator=D,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if best is not None:
        _,group,indices,free,(fc,fr),column=best;retained=[s for i,s in enumerate(old['cells'])if i not in group]
        k=len(retained)+1;width=n+k;terms=[];q=[0]*(width*(width+1)//2+1);parity=column
        for j,cell in enumerate(retained):
            c=sum(v[0]for v in cell['forms']);row=tuple(sum(v[1][i]for v in cell['forms'])for i in range(n))
            terms.append(dict(constant=c,input_coefficients=row,output_coefficient=-2))
            term=affine_count_gate_penalty(cell['forms'],n+j,width);q=[a+b for a,b in zip(q,term)]
        for i,value in enumerate(columns):
            if i not in group:parity^=value
        forms=[items[i][1]for i in indices];free_weight=2 if free==0 else 4;new_weight=4 if free==0 else 2
        c=sum(a for a,_ in forms)-free_weight*fc
        row=tuple(sum(v[i]for _,v in forms)-free_weight*fr[i]for i in range(n))
        terms.append(dict(constant=c,input_coefficients=row,output_coefficient=-new_weight))
        full=(*row,*([0]*(k-1)),-new_weight);term=adjacent_root_penalty(c,full);q=[a+b for a,b in zip(q,term)]
        rem,mask=g['span'].reduce(g['carry']^parity)
        if rem:raise ValueError('one-free counter lost actual full carry identity')
        for j,w in enumerate(g['words']):
            bits=[w>>i&1 for i in range(n)]+[v>>j&1 for i,v in enumerate(columns)if i not in group]+[column>>j&1]
            if qubo_energy(q,bits):raise ValueError('root penalty sum lost actual required care zero')
        phase=tuple(mask>>i&1 for i in range(n+1))
        result.update(status='verified_one_free_counter_carry_REQUIRES_compilation',old_outputs=len(columns),new_outputs=k,
            replaced_gate_indices=group,free_counter_bit=free,free_bit_integer_affine_form=(fc,fr),counter_input_forms=forms,
            cell_record=dict(source=ref['shared_leaf'],input_axes=tuple(range(n)),outputs=k,affine_phase=phase,
                integer_cell=dict(coefficients=q),nonnegative_integer_root_sum=terms,balance_top_phase=True,
                parity_by_live_pattern=tuple((w,parity>>i&1)for i,w in enumerate(g['words']))),
            balanced_port_accounting=balance_promoted_top_phase(base,phase,k))
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','new_outputs','verified_counter_replacements','free_bit_GF2_affine_candidates','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=80);a=p.parse_args();run(a.reference,a.carry,a.output,seconds=a.seconds)
