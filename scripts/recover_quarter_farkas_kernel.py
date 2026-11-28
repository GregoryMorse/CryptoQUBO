"""Exact sparse-support kernel recovery of saved numerical Farkas proposals.

Floating numbers choose a small row support only. The nullspace, signs,
arithmetic labels, zero membership, moment cancellation and positive RHS
are independently checked with integers. Failure is never an UNSAT result.
No active search artifact is overwritten.
"""
from itertools import combinations,product
from math import gcd
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import contracted_case,quarter_code_fibers,complete_arithmetic_fibers,replay_farkas
from scripts.search_dyadic_sat_lp_any import selection_cnf
from scripts.polish_streaming_fixed_leaf import atomic_json


def recover(case,ray,*,maximum_width=20,maximum_support=256):
    from sympy import Matrix
    from sympy.polys.matrices import DomainMatrix
    gap=list(ray['inequality_word_duals']);zero=list(ray['zero_word_duals'])
    n=case['width'];nf=n*(n+1)//2+1
    if (maximum_width not in (20,25) or maximum_support not in (256,384) or not 1<=n<=maximum_width
            or nf>maximum_width*(maximum_width+1)//2+1):
        raise ValueError('finite exact kernel width guard exceeded; widths21..25 require explicit bounded opt-in')
    attempts=[];scale=max(abs(v) for _,v in gap+zero)
    if not scale:
        return None,attempts
    for epsilon in (0,1e-9,1e-7):
        gs=[(w,v) for w,v in gap if abs(v)>epsilon*scale]
        zs=[(w,v) for w,v in zero if abs(v)>epsilon*scale]
        words=[w for w,_ in gs+zs]
        if not 1<=len(words)<=maximum_support:
            attempts.append(dict(epsilon=epsilon,support=len(words),status='support_guard'));continue
        columns=[]
        for word in words:
            if type(word) is not int or not 0<=word<1 << n:
                raise ValueError('exact bounded support words required')
            bits=[word >> i & 1 for i in range(n)]
            columns.append(bits+[bits[i]*bits[j] for i,j in combinations(range(n),2)]+[1])
        before=time.monotonic()
        basis=DomainMatrix.from_Matrix(Matrix(columns).T).nullspace().to_Matrix()
        attempt=dict(epsilon=epsilon,support=len(words),kernel_dimension=basis.rows,
                     kernel_seconds=time.monotonic()-before);attempts.append(attempt)
        if not 1<=basis.rows<=4:
            continue
        vectors=[]
        for i in range(basis.rows):
            row=list(map(int,list(basis.row(i))));divisor=gcd(*map(abs,row))
            vectors.append(tuple(v//divisor for v in row))
        coefficients=[tuple(int(i==j) for j in range(len(vectors))) for i in range(len(vectors))]
        if len(vectors)>1:
            coefficients.extend(c for c in product((-2,-1,0,1,2),repeat=len(vectors)) if any(c))
        for combo in coefficients:
            weights=[sum(c*v[i] for c,v in zip(combo,vectors)) for i in range(len(words))]
            divisor=gcd(*map(abs,weights))
            if not divisor:continue
            weights=[w//divisor for w in weights]
            first=next((v for v in weights[:len(gs)] if v),0)
            if not first:continue
            if first<0:weights=[-v for v in weights]
            if any(v<0 for v in weights[:len(gs)]) or max(abs(v).bit_length() for v in weights)>4096:
                continue
            rhs=0
            for (word,_),weight in zip(gs,weights):
                if not weight:continue
                vals=[(case[side+'_offset']+sum(v*(word >> i & 1) for i,v in enumerate(case[side+'_weights'])))
                      % case['modulus'] for side in ('left','right')]
                rhs+=weight*int(vals[0]*vals[1] % case['modulus']!=1)
            if rhs<=0:continue
            proof=dict(inequality_word_weights=[(int(w),int(v)) for (w,_),v in zip(gs,weights) if v],
                       zero_word_weights=[(int(w),int(v)) for (w,_),v in zip(zs,weights[len(gs):]) if v],
                       positive_rhs=rhs,zero_weighted_moments=True,
                       recovery_method='exact_sparse_support_integer_kernel',support_threshold_proposal=epsilon)
            proof['independent_replay']=replay_farkas(case,proof)
            return proof,attempts
    return None,attempts


def run(input_path,output,maximum=8):
    from scripts.search_quarter_fiber_cube_benders import verify_cut
    if not 1<=maximum<=32:raise ValueError('finite32-ray maximum required')
    saved=json.loads(input_path.read_text());base=contracted_case(source=saved['source'])
    if saved.get('state_group_order',4)==8:
        from scripts.eighth_state_geometry import eighth_code_fibers
        case,groups=eighth_code_fibers(base,tuple(saved['digits']),affine_phase=saved['phase'])
    else:
        case,groups=quarter_code_fibers(base,tuple(saved['digits']),affine_phase=saved['phase'])
    if saved.get('complete_arithmetic_fibers_released'):
        groups=complete_arithmetic_fibers(case)
    variables,_=selection_cnf(groups)
    result=dict(saved);result['exact_cuts']=list(saved['exact_cuts'])
    result.update(status='unresolved',stop_reason='offline_exact_kernel_recovery_not_a_new_search',terminal_RUP=[],
                  kernel_recovery_records=[],kernel_recovered_proofs=0,source_snapshot=str(input_path))
    started=time.monotonic()
    for index,entry in enumerate(saved.get('exploratory_numeric_negative_exclusions',[])[:maximum]):
        trial=entry['numeric_trial'];ray=trial.get('unrecovered_numeric_Farkas_ray')
        if not ray:continue
        current=dict(case,selected=tuple(trial['required_zero_words']))
        proof,attempts=recover(current,ray)
        result['kernel_recovery_records'].append(dict(exclusion_index=index,attempts=attempts,proof=proof))
        if proof is not None:
            # A seed importer recomputes its selector clause in the target
            # fiber geometry; a saved floating ray is NEVER itself a cut.
            clause=sorted({-variables[w] for w,_ in proof['zero_word_weights']})
            verify_cut(case,groups,variables,proof,clause)
            result['exact_cuts'].append(dict(kind='Farkas_exact_kernel',proof=proof,clause=clause))
            result['kernel_recovered_proofs']+=1
        result['kernel_seconds']=time.monotonic()-started
        atomic_json(output,result)
        print(dict(ray=index,recovered=proof is not None,kernel_seconds=result['kernel_seconds'],attempts=attempts),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--maximum',type=int,default=8);a=p.parse_args();run(a.input,a.output,a.maximum)
