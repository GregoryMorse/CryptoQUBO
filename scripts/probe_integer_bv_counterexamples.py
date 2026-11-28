"""Diagnostic bit-vector adversary for integer modular inverse QUBOs.

SAT counterexamples are independently evaluated with Python integers.
Solver UNSAT is recorded only as a diagnostic, never as a publication gate:
no external proof checker is wired here. Full positive audits remain needed.
The signed energy width is chosen from the absolute coefficient sum so
neither the final integer energy nor any subset sum can overflow.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def scalar_counterexample(case,q,word):
    n=case['width'];bits=tuple(word>>i&1 for i in range(n));m=case['modulus']
    energy=int(q[-1])+sum(int(v)*b for v,b in zip(q[:n],bits))
    energy+=sum(int(v)*bits[i]*bits[j] for (i,j),v in zip(combinations(range(n),2),q[n:-1]))
    left=(case['left_offset']+sum(int(v)*b for v,b in zip(case['left_weights'],bits)))%m
    right=(case['right_offset']+sum(int(v)*b for v,b in zip(case['right_weights'],bits)))%m
    return dict(word=int(word),energy=energy,left=int(left),right=int(right),
        required_gap=int(left*right%m!=1),violated=energy<int(left*right%m!=1))


def find_counterexample(case,q,seconds=12):
    import z3
    n=case['width'];m=case['modulus']
    if (type(n) is not int or not 1<=n<=40 or m<2 or m>65536 or m&(m-1) or
        len(q)!=n*(n+1)//2+1 or any(type(v) is not int for v in q) or
        sum(map(abs,q))>=2**40 or not 0<seconds<=20):
        raise ValueError('bounded integer dyadic counterexample problem required')
    for side in ('left','right'):
        weights=case[side+'_weights']
        if len(weights)!=n or any(type(w) is not int or not 0<=w<m for w in weights) or not 0<=case[side+'_offset']<m:
            raise ValueError('exact canonical arithmetic decoder required')
    start=time.monotonic();bits=[z3.Bool(f'x{i}') for i in range(n)]
    energy_width=max(2,sum(map(abs,q)).bit_length()+1);residue_width=m.bit_length()-1
    def total(terms,width):
        terms=list(terms)
        if not terms:return z3.BitVecVal(0,width)
        while len(terms)>1:
            terms=[terms[i]+terms[i+1] if i+1<len(terms) else terms[i] for i in range(0,len(terms),2)]
        return terms[0]
    terms=[z3.BitVecVal(q[-1],energy_width)]
    terms.extend(z3.If(bits[i],z3.BitVecVal(v,energy_width),z3.BitVecVal(0,energy_width)) for i,v in enumerate(q[:n]) if v)
    terms.extend(z3.If(z3.And(bits[i],bits[j]),z3.BitVecVal(v,energy_width),z3.BitVecVal(0,energy_width))
        for (i,j),v in zip(combinations(range(n),2),q[n:-1]) if v)
    energy=total(terms,energy_width);operands=[]
    for side in ('left','right'):
        operands.append(total([z3.BitVecVal(case[side+'_offset'],residue_width),
            *(z3.If(bit,z3.BitVecVal(w,residue_width),z3.BitVecVal(0,residue_width))
                for bit,w in zip(bits,case[side+'_weights']) if w)],residue_width))
    solver=z3.SolverFor('QF_BV');solver.set(timeout=max(1,int(seconds*1000)))
    descriptions=solver.param_descrs()
    if 'max_memory' in {str(descriptions.get_name(i)) for i in range(descriptions.size())}:solver.set(max_memory=512)
    solver.add(z3.Or(energy<0,z3.And(energy==0,operands[0]*operands[1]!=z3.BitVecVal(1,residue_width))))
    status=solver.check();counterexample=None
    if status==z3.sat:
        model=solver.model();word=sum(int(z3.is_true(model.eval(bit,model_completion=True)))<<i for i,bit in enumerate(bits))
        counterexample=scalar_counterexample(case,q,word)
        if not counterexample['violated'] or model.eval(energy).as_signed_long()!=counterexample['energy']:
            raise AssertionError('bit-vector witness failed independent integer replay')
    return dict(status=str(status),counterexample=counterexample,
        reason_unknown=solver.reason_unknown() if status==z3.unknown else None,
        seconds=time.monotonic()-start,energy_width=energy_width,
        exact_signed_sum_no_overflow_bound=sum(map(abs,q)),residue_width=residue_width,
        external_UNSAT_proof_verified=False,positive_QUBO_certificate=False)


def run(output,seconds=12):
    from scripts.search_offset_routed_inverse_leaf import offset_geometry
    tests=[]
    for m in (2048,4096):
        if m==2048:
            saved=json.loads((ROOT/'research_results/compact_campaign_20261001/round411/two_hop2048.json').read_text())
            case=offset_geometry(m,extra_coordinates='first');q=list(map(int,saved['best_core_coefficients']))
            if tuple(saved['seed_core_coefficients'])!=tuple(case['seed']):raise AssertionError('known2048 geometry changed')
        else:
            case=offset_geometry(m,frontier=True);q=list(map(int,case['seed']))
        for mutation in (False,True):
            point=q.copy()
            if mutation:point[-1]-=1
            result=find_counterexample(case,point,seconds)
            if not mutation and result['status']=='sat':raise AssertionError('known positive rejected')
            tests.append(dict(modulus=m,core_variables=case['width'],constant_minus1=mutation,**result))
            print(dict(modulus=m,mutation=mutation,status=result['status'],seconds=result['seconds']),flush=True)
            atomic_json(output,dict(format='cryptoqubo.integer-bv-counterexample-probe.v1',tests=tests,
                public_catalog_mutated=False,external_UNSAT_proof_verified=False,uniform_linear_recurrence_proved=False))
    return tests


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=12);a=p.parse_args();run(a.output,a.seconds)
