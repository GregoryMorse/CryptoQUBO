"""Exact CNF query P>=1 and Q<=0,with independent DRUP verification.

On the complete parent zero graph,the candidate is audited separately.
UNSAT here then proves strict positive integer energy everywhere else.
SAT is an exact counterexample and is exported as a reusable master cut.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.search_retained_geometry_height import timed_solve
from scripts.audit_retained_geometry_height import replay_proof
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.polish_streaming_fixed_leaf import atomic_json


def build_gap_cnf(P,Q,n):
    if not 1<=n<=44 or len(P)!=len(Q)or len(P)!=n*(n+1)//2+1 or any(type(v)is not int for v in(*P,*Q))or sum(map(abs,(*P,*Q)))>=1<<40:raise ValueError('bounded exact integer parent/gap quadratics required')
    cnf=WeightedCNF(n,maximum_variables=250000);terms=[j+1 for j in range(n)]
    for k,(i,j)in enumerate(combinations(range(n),2)):
        terms.append(cnf.conjunction(i+1,j+1)if P[n+k]or Q[n+k]else None)
    def at_most(coefficients,bound):
        literals=[];weights=[];rhs=bound-coefficients[-1]
        for literal,coefficient in zip(terms,coefficients[:-1]):
            if not coefficient:continue
            literals.append(literal if coefficient>0 else-literal);weights.append(abs(coefficient))
            if coefficient<0:rhs-=coefficient
        cnf.weighted_at_most(literals,weights,rhs)
    at_most(tuple(-v for v in P),-1);at_most(tuple(Q),0)
    return cnf


def write_cnf(cnf,path):
    with path.open('w')as stream:
        stream.write(f'p cnf {cnf.top} {len(cnf.clauses)}\n')
        for clause in cnf.clauses:stream.write(' '.join(map(str,clause))+' 0\n')
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prove(P,Q,n,output,seconds=45):
    from pysat.solvers import Solver
    started=time.monotonic();output.parent.mkdir(parents=True,exist_ok=True);cnf=build_gap_cnf(P,Q,n)
    digest=write_cnf(cnf,output.with_suffix('.cnf'))
    result=dict(format='cryptoqubo.exact-global-parent-gap.v1',status='global_gap_unresolved_NOT_infeasibility',
                parent_coefficients=list(P),coefficients=list(Q),core_variables=n,CNF_sha256=digest,
                CNF_variables=cnf.top,CNF_clauses=len(cnf.clauses),query='P>=1 AND Q<=0')
    atomic_json(output,result)
    with Solver(name='g4',bootstrap_with=cnf.clauses,with_proof=True)as solver:
        state=timed_solve(solver,seconds)
        if state is True:
            model={abs(v):v>0 for v in solver.get_model()};word=sum(int(model[j+1])<<j for j in range(n))
            p=evaluate(P,word,n);q=evaluate(Q,word,n)
            if p<1 or q>0:raise ValueError('SAT global-gap witness failed scalar integer replay')
            result.update(status='exact_global_gap_counterexample',word=word,parent_energy=p,candidate_energy=q)
        elif state is False:
            lines=solver.get_proof();proof=output.with_suffix('.drup');proof.write_text('\n'.join(lines)+'\n')
            result.update(status='global_parent_gap_UNSAT_RUP_verified',proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),
                          RUP=replay_proof(cnf.clauses,lines,cnf.top),off_parent_domain_integer_gap_at_least=1)
    result['seconds']=time.monotonic()-started;atomic_json(output,result);return result


def verify(report,P,Q,n):
    data=json.loads(report.read_text())
    if(data['status']!='global_parent_gap_UNSAT_RUP_verified'or data['parent_coefficients']!=list(P)
            or data['coefficients']!=list(Q)or data['core_variables']!=n):raise ValueError('complete bound-to-polynomial gap certificate required')
    cnf=build_gap_cnf(P,Q,n);stored=report.with_suffix('.cnf');proof=report.with_suffix('.drup')
    expected=[f'p cnf {cnf.top} {len(cnf.clauses)}',*(' '.join(map(str,c))+' 0'for c in cnf.clauses)]
    if(stored.read_text().splitlines()!=expected or hashlib.sha256(stored.read_bytes()).hexdigest()!=data['CNF_sha256']
            or hashlib.sha256(proof.read_bytes()).hexdigest()!=data['proof_sha256']):raise ValueError('global gap premise or proof changed')
    return replay_proof(cnf.clauses,proof.read_text().splitlines(),cnf.top)


def run(native,parent_ratio,gauge,output,seconds=45):
    saved=json.loads(native.read_text());parent=json.loads(parent_ratio.read_text());components=json.loads(gauge.read_text())
    if output.exists():raise ValueError('fresh immutable global certificate required')
    if saved['component_gauge_sha256']!=hashlib.sha256(gauge.read_bytes()).hexdigest():raise ValueError('native component source differs')
    P=parent['parent_coefficients'];Q=saved['coefficients'];n=saved['core_variables']
    if list(map(sum,zip(*components['queries'][0]['component_coefficients'])))!=P:raise ValueError('parent gap polynomial differs from actual components')
    coordinates=saved['basis_coordinates'];B=saved['basis']
    if [sum(int(z)*int(row[j])for z,row in zip(coordinates,B))for j in range(len(Q))]!=Q:raise ValueError('integer candidate differs from exact zero-basis point')
    result=prove(P,Q,n,output,seconds)
    result.update(native_candidate_sha256=hashlib.sha256(native.read_bytes()).hexdigest(),parent_ratio_sha256=hashlib.sha256(parent_ratio.read_bytes()).hexdigest(),
                  component_gauge_sha256=hashlib.sha256(gauge.read_bytes()).hexdigest(),source_problem_sha256=saved['source_problem_sha256'],carry_sha256=saved['carry_sha256'])
    if result['status']=='exact_global_gap_counterexample':
        word=result['word'];row=[evaluate(tuple(b),word,n)for b in B]
        if sum(int(z)*v for z,v in zip(coordinates,row))!=result['candidate_energy']:raise ValueError('global counterexample basis row differs')
        if any(c['basis_energies']==row for c in saved['near_invalid_cuts']):raise ValueError('global SAT point violates an already enforced exact master cut')
        path=output.with_suffix('.resume.json');result['resume_checkpoint']=path.name;atomic_json(output,result)
        continuation=dict(saved,near_invalid_cuts=[*saved['near_invalid_cuts'],dict(word=word,basis_energies=row,global_counterexample=True)],
                          global_counterexample_report_sha256=hashlib.sha256(output.read_bytes()).hexdigest())
        for key in('coefficients','basis_coordinates','maxQ'):continuation.pop(key,None)
        continuation['status']='native_zero_basis_global_counterexample_checkpoint'
        atomic_json(path,continuation)
    elif result['status']=='global_parent_gap_UNSAT_RUP_verified':
        query=dict(saved['source_query'],coefficients=Q,input_bits=n-1,
                   coefficient_max=max(map(abs,Q)),nonzero_coefficients=sum(v!=0 for v in Q),
                   global_Boolean_energy_lower_bound=sum(min(0,v)for v in Q),
                   sufficient_gap_one_parent_multiplier=1-sum(min(0,v)for v in Q),
                   status='integer_globally_gap_proved_scalar_graph_REQUIRES_native_recompile')
        candidate=dict(format='cryptoqubo.globally-gap-proved-zero-basis-candidate.v1',
                       status='global_gap_proved_REQUIRES_native_COPY_decoder_and_unit_proof',
                       source_problem_sha256=saved['source_problem_sha256'],carry_sha256=saved['carry_sha256'],queries=[query],
                       global_gap_certificate=output.name,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
        path=output.with_suffix('.candidate.json');atomic_json(path,candidate);result['native_recompile_candidate']=path.name
    atomic_json(output,result);print(result['status'],'word',result.get('word'),'CNF vars',result['CNF_variables'],'seconds',result['seconds'],flush=True);return result


def control(output):
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0)
    good=tuple(4*a+b for a,b in zip(P,Q));bad=tuple(3*a+b for a,b in zip(P,Q))
    positive=prove(P,good,3,output.with_suffix('.positive.json'),5);negative=prove(P,bad,3,output.with_suffix('.negative.json'),5)
    if positive['status']!='global_parent_gap_UNSAT_RUP_verified'or negative['status']!='exact_global_gap_counterexample':raise ValueError('global positivity proof/counterexample controls failed')
    verify(output.with_suffix('.positive.json'),P,good,3)
    atomic_json(output,dict(status='global_gap_positive_and_negative_exact_controls_passed'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('native','parent-ratio','gauge'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=45);p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif all((a.native,a.parent_ratio,a.gauge)):run(a.native,a.parent_ratio,a.gauge,a.output,a.seconds)
    else:p.error('native candidate,parent polynomial,and component binding required')
