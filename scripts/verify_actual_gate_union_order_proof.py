"""Replay local-gate UNSAT by independent Minisat unit propagation, no solve.

Every added proof clause must follow by reverse unit propagation. Deletions
are ignored, so only already verified consequences can aid propagation.
Also reconstruct the complete physical phase intersection by exact GF(2)
dimension, rather than trusting a saved kernel dimension or SAT status.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_actual_gate_union_code_benders import master_cnf,all_axis_order_filter
from scripts.synthesize_actual_carry_gate_union import run as prepare_union
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.search_relation_code_field_benders import replay_code_cut
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify_rup_by_native_propagation(clauses,lines):
    from pysat.solvers import Solver
    additions=0;deletions=0;empty=False
    with Solver(name='m22',bootstrap_with=clauses) as checker:
        for line in lines:
            tokens=line.strip().split()
            if not tokens or tokens[0]=='c':continue
            if tokens[0]=='d':deletions+=1;continue
            values=list(map(int,tokens))
            if not values or values[-1]!=0 or 0 in values[:-1] or any(abs(v)>4096 for v in values[:-1]):raise ValueError('invalid finite proof clause')
            clause=values[:-1];consistent,_=checker.propagate(assumptions=[-v for v in clause])
            if consistent:raise ValueError('proof addition failed independent reverse unit propagation')
            checker.add_clause(clause);additions+=1;empty|=not clause
    if not empty:raise ValueError('no derived empty clause')
    return dict(independent_RUP_replay=True,backend='Minisat22 unit propagation ONLY;no solve calls',
        addition_steps=additions,ignored_deletions=deletions,derived_empty_clause=True)


def run(source,proof,output):
    started=time.monotonic();saved=json.loads(proof.read_text());subset=tuple(saved['subset'])
    if saved['status']!='solver_reported_UNSAT_local_cube_family_ONLY':raise ValueError('all-axis master UNSAT expected')
    if hashlib.sha256(source.read_bytes()).hexdigest()!=saved['source_sha256']:raise ValueError('source changed')
    prepared=prepare_union(source,output,subset,prepare_only=True);inputs=prepared['inputs'];patterns=prepared['actual_input_patterns']
    if saved['inputs']!=inputs:raise ValueError('aligned exact local input domain required')
    raw=json.loads(source.read_text());N=len(raw['input_words']);n=raw['inputs'];B=np.asarray([[(w>>j)&1 for j in range(n)] for w in raw['input_words']],dtype=np.int8)
    physical=((1<<N)-1,*(bit_column(B[:,j]) for j in range(n)))
    byrow=prepared['actual_input_patterns_by_parent_row'];local=tuple(bit_column([p==j for p in byrow]) for j in patterns)
    intersection=len(BinarySpan(physical).basis)+len(patterns)-len(BinarySpan((*physical,*local)).basis)
    kernel=prepared['physical_parity_kernel'];actual=tuple(bit_column([(k>>p)&1 for p in byrow]) for k in kernel)
    physical_span=BinarySpan(physical)
    if any(physical_span.reduce(k)[0] for k in actual) or len(BinarySpan(actual).basis)!=intersection:raise ValueError('physical phase intersection incomplete')
    cnf,ports,_,_=master_cnf(patterns,prepared['parity_particular'],kernel,2,fix_first=True)
    extra,_,info=all_axis_order_filter(inputs,ports,max(abs(v) for clause in cnf for v in clause),patterns);cnf.extend(extra)
    if info!=saved['necessary_potential_orders_on_all_axes']:raise ValueError('all-axis filter changed')
    X=np.asarray([[p>>j&1 for j in range(inputs)] for p in patterns],dtype=np.int8)
    for cut in saved['cuts']:
        replay_code_cut(X,cut)
        clause=[-v if code>>j&1 else v for i,code in zip(cut['rows'],cut['codes']) for j,v in enumerate(ports[i])]
        if clause!=cut['learned_clause']:raise ValueError('learned code clause changed')
        cnf.append(clause)
    verified=verify_rup_by_native_propagation(cnf,saved['SAT_proof_NOT_independently_replayed'])
    result=dict(format='cryptoqubo.independent-actual-gate-order-UNSAT-audit.v1',
        status='exact_UNSAT_specific_local_two_output_QUBO_family',source_sha256=saved['source_sha256'],proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),
        subset=subset,inputs=inputs,physical_phase_intersection_dimension=intersection,
        complete_physical_phase_family_verified=True,care_patterns=len(patterns),clauses=len(cnf),exact_Farkas_cuts_replayed=len(saved['cuts']),RUP=verified,
        scope='This particular three-gate input union,on its complete actual care domain,ANY two output coordinates and ANY local parity induced by a native affine correction. No coefficient cap. Not a bound on other local forms,radices,larger cells,whole leaves or all-width compilers.',
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--proof',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source,a.proof,a.output)
