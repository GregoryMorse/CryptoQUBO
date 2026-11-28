"""Recode selected square witnesses, then solve a NEW energy only for hits.

Unlike fixed-energy recharting, unused redundant source zeros may be lifted.
One representative for every old input is retained, so these are controlled
source-derived transversals, not an exhaustive search of all square charts.
"""
from pathlib import Path
from itertools import product
from math import prod,ceil
import argparse,hashlib,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_square_partition_recharts import fit,partitions
from scripts.rechart_square_auxiliary_signs import source_zeros
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import features,atomic_json,score


def witness_groups(zeros,old_inputs,p):
    groups=[[int(w)for w,x in zip(zeros,old_inputs)if int(x)==value]for value in range(p)]
    if any(not g for g in groups):raise ValueError('source input coverage is incomplete')
    if prod(map(len,groups))>64:raise ValueError('source-derived transversal bound exceeded')
    return groups


def recover_energy(bits,zero_words,alpha,beta,I,O,p,seconds):
    """LP-first full-cube discovery; every integer candidate gets scalar audit."""
    import gurobipy as gp
    from scipy import sparse
    n=bits.shape[1];all_words=np.arange(1<<n,dtype=np.uint64)
    cube,F=features(all_words,n);F=F.astype(np.int64)
    x=(int(alpha[0])+cube[:,I].astype(np.int64)@alpha[1:])%p
    y=(int(beta[0])+cube[:,O].astype(np.int64)@beta[1:])%p
    invalid=x*x%p!=y; zeros=np.asarray(zero_words,dtype=np.int64)
    report=dict(status='LP_started_NOT_QUBO',coefficient_search_used=True)
    began=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model(env=env)as m:
        m.Params.Threads=1;m.Params.SoftMemLimit=2;m.Params.TimeLimit=max(.1,seconds/3)
        m.Params.Method=1;m.Params.FeasibilityTol=1e-9
        q=m.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        t=m.addVar(lb=0);m.addConstr(q<=t);m.addConstr(q>=-t)
        m.addMConstr(sparse.csr_matrix(F),q,'>',invalid.astype(float))
        m.addMConstr(sparse.csr_matrix(F[zeros]),q,'=',np.zeros(len(zeros)))
        m.setObjective(t);m.optimize()
        report.update(LP_solver_status=int(m.Status),LP_seconds=float(m.Runtime))
        if not m.SolCount:return report
        report.update(status='sampled_LP_feasible_NOT_integer_QUBO',LP_maxQ=float(t.X))
        lower=max(1,ceil(float(t.X)-1e-6)); cap=max(8,2**ceil(np.log2(lower)))
        # Feasibility before coefficient bounds. A bounded miss is never UNSAT.
        q.VType=gp.GRB.INTEGER;q.LB=-cap;q.UB=cap;m.setObjective(0)
        m.Params.SolutionLimit=1;m.Params.TimeLimit=max(.1,seconds-(time.monotonic()-began))
        m.optimize();report.update(integer_solver_status=int(m.Status),coefficient_cap=cap)
        if not m.SolCount:return report
        integer=np.rint(q.X).astype(np.int64);energy=F@integer
        if np.any(energy<invalid.astype(int))or np.any(energy[zeros]):
            raise ValueError('integer candidate failed exact original full-cube constraints')
        actual_zeros=np.flatnonzero(energy==0)
        if set(map(int,x[actual_zeros]))!=set(range(p)):
            raise ValueError('new energy lost complete input coverage')
        report.update(status='integer_full_cube_verified_NEEDS_independent_audit',
            coefficients=integer.tolist(),score=list(score(integer)),
            all_zero_words=list(map(int,actual_zeros)),full_cube_assignments=1<<n,
            arithmetic_false_zeros=0,minimum_invalid_energy=int(energy[invalid].min()))
    return report


def run(catalog,output,p,seconds=120):
    if output.exists():raise ValueError('fresh source-bound transversal artifact required')
    began=time.monotonic();entry=load_modular_cache(catalog)[p,-1,True]
    zeros,bits,oldx,flat=source_zeros(entry,p)
    nx=len(entry[2]);ny=len(entry[4]);na=len(entry[7]);n=nx+ny+na
    groups=witness_groups(zeros,oldx,p);choices=list(product(*groups))
    # More input variables usually make labelability easier; test these first.
    sides=sorted(partitions(nx,ny,na,1),key=lambda pair:(-len(pair[0]),pair[0]))
    queries=[];hits=[]
    result=dict(format='cryptoqubo.square-selected-transversal-decoder.v1',
        status='transversal_screen_in_progress',modulus=p,
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        source_variables=n,source_auxiliaries=na,source_complete_zero_words=zeros,
        source_groups=groups,transversal_count=len(choices),partition_count=len(sides),
        queries=queries,candidates=hits,public_catalog_mutated=False,
        original_QUBO_is_NOT_preserved=True,
        scope='One original witness per original input value, all old auxiliary port allocations, at most one old X/Y exchange. Not all transversals or QUBOs.')
    for ci,selected in enumerate(choices):
        selected_bits=((np.asarray(selected,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        for I,O in sides:
            if time.monotonic()-began>seconds:break
            if (1<<len(I))<p or (1<<len(O))<(p+1)//2:continue
            query,found=fit(selected_bits,p,I,O,3)
            query.update(transversal_index=ci)
            # Keep exact certificates, not long lists of rejected root vectors.
            queries.append(query)
            for alpha,beta,x in found:
                if time.monotonic()-began>seconds-5:break
                candidate=dict(variables=n,auxiliary_bits=0,input_axes=list(I),output_axes=list(O),
                    affine_input=list(map(int,alpha)),affine_output=list(map(int,beta)),
                    selected_source_zero_words=list(selected),transversal_index=ci)
                candidate['energy_recovery']=recover_energy(bits,selected,alpha,beta,I,O,p,
                    min(30,max(1,seconds-(time.monotonic()-began))))
                hits.append(candidate)
            result.update(seconds=time.monotonic()-began);atomic_json(output,result)
            if any(c['energy_recovery']['status']=='integer_full_cube_verified_NEEDS_independent_audit'for c in hits):break
        if time.monotonic()-began>seconds or any(c['energy_recovery']['status']=='integer_full_cube_verified_NEEDS_independent_audit'for c in hits):break
    result.update(status='bounded_transversal_decoder_screen_complete',seconds=time.monotonic()-began,
        tested_queries=len(queries),expected_queries=len(choices)*len(sides))
    atomic_json(output,result)
    print(p,len(choices),len(queries),len(hits),[c['energy_recovery']['status']for c in hits],result['seconds'],flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):a.add_argument('--'+name,type=Path,required=True)
    a.add_argument('--modulus',type=int,default=29);a.add_argument('--seconds',type=float,default=120)
    v=a.parse_args();run(v.catalog,v.output,v.modulus,v.seconds)
