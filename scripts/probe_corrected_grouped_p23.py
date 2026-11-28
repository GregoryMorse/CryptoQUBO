"""Retest compact p23 radix splits with exact existential witness selectors.

Every candidate is first proved feasible by copying split digits in the
verified source QUBO. Only then is physical maxQ2 searched. The constant is
not a physical coupling and receives its separate exact anchor bound.
"""
from pathlib import Path
from itertools import product
import argparse,hashlib,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,_zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues,separate,physical_score
from scripts.exactify_fixed_modular_candidate import lazy_fixed_codebook_integer_qubo


def split_options(basis):
    return[(i,a,int(w)-a)for i,w in enumerate(basis)for a in range(1,int(w)//2+1)]


def copy_split(entry,left_split=None,right_split=None):
    L,R=tuple(entry[2]),tuple(entry[3]);mapping=[];left=[];right=[];copies=[]
    at=0
    for basis,split,target in((L,left_split,left),(R,right_split,right)):
        for i,w in enumerate(basis):
            mapping.append(at)
            if split is not None and split[0]==i:
                a,b=split[1:]
                if a<1 or b<1 or a+b!=w:raise ValueError('positive exact radix split required')
                target.extend((a,b));copies.append((at,at+1));at+=2
            else:target.append(w);at+=1
    c,oldlinear,oldpairs=_zero_auxiliary_terms(entry[6],len(L)+len(R))
    linear=[0]*at;pairs={}
    for i,w in enumerate(oldlinear):linear[mapping[i]]+=w
    for(i,j),w in oldpairs.items():pairs[mapping[i],mapping[j]]=w
    for i,j in copies:
        linear[i]+=1;linear[j]+=1;pairs[i,j]=pairs.get((i,j),0)-2
    return tuple(left),tuple(right),tuple(_zero_auxiliary_vector(c,linear,pairs)),mapping,copies


def candidate_bank(entry):
    A=split_options(entry[2]);B=split_options(entry[3]);specs=[*( (a,None)for a in A),*( (None,b)for b in B),*product(A,B)]
    specs.sort(key=lambda s:(sum(v is not None for v in s),
        sum(abs(v[1]-v[2])for v in s if v is not None),repr(s)))
    seen=set();result=[]
    for a,b in specs:
        L,R,q,mapping,copies=copy_split(entry,a,b);key=min((tuple(sorted(L)),tuple(sorted(R))),(tuple(sorted(R)),tuple(sorted(L))))
        if key in seen:continue
        seen.add(key);result.append(dict(left_split=a,right_split=b,L=L,R=R,q=q,mapping=mapping,copies=copies))
    return result


def run(catalog,output,seconds=120):
    if output.exists():raise ValueError('fresh corrected group-search report required')
    began=time.monotonic();entry=load_modular_cache(catalog)[23,1,False]
    if entry[7]or len(entry[2])+len(entry[3])!=10:raise ValueError('reviewed ten-variable p23source required')
    sourcebad,sourceaudit=separate(entry[6],side_residues(entry[2],23),side_residues(entry[3],23),23,1,exact=True)
    if sourcebad or sourceaudit['status']!='verified':raise ValueError('source failed complete cube audit')
    bank=candidate_bank(entry);records=[];hits=[]
    report=dict(format='cryptoqubo.corrected-existential-groups-p23.v1',status='running',
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        exactifier_sha256=hashlib.sha256((ROOT/'scripts/exactify_fixed_modular_candidate.py').read_bytes()).hexdigest(),
        source_L=list(entry[2]),source_R=list(entry[3]),source_integer_cube_audit=sourceaudit,
        candidates=len(bank),records=records,integer_candidates=hits,public_catalog_mutated=False,
        group_selector_model='exact indicator OR;no group-energy-sum bound',
        feasibility_before_coefficient_search='source QUBO plus unit COPY penalties,then fresh complete cube audit',
        old_sum_based_negative_results_are_NOT_global_existential_proofs=True,
        full_radix_census_claimed=False)
    for index,row in enumerate(bank):
        remaining=seconds-(time.monotonic()-began)
        if remaining<5:break
        L,R,q=row['L'],row['R'],row['q'];n=len(L)+len(R)
        bad,audit=separate(q,side_residues(L,23),side_residues(R,23),23,1,exact=True)
        if bad or audit['status']!='verified':raise ValueError('split-digit COPY feasibility proof failed exact cube check')
        problem=ExistentialModularMultiplicationProblem(23,1,L,R)
        result=lazy_fixed_codebook_integer_qubo(problem,None,coefficient_bound=2,
            constant_bound=n*(n+1),timeout=min(3,remaining-2),seed=0,threads=1,
            soft_memory_limit_gb=2,initial_rows=512,separation_batch=512,
            candidate_groups=problem.semantic_groups())
        record=dict(index=index,left_basis=L,right_basis=R,variables=n,left_split=row['left_split'],right_split=row['right_split'],
            known_feasible_COPY_coefficients=q,known_feasible_physical_score=list(map(int,physical_score(q))),
            known_feasible_cube_audit=audit,solver_status=result.status,solver_message=result.message,
            physical_coefficient_cap=2,energy_constant_bound=n*(n+1))
        records.append(record)
        if result.status=='sat':
            new=tuple(map(int,result.coefficients));bad,fresh=separate(new,side_residues(L,23),side_residues(R,23),23,1,exact=True)
            if bad or fresh['status']!='verified'or physical_score(new)[0]>2:raise ValueError('candidate failed full integer cap/semantics audit')
            record.update(status='integer_Q2_candidate_NEEDS_independent_replay',coefficients=new,
                physical_score=list(map(int,physical_score(new))),integer_cube_audit=fresh,auxiliary_bits=0)
            hits.append(record)
        report.update(seconds=time.monotonic()-began);atomic_json(output,report)
        print(index,n,result.status,record.get('physical_score'),flush=True)
        if hits:break
    report.update(status='bounded_corrected_grouped_search_complete',seconds=time.monotonic()-began,
        checked_candidates=len(records),all_candidates_visited=len(records)==len(bank))
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=120);a=p.parse_args();run(a.catalog,a.output,a.seconds)
