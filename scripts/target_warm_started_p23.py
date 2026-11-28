"""Calibrated full-cube exact-group coefficient minimization on p23 splits."""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import AffineModularMultiplicationProblem,ExistentialModularMultiplicationProblem
from scripts.probe_corrected_grouped_p23 import candidate_bank
from scripts.exactify_fixed_modular_candidate import lazy_fixed_codebook_integer_qubo
from scripts.polish_streaming_fixed_leaf import atomic_json,physical_score
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def run(catalog,affine_source,output,index=None,seconds=18):
    if output.exists():raise ValueError('fresh source-bound target output required')
    began=time.monotonic()
    if index is None:
        record=next(r for r in json.loads(affine_source.read_bytes())['entries']if r['modulus']==23)
        record=dict(record);q=tuple(record['coefficients']);bound=2
        source_audit=verify_affine_leaf(record)
        problem=AffineModularMultiplicationProblem(23,1,record['left_offset'],tuple(record['left_basis']),
            record['right_offset'],tuple(record['right_basis']))
        source_hash=hashlib.sha256(affine_source.read_bytes()).hexdigest()
        minimizing=False
    else:
        entry=load_modular_cache(catalog)[23,1,False];bank=candidate_bank(entry)
        chosen=bank[index];q=chosen['q'];bound=physical_score(q)[0]
        record=dict(status='sat',mode='product',modulus=23,target=1,
            left_basis=list(chosen['L']),right_basis=list(chosen['R']),left_offset=0,right_offset=0,
            auxiliary_bits=0,coefficients=list(q),split_provenance={k:chosen[k]for k in('left_split','right_split','mapping','copies')})
        source_audit=verify_affine_leaf(record)
        problem=ExistentialModularMultiplicationProblem(23,1,chosen['L'],chosen['R'])
        source_hash=hashlib.sha256(catalog.read_bytes()).hexdigest();minimizing=True
    n=problem.n
    result=lazy_fixed_codebook_integer_qubo(problem,None,coefficient_bound=bound,
        constant_bound=bound*n*(n+1)//2,timeout=seconds,seed=0,threads=1,soft_memory_limit_gb=2,
        initial_rows=1<<n,separation_batch=512,candidate_groups=problem.semantic_groups(),
        initial_coefficients=tuple(map(int,q)),minimize_max_coefficient=minimizing)
    report=dict(format='cryptoqubo.warm-full-cube-p23-target.v1',mode='known_affine_control'if index is None else'COPY_split_optimization',
        candidate_index=index,source_sha256=source_hash,source_record=record,source_integer_audit=source_audit,
        physical_coefficient_upper_bound=bound,energy_constant_bound=bound*n*(n+1)//2,
        exact_all_representative_selection=True,all_cube_inequalities_loaded_before_solve=True,
        complete_verified_coefficient_and_selector_start=True,solver_status=result.status,solver_message=result.message,
        production_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if result.coefficients:
        candidate=dict(record,coefficients=list(map(int,result.coefficients)))
        audit=verify_affine_leaf(candidate)
        report.update(candidate_record=candidate,candidate_integer_audit=audit,
            old_physical_score=list(map(int,physical_score(q))),
            new_physical_score=list(map(int,physical_score(result.coefficients))),
            new_raw_maximum=max(map(abs,result.coefficients)),
            strict_physical_Q2=max(map(abs,result.coefficients[:-1]))<=2,
            strict_raw_Q2=max(map(abs,result.coefficients))<=2)
        if index is None and max(map(abs,result.coefficients[:-1]))>2:raise ValueError('known Q2control lost its cap')
    elif index is None:raise ValueError('known verified affine Q2warm start not reproduced')
    report['seconds']=time.monotonic()-began;atomic_json(output,report)
    print(index,report['solver_status'],report.get('new_physical_score'),report.get('new_raw_maximum'),report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','affine-source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--index',type=int);p.add_argument('--seconds',type=float,default=18);a=p.parse_args()
    run(a.catalog,a.affine_source,a.output,a.index,a.seconds)
