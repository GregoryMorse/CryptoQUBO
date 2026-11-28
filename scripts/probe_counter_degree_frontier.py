"""Decide whether wider affine count cells can help before enumerating them."""
from pathlib import Path
import argparse,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.popcount_quotient_lift import complete_chart
from compiler.carry_degree_quotient import profile
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint


def run(output,moduli,seconds):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh carry-degree experiment required')
    report=dict(status='carry_degree_frontier_running',source_catalog_sha256=EXPECTED,records=[],
        catalog_mutated=False,global_QUBO_lower_bound_claimed=False);started=time.monotonic()
    for m in moduli:
        parent=compile_shared_inverse_leaf(m);zeros,columns,target=complete_chart(parent)
        result=profile(columns,target,len(zeros),seconds=seconds)
        result.update(parent_modulus=m,parent_variables=parent['variables'],parent_fingerprint=inverse_leaf_fingerprint(parent))
        report['records'].append(result);atomic_json(output,report)
        print('CARRY_DEGREE',m,result['status'],result['ranks'],flush=True)
    report.update(status='carry_degree_frontier_finished',seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[1024,2048,4096,8192,16384,32768]);p.add_argument('--seconds',type=float,default=20)
    a=p.parse_args();run(a.output.resolve(),a.moduli,a.seconds)
