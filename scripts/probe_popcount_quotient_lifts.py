"""Bounded complete-care two-output technology lift portfolio, no solvers."""
from pathlib import Path
import argparse,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.popcount_quotient_lift import recognize
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output,moduli,seconds,fanin=4):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh quotient-lift portfolio required')
    path=ROOT/'sat_qubo/data/qubo_popcount_relation_cells.json';library=json.loads(path.read_bytes())
    started=time.monotonic();report=dict(status='two_output_quotient_lift_portfolio_running',records=[],
        source_catalog_sha256=EXPECTED,technology_catalog_sha256=sha(path),verified_candidates=[],
        catalog_mutated=False,uniform_linear_recurrence_proved=False)
    for modulus in moduli:
        parent=compile_shared_inverse_leaf(modulus)
        result=recognize(parent,library,seconds=seconds,fanin=fanin);child=result.pop('candidate')
        if child is not None:
            point=output.parent/f'private_lift_{2*modulus}.json';atomic_json(point,child)
            try:baseline=compile_shared_inverse_leaf(2*modulus)
            except ValueError:baseline=None
            gain=baseline is None or shared_leaf_rank(child)<shared_leaf_rank(baseline)
            result.update(candidate_path=point.relative_to(ROOT).as_posix(),candidate_fingerprint=inverse_leaf_fingerprint(child),
                improves_current_catalog=gain,independent_admission_STILL_required=True)
            if gain:report['verified_candidates'].append(dict(modulus=2*modulus,path=point.relative_to(ROOT).as_posix(),
                variables=child['variables'],metrics=metrics(child),fingerprint=inverse_leaf_fingerprint(child)))
        report['records'].append(result);atomic_json(output,report)
        print('QUOTIENT_LIFT',modulus,result['status'],result['windows_tested'],result.get('candidate_metrics'),flush=True)
    report.update(status='two_output_quotient_lift_portfolio_finished',seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[1024,2048,4096,8192,16384,32768])
    p.add_argument('--seconds',type=float,default=35);p.add_argument('--fanin',type=int,choices=(4,5,6,7),default=4)
    a=p.parse_args();run(a.output.resolve(),a.moduli,a.seconds,a.fanin)
