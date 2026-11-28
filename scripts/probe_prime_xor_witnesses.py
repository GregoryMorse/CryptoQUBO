"""Try unrestricted quadratic separators for truly smaller prime XOR decoders."""
from itertools import combinations
from pathlib import Path
import argparse,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.quotient_witness_separator import search
from compiler.xor_fiber_energy import project_words
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_xor_fiber_energy import project_readout


def run(output,moduli,seconds=50,per_case=2):
    if output.exists() or not 1<=seconds<=120 or not .1<=per_case<=6:raise ValueError('bounded fresh prime run required')
    validate_current_catalog();start=time.monotonic();seen=set()
    report=dict(status='running',source_catalog_sha256=EXPECTED,records=[],verified_candidates=[])
    for m in moduli:
        if time.monotonic()-start>=seconds:break
        parent=compile_shared_inverse_leaf(m);n=parent['variables'];zeros=parent['verification']['all_zero_words']
        record=dict(modulus=m,parent_variables=n,affine_rejected=0,scope_count=0,duplicate=0,separators=[])
        report['records'].append(record)
        for combo in (axes for k in (2,3) for axes in combinations(range(n),k)):
            if time.monotonic()-start>=seconds:break
            direction=sum(1<<i for i in combo)
            for pivot in combo:
                proof=dict(direction=direction,pivot=pivot,retained_axes=[i for i in range(n) if i!=pivot],coefficients=None)
                record['scope_count']+=1
                child=project_readout(parent,direction,proof,whole_cube=False)
                if child is None:record['affine_rejected']+=1;continue
                if child['auxiliary_bits']:continue
                key=(m,child['left_offset'],tuple(child['left_weights']),child['right_offset'],tuple(child['right_weights']))
                if key in seen:record['duplicate']+=1;continue
                seen.add(key)
                seed=project_words(zeros,direction,n,pivot=pivot)
                result=search(child,seed,seconds=min(per_case,max(.05,seconds-(time.monotonic()-start))),max_charts=45,
                              seed_limit=2048)
                record['separators'].append(dict(direction=direction,pivot=pivot,left_offset=child['left_offset'],
                    right_offset=child['right_offset'],left_weights=child['left_weights'],right_weights=child['right_weights'],**result))
                if result['status']=='integer_verified_separator':
                    child.update(coefficients=list(result['coefficients']),construction_type='relabelled_prime_xor_witness_separator')
                    child['verification'],child['independent_scalar_audit']=audit(child)
                    if shared_leaf_rank(child)<shared_leaf_rank(parent):
                        path=output.parent/f'prime_xor_m{m}_{direction}_{pivot}.json';atomic_json(path,child)
                        report['verified_candidates'].append(dict(path=path.name,modulus=m,variables=n-1,metrics=metrics(child)))
                        print('PRIME_XOR_GAIN',m,n-1,metrics(child),flush=True)
                        break
            if report['verified_candidates'] and report['verified_candidates'][-1]['modulus']==m:break
        record['complete']=time.monotonic()-start<seconds and not (
            report['verified_candidates'] and report['verified_candidates'][-1]['modulus']==m)
        atomic_json(output,report)
        print('PRIME_XOR',m,record['scope_count'],record['affine_rejected'],len(record['separators']),flush=True)
    validate_current_catalog();report.update(status='complete' if len(report['records'])==len(moduli) else 'deadline',seconds=time.monotonic()-start)
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',nargs='+',type=int,default=[29,31,37,43,47,17,19,23,11,13])
    p.add_argument('--seconds',type=float,default=55);p.add_argument('--per-case',type=float,default=2)
    a=p.parse_args();run(a.output.resolve(),a.moduli,a.seconds,a.per_case)
