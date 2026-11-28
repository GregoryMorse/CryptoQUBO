"""Test every coupling and movable witnesses on verified XOR-quotient decoders."""
from collections import Counter
from pathlib import Path
import argparse,hashlib,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.quotient_witness_separator import search
from compiler.xor_fiber_energy import free_high_phase_directions,project_words
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_xor_fiber_energy import project_readout


def run(output,quotients,moduli,seconds,per_case,max_charts,seed_limit=0):
    start=time.monotonic();validate_current_catalog()
    if output.exists() or not 0<per_case<=30 or not 0<seconds<=180:
        raise ValueError('bounded fresh run required')
    source=json.loads(quotients.read_bytes())
    if source['source_catalog_sha256']!=EXPECTED or source['status']!='complete':
        raise ValueError('completed same-epoch quotient run required')
    report=dict(status='running',source_catalog_sha256=EXPECTED,records=[],verified_candidates=[],
                source_quotient_sha256=hashlib.sha256(quotients.read_bytes()).hexdigest(),
                scope='full quadratic on each fixed affine quotient decoder; witness representatives are free')
    seen=set();requested=[]
    for group in source['records']:
        if group['modulus'] not in moduli:continue
        parent=compile_shared_inverse_leaf(group['modulus']);n=parent['variables']
        phase={}
        for d,j,f,l in free_high_phase_directions(parent,support=6):phase.setdefault(d,(j,f,l))
        for r in group['separator_certificates']:
            requested.append((group['modulus'],r['direction'],r['pivot']))
            if time.monotonic()-start>=seconds:continue
            direction,pivot=r['direction'],r['pivot'];shifted=phase.get(direction)
            proof=dict(direction=direction,pivot=pivot,retained_axes=[i for i in range(n) if i!=pivot],coefficients=None)
            child=project_readout(shifted[2] if shifted else parent,direction,proof,whole_cube=True)
            if shifted:child['high_orbit_phase']=dict(phase_axis=shifted[0],energy_free_axis=shifted[1])
            key=(child['modulus'],child['left_offset'],child['right_offset'],tuple(child['left_weights']),tuple(child['right_weights']))
            record=dict(modulus=group['modulus'],direction=direction,pivot=pivot,variables=n-1,
                        decoder={k:child[k] for k in ('left_offset','left_weights','right_offset','right_weights')})
            report['records'].append(record)
            if key in seen:record.update(status='duplicate_decoder',exact_conflicts=[]);continue
            seen.add(key)
            seed=project_words(parent['verification']['all_zero_words'],direction,n,pivot=pivot)
            result=search(child,seed,seconds=min(per_case,max(.05,seconds-(time.monotonic()-start))),
                          max_charts=max_charts,seed_limit=seed_limit)
            record.update(result)
            if result['status']=='integer_verified_separator':
                child.update(coefficients=list(result['coefficients']),construction_type='dynamic_witness_global_xor_separator')
                child['verification'],child['independent_scalar_audit']=audit(child)
                record['verified_metrics']=metrics(child)
                if not child['auxiliary_bits'] and shared_leaf_rank(child)<shared_leaf_rank(parent):
                    path=output.parent/f'global_m{group["modulus"]}_{direction}_{pivot}.json'
                    atomic_json(path,child);report['verified_candidates'].append(dict(path=path.name,modulus=child['modulus'],
                        variables=child['variables'],metrics=metrics(child)))
            atomic_json(output,report)
            print('FLEX_WITNESS',group['modulus'],direction,pivot,result['status'],result.get('charts'),
                  result.get('arithmetic_valid_words'),result.get('singleton_groups'),flush=True)
    validate_current_catalog()
    counts=dict(Counter(r['status'] for r in report['records']))
    report.update(status='complete' if len(report['records'])==len(requested) else 'deadline',seconds=time.monotonic()-start,
                  requested_cases=len(requested),counts=counts)
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--quotients',type=Path,required=True);p.add_argument('--moduli',type=int,nargs='+',default=[512,1024])
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--per-case',type=float,default=4)
    p.add_argument('--max-charts',type=int,default=150);p.add_argument('--seed-limit',type=int,default=0);a=p.parse_args()
    run(a.output.resolve(),a.quotients.resolve(),a.moduli,a.seconds,a.per_case,a.max_charts,a.seed_limit)
