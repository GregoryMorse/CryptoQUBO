"""Try solver-free energy decimation with exact affine operand readout recovery.

Local energy elimination alone is NOT arithmetic compression. Both original
decoded labels must be recovered over Z/2^r on every projected source zero,
then the emitted integer QUBO must pass independent complete cube audits.
"""
from pathlib import Path
import argparse
import copy
import json
import math
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.exact_local_min_projection import eliminate
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh analytic energy/readout experiment required')
    saved=json.loads(SHARED_CATALOG.read_bytes());started=time.monotonic();deadline=started+70
    report=dict(status='semantic_local_elimination_running',source_catalog_sha256=EXPECTED,
        records=[],verified_candidates=[],coefficient_solver_used=False,catalog_mutated=False,
        scope='Only exact minimum projection of these CURRENT energy polynomials, preserving current arithmetic labels. '
              'Failure is not a lower bound on other coordinates or separators.')
    parents=[p for p in saved['entries']if p['modulus']&(p['modulus']-1)==0 and 4<=p['variables']<=20]
    parents.sort(key=lambda p:(-p['variables'],p['modulus']))
    for parent in parents:
        if deadline-time.monotonic()<3:break
        parent=copy.deepcopy(parent);parent['verification'],parent['independent_scalar_audit']=audit(parent)
        n,m=parent['variables'],parent['modulus'];_,_,pairs=_zero_auxiliary_terms(parent['coefficients'],n)
        source_words=parent['verification']['all_zero_words']
        for axis in range(n):
            if deadline-time.monotonic()<2:break
            degree=sum(bool(v)and axis in ij for ij,v in pairs.items())
            if degree>6:continue
            projection=eliminate(parent['coefficients'],n,axis)
            row=dict(modulus=m,source_variables=n,parent_fingerprint=inverse_leaf_fingerprint(parent),
                     axis=axis,degree=degree,local_projection=projection)
            report['records'].append(row)
            if projection['coefficients']is None:continue
            kept=projection['retained_source_coordinates'];labels={};collision=False
            for word in source_words:
                new=sum((word>>i&1)<<j for j,i in enumerate(kept))
                pair=tuple((parent[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(parent[s+'_weights'])))%m
                           for s in('left','right'))
                if new in labels and labels[new]!=pair:collision=True;break
                labels[new]=pair
            if collision:
                row['status']='projected_zero_has_conflicting_source_arithmetic_labels';continue
            words=sorted(labels);matrix=[[1,*[(w>>i)&1 for i in range(n-1)]]for w in words]
            solutions=[solve_power_of_two_modular_linear_system(matrix,[labels[w][j]for w in words],m)for j in range(2)]
            if any(s is None for s in solutions):
                row['status']='original_semantic_labels_have_no_affine_readout_on_THIS_projection';continue
            coefficients=list(projection['coefficients']);divisor=math.gcd(*coefficients)or 1
            coefficients=[v//divisor for v in coefficients]
            lo,*L=map(int,solutions[0].particular);ro,*R=map(int,solutions[1].particular)
            point=dict(modulus=m,target=1,variables=n-1,auxiliary_bits=sum(not a and not b for a,b in zip(L,R)),
                left_offset=lo,left_weights=L,right_offset=ro,right_weights=R,coefficients=coefficients,
                mapped_source_zero_words=words,separator_required_zero_words_before_final_complement=words,
                source_parent_fingerprint=inverse_leaf_fingerprint(parent),exact_local_minimum_certificate=projection,
                source_polynomial_restriction_claimed=False,exact_minimum_projection_claimed=True,
                construction_type='solver_free_local_energy_minimum_and_exact_dyadic_affine_readout',
                uniform_linear_recurrence_proved=False,global_minimality_proved=False,
                common_coefficient_gcd_removed=divisor)
            point['verification'],point['independent_scalar_audit']=audit(point)
            row.update(status='integer_verified_exact_semantic_minimum_projection',metrics=metrics(point))
            if shared_leaf_rank(point)<shared_leaf_rank(parent):
                path=output.parent/f'private_eliminated_{m}_{axis}.json';atomic_json(path,point)
                report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                    variables=n-1,metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                    independent_admission_STILL_required=True))
            atomic_json(output,report)
        print('SEMANTIC_ELIMINATION',m,n,[(r['axis'],r.get('status',r['local_projection']['status']))
              for r in report['records']if r['modulus']==m],flush=True)
        atomic_json(output,report)
    report.update(status='semantic_local_elimination_finished',seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
