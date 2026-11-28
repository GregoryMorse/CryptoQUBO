"""Probe repeatability using actual constructed children, not catalog swaps.

This is a finite solver-assisted experiment, never a uniform recurrence.
All parent polynomials and child formulas are rechecked by the conditional
integer compiler. Full counts include affine and COPY ports. The code stops
on a deadline, a guard or a missing integer construction, not on presumed
infeasibility. Public catalogs are never mutated here.
"""
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.synthesize_semantic_group_scalar_lift import solve
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(seed,output,*,seconds=85,step_seconds=20,normalized=False,retain_all_parent_zeros=False):
    if not 1<=seconds<=120 or not 1<=step_seconds<=30:
        raise ValueError('bounded finite retained-child experiment required')
    start=time.monotonic();data=json.loads(seed.read_text())
    # No trust in a saved verified flag, zero list, shared formula or metric.
    root=compile_record(data['cell'],exact_local_minimum=True)
    source=root['shared_leaf'];deadline=start+seconds
    report=dict(format='cryptoqubo.semantic-group-relation-retained-chain.v1',
        seed=str(seed),root_recompiled=root,steps=[],normalized=normalized,
        retain_all_parent_zeros=retain_all_parent_zeros,
        status='running',uniform_linear_compiler_proved=False,
        solver_free_claimed=False,public_catalog_mutated=False,
        external_catalog_substitutions=0)
    def save():
        report['seconds']=time.monotonic()-start;atomic_json(output,report)
    save()
    while source['modulus']<8192:
        remaining=deadline-time.monotonic()
        if remaining<1:report['status']='finite_chain_deadline';break
        child_file=output.parent/f'{output.stem}_lift{2*source["modulus"]}.json'
        try:
            step=solve(source,seconds=min(step_seconds,remaining),outputs=2,
                max_port_increment=6,normalized=normalized,
                retain_all_parent_zeros=retain_all_parent_zeros,
                checkpoint=lambda d:atomic_json(child_file,d))
        except (ValueError,TimeoutError) as error:
            step=dict(parent_modulus=source['modulus'],status='safe_constructor_guard',error=str(error))
        report['steps'].append(step);save()
        if not step.get('compiled'):
            report['status']='no_constructed_next_lift';break
        source=step['compiled']['shared_leaf']
        leaf=step['compiled']['disjoint_leaf']
        print({k:leaf[k] for k in ('modulus','existing_variables','max_abs_coefficient','nonzero_coefficients')},flush=True)
    else:report['status']='all_requested_finite_lifts_verified'
    save();return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=85)
    p.add_argument('--step-seconds',type=float,default=20);p.add_argument('--normalized',action='store_true')
    p.add_argument('--retain-all-parent-zeros',action='store_true')
    a=p.parse_args();run(a.seed,a.output,seconds=a.seconds,step_seconds=a.step_seconds,normalized=a.normalized,
        retain_all_parent_zeros=a.retain_all_parent_zeros)
