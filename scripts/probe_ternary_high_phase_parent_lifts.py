"""Feasibility-first conditional lifts from lawful centered parent rechartings.

Use the finite nine-coordinate81 midpoint leaf, change only a conditional
free-high phase, then synthesize the next digit on the complete parent zero
domain. An exact parent penalty repairs the rest of the child cube. Every
accepted integer point is independently full-cube verified by the lift tool.
"""
from pathlib import Path
import argparse
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import midpoint_unit81_leaf
from sat_qubo.shared_inverse_leaf import transport_free_ternary_high,inverse_leaf_fingerprint,shared_leaf_rank
from scripts.probe_shared_prime_power_lift import run as lift
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(chart,output,seconds=80):
    output=Path(output).resolve()
    if output.exists():raise ValueError('fresh centered parent-phase portfolio required')
    began=time.monotonic();source=midpoint_unit81_leaf();n=source['variables']
    control=transport_free_ternary_high(source,[0]*n)
    high=control['ternary_high_transport']['energy_free_high_ports'];low=[i for i in range(n)if i not in high]
    phases=[('base',[0]*n)]
    for i in low:
        for coefficient in(1,2):
            d=[0]*n;d[i]=coefficient;phases.append((f'port{i}_phase{coefficient}',d))
    directory=output.with_suffix('');directory.mkdir(parents=True,exist_ok=True);records=[];best=None
    for name,delta in phases:
        remaining=seconds-(time.monotonic()-began)
        if remaining<2:break
        # 2*c+sum(delta)=0 mod3 restores centered affine labels. The
        # constant shift only rotates a complete free high-trit orbit.
        parent=transport_free_ternary_high(source,delta,offset_delta=sum(delta)%3)
        if any((2*parent[s+'_offset']+sum(parent[s+'_weights']))%81 for s in('left','right')):
            raise ValueError('centered parent chart identity failed')
        result_path=directory/(name+'.json')
        result=lift(parent,result_path,prime=3,chart=chart,seconds=min(4,remaining),cap=0,
            domain='parent_zeros',center_child=True)
        candidate=result.get('best_certificate')
        receipt_path=result_path.relative_to(ROOT)if result_path.is_relative_to(ROOT)else result_path
        records.append(dict(name=name,delta=delta,parent_fingerprint=inverse_leaf_fingerprint(parent),
            result=str(receipt_path),status=result['status'],stages=result['stages'],
            candidate_rank=None if candidate is None else shared_leaf_rank(candidate)))
        if candidate is not None and(best is None or shared_leaf_rank(candidate)<shared_leaf_rank(best)):best=candidate
        atomic_json(output,dict(status='running',chart=chart,records=records,best_certificate=best))
    result=dict(format='cryptoqubo.centered-ternary-parent-high-phase-lift-portfolio.v1',
        status='verified_finite_child_found'if best else'bounded_phase_family_no_verified_child',
        chart=chart,source=source,source_fingerprint=inverse_leaf_fingerprint(source),
        expected_child_variables=13,phases_tested=len(records),phases_available=len(phases),records=records,
        best_certificate=best,all_available_phases_tested=len(records)==len(phases),
        global_infeasibility_proved=False,uniform_separator_compiler_proved=False,
        production_catalog_mutated=False,seconds=time.monotonic()-began)
    atomic_json(output,result);print(chart,result['status'],len(records),None if best is None else shared_leaf_rank(best),result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chart',choices=('canonical','balanced'),required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=80)
    a=p.parse_args();run(a.chart,a.output,a.seconds)
