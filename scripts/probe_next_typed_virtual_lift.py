"""Try the SAME sparse cell constructor at one more precision, not a proof of a family."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.affine_port_lift_certificate import attach
from compiler.affine_port_dyadic_lift import wires,make_bank,construct
from compiler.zero_chart_dyadic_lift import chart
from compiler.sparse_xor_cell_selection import coordinates
from scripts.select_sparse_virtual_lift_cells import select
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,inverse_leaf_fingerprint,metrics


def run(output,maximum_cells=6):
    if output.exists():
        raise ValueError('fresh immutable next-precision report required')
    base=ROOT/'research_results/compact_campaign_20261001'
    original=json.loads((base/'round1938/gurobi16384.json').read_bytes())
    parent=attach(original['parent'],original['candidate'])
    parent['verification']=verify_shared_leaf_certificate(parent)
    zeros,columns,carry=chart(parent);mask=(1<<len(zeros))-1;span=BinarySpan((mask,*columns))
    target=span.reduce(carry)[0];available=wires(parent,zeros)
    bank=make_bank(available,span,mask,time.monotonic()+20);keys=list(bank)
    priority=[(len(bank[k][0]['inputs'])!=2,sum(len(p['terms']) for p in bank[k][0]['inputs'])) for k in keys]
    data=coordinates(keys,target,priorities=priority)
    report=dict(status='next_typed_virtual_lift_started',parent_fingerprint=inverse_leaf_fingerprint(parent),
        parent_modulus=parent['modulus'],parent_variables=parent['variables'],target_modulus=2*parent['modulus'],
        physical_and_virtual_wires=len(available),cell_cosets=len(bank),candidate=None,
        maximum_cells=maximum_cells,public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    if data is None:
        report['status']='next_carry_outside_complete_direct_cell_span_NOT_general_leaf_infeasibility'
    else:
        report.update(syndrome_rank=data['rank'],constraint_nonzeros=data['nonzeros'],
            maximum_column_nonzeros=data['maximum_column_nonzeros'])
        atomic_json(output,report);print('NEXT_SPARSE_MODEL',report,flush=True)
        result=select(data,'gurobi',65,maximum_cells=maximum_cells,minimum_cells=0);report['selection']=result
        if result['selected'] is not None:
            residual=carry;syndrome=0
            for i in result['selected']:
                residual^=bank[keys[i]][1];syndrome^=keys[i]
            if syndrome!=target or len(result['selected'])>maximum_cells:
                raise ValueError('next solver incumbent failed full original arithmetic syndrome')
            rem,phase=span.reduce(residual)
            if rem:
                raise ValueError('next lift phase lost exact affine carry identity')
            raw=construct(parent,[bank[keys[i]][0] for i in result['selected']],
                [(phase>>i)&1 for i in range(parent['variables']+1)])
            child=attach(parent,raw);child['verification']=verify_shared_leaf_certificate(child)
            child['metrics']=metrics(child)
            report.update(status='next_typed_dyadic_lift_exact_positive',candidate=child,parent=parent)
        else:
            report['status']='next_typed_lift_no_incumbent_NOT_infeasibility'
    atomic_json(output,report)
    print('NEXT_TYPED_LIFT',report['status'],
        report['candidate']['metrics'] if report['candidate'] else '',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--max-cells',type=int,choices=(6,7,8),default=6)
    a=p.parse_args();run(a.output,a.max_cells)
