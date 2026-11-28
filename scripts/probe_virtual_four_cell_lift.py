"""Complete four-cell virtual-port joins with a compact EXACT native index."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.affine_port_dyadic_lift import wires,make_bank,construct,verify
from compiler.zero_chart_dyadic_lift import chart
from compiler.compact_four_cell_join import four_cell_join
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics


def run(output):
    if output.exists():
        raise ValueError('fresh immutable virtual-four report required')
    base=ROOT/'research_results/compact_campaign_20261001'
    previous=json.loads((base/'round1926/lift16384.json').read_bytes())
    report=dict(status='virtual_four_cell_portfolio_in_progress',records=[],
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
        earlier_complete_three_cell_receipt='round1926/lift16384.json')
    for row in previous['records']:
        parent=row['parent'];earlier=row['recognition']
        if earlier['status']!='affine_port_three_cell_exhausted':
            raise ValueError('earlier alphabet not closed through three')
        zeros,columns,carry=chart(parent);mask=(1<<len(zeros))-1
        span=BinarySpan((mask,*columns));target=span.reduce(carry)[0]
        available=wires(parent,zeros);bank=make_bank(available,span,mask,time.monotonic()+15)
        if len(bank)!=earlier['direct_cell_cosets'] or len(available)!=earlier['wires']:
            raise ValueError('direct virtual alphabet differs from earlier complete three-cell join')
        keys=list(bank);result=four_cell_join(keys,target,seconds=65)
        record=dict(name=row['name'],parent_fingerprint=inverse_leaf_fingerprint(parent),
            parent_variables=parent['variables'],wires=len(available),cell_cosets=len(bank),join=result,candidate=None)
        if result['indices'] is not None:
            picked=[bank[keys[i]] for i in result['indices']];residual=carry
            for _,truth in picked:
                residual^=truth
            rem,phase=span.reduce(residual)
            if rem:
                raise AssertionError('four-cell join changed full arithmetic carry')
            child=construct(parent,[cell for cell,_ in picked],[(phase>>i)&1 for i in range(parent['variables']+1)])
            child['verification']=verify(parent,child);child['metrics']=metrics(child)
            record.update(candidate=child,parent=parent)
            print('FOUR_CELL_POSITIVE',child['modulus'],child['variables'],child['metrics'],flush=True)
        report['records'].append(record);atomic_json(output,report)
        print('VIRTUAL_FOUR_JOIN',row['name'],result,flush=True)
    report['status']='finite_virtual_four_cell_portfolio_finished';atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
