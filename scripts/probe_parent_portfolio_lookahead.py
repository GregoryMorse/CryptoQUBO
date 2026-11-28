"""Look ahead from alternate SAME-size parents, using exact exchange seeds."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.affine_port_dyadic_lift import wires,make_bank,construct
from compiler.affine_port_lift_certificate import attach
from compiler.zero_chart_dyadic_lift import chart
from compiler.sparse_xor_cell_selection import coordinates
from compiler.syndrome_exchange import improve
from scripts.select_sparse_virtual_lift_cells import select
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,inverse_leaf_fingerprint,metrics


def run(output):
    if output.exists():
        raise ValueError('fresh immutable parent-lookahead report required')
    base=ROOT/'research_results/compact_campaign_20261001'
    sources=json.loads((base/'round1950/parents16384.json').read_bytes())
    if sources['status']!='six_cell_parent_portfolio_independently_verified':
        raise ValueError('independently verified alternate parents required')
    report=dict(status='alternate_parent_lookahead_in_progress',records=[],public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    for index in sources['ranked_indices']:
        parent=sources['records'][index]['candidate']
        parent['verification']=verify_shared_leaf_certificate(parent)
        zeros,columns,carry=chart(parent);mask=(1<<len(zeros))-1;span=BinarySpan((mask,*columns))
        target=span.reduce(carry)[0];available=wires(parent,zeros)
        bank=make_bank(available,span,mask,time.monotonic()+20);keys=list(bank)
        priority=[(len(bank[k][0]['inputs'])!=2,sum(len(p['terms']) for p in bank[k][0]['inputs'])) for k in keys]
        data=coordinates(keys,target,priorities=priority)
        record=dict(parent_index=index,parent_fingerprint=inverse_leaf_fingerprint(parent),
            parent_metrics=metrics(parent),wires=len(available),cell_cosets=len(bank),candidate=None)
        if data is None:
            record['status']='carry_outside_this_direct_cell_span_NOT_global_infeasibility'
        else:
            record.update(rank=data['rank'],nonzeros=data['nonzeros'])
            seed=improve(data,seconds=20,restarts=12,maximum_queries=8000000);record['exchange_seed']=seed
            print('LOOKAHEAD_EXACT_SEED',index,seed,flush=True)
            if seed['cells']<=8:
                selected=seed['selected'];record['selection_method']='solver_free_exact_exchange'
            else:
                result=select(data,'gurobi',30,maximum_cells=8,minimum_cells=0,hints=seed['selected'])
                record['hinted_selection']=result;selected=result['selected']
                record['selection_method']='Gurobi_with_exact_exchange_hints'
            if selected is not None:
                residual=carry;syndrome=0
                for i in selected:
                    syndrome^=keys[i];residual^=bank[keys[i]][1]
                if syndrome!=target or len(selected)>8:
                    raise ValueError('lookahead positive failed full original carry syndrome')
                rem,phase=span.reduce(residual)
                if rem:
                    raise ValueError('lookahead positive has a wrong affine phase')
                raw=construct(parent,[bank[keys[i]][0] for i in selected],[(phase>>i)&1 for i in range(parent['variables']+1)])
                child=attach(parent,raw);child['verification']=verify_shared_leaf_certificate(child)
                child['metrics']=metrics(child)
                record.update(status='verified_next_precision_from_alternate_parent',candidate=child,parent=parent)
            else:
                record['status']='no_compact_incumbent_within_budget_NOT_infeasibility'
        report['records'].append(record);atomic_json(output,report)
        print('LOOKAHEAD_POINT',index,record['status'],record['candidate']['metrics'] if record['candidate'] else '',flush=True)
    report['status']='finite_alternate_parent_lookahead_finished';atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
