"""Borrow ONE exclusive cell from an alternate parent before next-bit synthesis.

Both six-cell parents are verified and equal-size. The extra prefix is an
internal search state, never a catalog entry. A candidate must count that
state, all continuation cells, the free input, and pass a full composed proof.
"""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.cascaded_port_dyadic_lift import prepare_prefix,construct,verify,attach
from compiler.affine_port_dyadic_lift import wires,make_bank
from compiler.sparse_xor_cell_selection import coordinates
from compiler.syndrome_exchange import improve
from scripts.select_sparse_virtual_lift_cells import select
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,inverse_leaf_fingerprint,metrics


def run(output):
    if output.exists():
        raise ValueError('fresh immutable borrowed-branch experiment required')
    base=ROOT/'research_results/compact_campaign_20261001'
    sources=json.loads((base/'round1950/parents16384.json').read_bytes())
    if len(sources['records'])!=2 or sources['status']!='six_cell_parent_portfolio_independently_verified':
        raise ValueError('the two independently verified source branches required')
    report=dict(status='borrowed_branch_cell_scout_in_progress',records=[],public_catalog_mutated=False,
        all_prefix_states_explicitly_counted=True,uniform_linear_recurrence_proved=False)
    started=time.monotonic();deadline=started+190
    def key(cell):return json.dumps(cell,sort_keys=True,separators=(',',':'))
    # Better coefficient parent first, but retain BOTH charts: a better
    # present energy does not imply a better next-lift state basis.
    for index in sources['ranked_indices']:
        parent=sources['records'][index]['candidate'];other=sources['records'][1-index]['candidate']
        parent['verification']=verify_shared_leaf_certificate(parent)
        old_cells={key(c) for c in parent['affine_port_cells']}
        exclusive=[c for c in other['affine_port_cells'] if key(c) not in old_cells]
        if len(exclusive)!=3:
            raise ValueError('observed three-common/three-exclusive branch structure changed')
        for cell_no,prefix_cell in enumerate(exclusive):
            if time.monotonic()>=deadline-10:
                break
            prefix=[prefix_cell];working,words,columns,carry=prepare_prefix(parent,prefix)
            mask=(1<<len(words))-1;span=BinarySpan((mask,*columns));target=span.reduce(carry)[0]
            available=wires(working,words);bank=make_bank(available,span,mask,time.monotonic()+15);keys=list(bank)
            priority=[(len(bank[k][0]['inputs'])!=2,sum(len(p['terms']) for p in bank[k][0]['inputs'])) for k in keys]
            data=coordinates(keys,target,priorities=priority)
            record=dict(parent_index=index,parent_fingerprint=inverse_leaf_fingerprint(parent),
                borrowed_cell=prefix_cell,borrowed_cell_index=cell_no,prefix_states=1,
                wires=len(available),cell_cosets=len(bank),candidate=None)
            if data is None:
                record['status']='outside_this_enriched_direct_span_NOT_global_infeasibility'
            else:
                record.update(rank=data['rank'],nonzeros=data['nonzeros'])
                seed=improve(data,seconds=min(10,max(.1,deadline-time.monotonic())),
                    restarts=6,maximum_queries=4000000);record['exact_seed']=seed
                if seed['cells']<=7:
                    selected=seed['selected'];record['selection_method']='solver_free_exchange'
                elif time.monotonic()<deadline-1:
                    result=select(data,'gurobi',min(12,deadline-time.monotonic()),
                        maximum_cells=7,minimum_cells=0,hints=seed['selected'])
                    record['selection']=result;selected=result['selected'];record['selection_method']='hinted_Gurobi'
                else:
                    selected=None
                if selected is not None:
                    residual=carry;actual=0
                    for i in selected:
                        residual^=bank[keys[i]][1];actual^=keys[i]
                    if actual!=target or len(selected)>7:
                        raise ValueError('borrowed branch solution failed original complete carry syndrome')
                    rem,phase=span.reduce(residual)
                    if rem:
                        raise ValueError('borrowed branch affine correction changed')
                    raw=construct(parent,prefix,[bank[keys[i]][0] for i in selected],
                        [(phase>>i)&1 for i in range(working['variables']+1)])
                    direct_proof=verify(parent,raw);child=attach(parent,raw)
                    child['verification']=verify_shared_leaf_certificate(child);child['metrics']=metrics(child)
                    if set(direct_proof['all_zero_words'])!=set(child['verification']['all_zero_words']):
                        raise ValueError('direct and typed cascaded zero charts differ')
                    record.update(status='verified_borrowed_branch_next_precision',candidate=child,parent=parent)
                else:
                    record['status']='no_incumbent_within_fork_budget_NOT_infeasibility'
            report['records'].append(record);atomic_json(output,report)
            print('BORROWED_BRANCH',index,cell_no,record['status'],
                record['candidate']['metrics'] if record['candidate'] else record.get('exact_seed',{}).get('cells'),flush=True)
    report.update(status='finite_borrowed_branch_cell_scout_finished',seconds=time.monotonic()-started)
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
