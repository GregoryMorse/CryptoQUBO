"""Keep alternative SAME-size16384 parents and independently certify each."""
from pathlib import Path
import argparse
import hashlib
import itertools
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
from compiler.fixed_cell_portfolio import enumerate_fixed
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def span_key(values):
    raw=BinarySpan(tuple(values));rows={p:v for p,(v,_) in raw.basis.items()}
    for p in sorted(rows):
        for j in rows:
            if j!=p and rows[j]>>p&1:
                rows[j]^=rows[p]
    normalized=tuple(rows[p] for p in sorted(rows))
    return hashlib.sha256(json.dumps(normalized,separators=(',',':')).encode()).hexdigest()


def control():
    values=list(range(1,8));data=coordinates(values,0)
    result=enumerate_fixed(data,cardinality=3,seconds=5,maximum_solutions=8)
    expected={tuple(i for i in triple) for triple in itertools.combinations(range(7),3)
              if values[triple[0]]^values[triple[1]]^values[triple[2]]==0}
    actual={tuple(r['selected']) for r in result['records']}
    if actual!=expected or len(actual)!=7:
        raise ValueError('fixed-cardinality Fano-plane control did not enumerate all7 distinct lines')
    return dict(status='all7_fixed_cell_control_sets_verified',seconds=result['seconds'])


def run(output):
    if output.exists():
        raise ValueError('fresh immutable six-cell parent portfolio required')
    control_result=control()
    base=ROOT/'research_results/compact_campaign_20261001'
    previous=json.loads((base/'round1938/gurobi16384.json').read_bytes());parent=previous['parent']
    zeros,columns,carry=chart(parent);mask=(1<<len(zeros))-1;span=BinarySpan((mask,*columns))
    target=span.reduce(carry)[0];available=wires(parent,zeros)
    bank=make_bank(available,span,mask,time.monotonic()+15);keys=list(bank)
    priority=[(len(bank[k][0]['inputs'])!=2,sum(len(p['terms']) for p in bank[k][0]['inputs'])) for k in keys]
    data=coordinates(keys,target,priorities=priority)
    if len(keys)!=7079 or data['rank']!=205:
        raise ValueError('reviewed known-six parent alphabet changed')
    seed=previous['selection']['selected']
    result=enumerate_fixed(data,cardinality=6,seconds=50,maximum_solutions=8,seed=seed)
    report=dict(status='six_cell_parent_portfolio_in_progress',control=control_result,
        enumeration=result,source_parent=parent,records=[],public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    atomic_json(output,report)
    for j,row in enumerate(result['records']):
        picked=[bank[keys[i]] for i in row['selected']];residual=carry;syndrome=0
        for i in row['selected']:
            syndrome^=keys[i];residual^=bank[keys[i]][1]
        if syndrome!=target:
            raise ValueError('portfolio set failed full original carry syndrome')
        rem,phase=span.reduce(residual)
        if rem:
            raise ValueError('portfolio point lost affine phase identity')
        raw=construct(parent,[cell for cell,_ in picked],[(phase>>i)&1 for i in range(parent['variables']+1)])
        if j==0 and inverse_leaf_fingerprint(raw)!=inverse_leaf_fingerprint(previous['candidate']):
            raise ValueError('known seed does not reconstruct the published precision rung')
        point=attach(parent,raw);point['verification']=verify_shared_leaf_certificate(point)
        point['metrics']=metrics(point)
        record=dict(candidate=point,selected=row['selected'],known_seed=row['known_seed'],
            selected_GF2_subspace=span_key([keys[i] for i in row['selected']]),
            GF2_subspace_is_NOT_a_pruning_equivalence=True)
        report['records'].append(record);atomic_json(output,report)
        print('SIX_CELL_PARENT',j,record['selected_GF2_subspace'],point['metrics'],flush=True)
    report['status']='six_cell_parent_portfolio_independently_verified'
    report['ranked_indices']=sorted(range(len(report['records'])),key=lambda i:shared_leaf_rank(report['records'][i]['candidate']))
    report['distinct_GF2_subspaces']=len({r['selected_GF2_subspace'] for r in report['records']})
    atomic_json(output,report)
    print('SIX_CELL_PORTFOLIO',len(report['records']),'distinct_subspaces',report['distinct_GF2_subspaces'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
