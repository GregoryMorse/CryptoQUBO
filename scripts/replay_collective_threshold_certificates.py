"""Replay all120 fixed-window obstructions with integer arithmetic, no LP."""
from pathlib import Path
import argparse
import itertools
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.quaternary_carry_fit import verify_threshold_obstruction
from compiler.affine_count_circuit import literal
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():raise ValueError('fresh immutable integer-obstruction audit required')
    base=ROOT/'research_results/compact_campaign_20261001'
    path=base/'round1982/collective.json';report=json.loads(path.read_bytes())
    source=base/'round1964/compact.json'
    if sha(source)!=report['source_sha256']or sha(source)!='ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('obstructions refer to a different arithmetic source')
    raw=json.loads(source.read_bytes())['records'][1]['candidate'];parent=raw['affine_port_lift']['parent']
    proof=verify_shared_leaf_certificate(parent);words=np.asarray(proof['all_zero_words'],dtype=np.uint64)
    B=((words[:,None]>>np.arange(parent['variables'],dtype=np.uint64))&1).astype(np.int64)
    cells=raw['affine_port_lift']['cells'];columns=[]
    for c in cells:
        total=np.zeros(len(B),dtype=np.int64)
        for j,p in enumerate(c['inputs']):
            p=literal(p,c['phase']>>j&1);values=np.full(len(B),p['constant'],dtype=np.int64)
            for i,v in p['terms']:values+=v*B[:,i]
            if np.any((values!=0)&(values!=1)):raise ValueError('source carry input is non-Boolean')
            total+=values
        columns.append(total//2)
    expected={(g,None)for k in(7,5,3)for g in itertools.combinations(range(7),k)}
    for group in itertools.combinations(range(7),2):
        support=[{i for p in cells[j]['inputs']for i,_ in p['terms']}for j in group]
        ranked=sorted(support[0]|support[1],key=lambda i:(-sum(i in s for s in support),i))
        expected.update((group,i)for i in ranked[:3])
    actual=set();sizes=[]
    for row in report['cases']:
        key=(tuple(row['group']),row['output_affine_gauge_axis'])
        if key not in expected or key in actual:raise ValueError('duplicate/unrequested obstruction case')
        actual.add(key);target=sum(columns[i]for i in row['group'])%2
        if key[1]is not None:target^=B[:,key[1]]
        diagnostic=row['threshold_diagnostic']
        if diagnostic['status']!='exact_one_output_quadratic_obstruction':raise ValueError('a claimed case lacks an exact certificate')
        checked=verify_threshold_obstruction(B,target,diagnostic['certificate']);sizes.append(checked['support_rows'])
    if actual!=expected or len(expected)!=120:raise ValueError('fixed window census incomplete')
    atomic_json(output,dict(status='all120_fixed_window_threshold_certificates_integer_replayed',
        source_sha256=sha(source),census_sha256=sha(path),parent_modulus=parent['modulus'],parent_rows=len(B),
        certificates=120,minimum_support=min(sizes),maximum_support=max(sizes),
        LP_or_MILP_solver_invoked=False,all_reachable_rows_bound_to_reaudited_parent=True,
        scope='only the enumerated fixed groups and explicit affine output gauges',
        other_coordinate_systems_multioutput_relations_and_global_compact_leaves_NOT_excluded=True,
        public_catalog_mutated=False))
    print('INTEGER_THRESHOLD_REPLAY',len(actual),'support',min(sizes),max(sizes),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
