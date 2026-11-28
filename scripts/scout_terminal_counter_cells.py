"""Target three-to-two terminal-state cells, keeping parity plus carry."""
from pathlib import Path
import argparse
import itertools
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.promised_terminal_relation import terminal_groups
from compiler.promised_counter_cell import synthesize
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():
        raise ValueError('fresh immutable terminal-counter report required')
    base=ROOT/'research_results/compact_campaign_20261001'
    parent=json.loads((base/'round1898/independent8192.json').read_bytes())['records'][0]['candidate']
    proof=verify_shared_leaf_certificate(parent);raw=np.asarray(proof['all_zero_words'],dtype=np.uint64)
    gates=parent['affine_count_dag']['gates'];groups=terminal_groups(parent,3)
    report=dict(status='terminal_two_output_cells_in_progress',source_fingerprint=inverse_leaf_fingerprint(parent),
        records=[],attempts=0,LP_screens_NOT_exact_UNSAT=0,cuts=[],public_catalog_mutated=False,
        requires_source_bound_compilation_before_promotion=True,uniform_linear_recurrence_proved=False)
    start=time.monotonic();deadline=start+65
    for extra_count in (0,1,2):
        for group in groups:
            base_axes={i for g in gates if set(g['carry_axes'])&set(group)
                       for part in g['inputs'] for i,_ in part['terms']}
            if len(base_axes)+extra_count>9:
                continue
            extras=[i for g in gates for i in g['carry_axes'] if i not in group and i not in base_axes]
            total=sum(((raw>>i)&1).astype(np.int64) for i in group)
            for extra in itertools.combinations(extras,extra_count):
                axes=sorted([*base_axes,*extra]);patterns=np.zeros(len(raw),dtype=np.uint64)
                for j,i in enumerate(axes):
                    patterns|=((raw>>i)&1)<<j
                natural={}
                for pattern,s in zip(patterns,total):
                    key=int(pattern);code=int(s%2)|((int(s)//2)<<1)
                    if key in natural and natural[key]!=code:
                        raise ValueError('selected physical cut does not determine terminal sum')
                    natural[key]=code
                # A parity XOR with any one retained physical coordinate
                # is affine at the half-modulus decoder weight. Carry is
                # retained as an explicit second output, not assumed away.
                for gauge in (0,*(1<<j for j in range(len(axes)))):
                    if time.monotonic()>=deadline or report['attempts']>=256:
                        break
                    care={w:code^((w&gauge).bit_count()%2) for w,code in natural.items()}
                    result=synthesize(len(axes),care,seconds=.3);report['attempts']+=1
                    if result['candidate'] is None:
                        report['LP_screens_NOT_exact_UNSAT']+=1;continue
                    record=dict(states=list(group),axes=axes,parity_affine_gauge=gauge,
                        candidate=result['candidate'])
                    report['records'].append(record);atomic_json(output,report)
                    print('TWO_OUTPUT_POSITIVE',list(group),axes,gauge,result['candidate']['maxQ'],flush=True)
                report['cuts'].append(dict(states=list(group),axes=axes))
                if time.monotonic()>=deadline or report['attempts']>=256:
                    break
            if time.monotonic()>=deadline or report['attempts']>=256:
                break
        if time.monotonic()>=deadline or report['attempts']>=256:
            break
    report.update(status='finite_terminal_two_output_cell_scout_finished',seconds=time.monotonic()-start)
    atomic_json(output,report)
    print('TWO_OUTPUT_SCOUT',{k:v for k,v in report.items() if k not in ('records','cuts')},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
