"""Independent integer replay of the finite quarter-family research campaign.

Never turns a numerical negative or an exploratory exclusion into UNSAT.
Terminal producing-job success is checked separately from each mathematical
certificate. Shared and disjoint counts stay distinct; no catalog is edited.
"""
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import contracted_case,quarter_window_cases,normalized_quarter_grammar,replay_farkas
from scripts.search_quarter_fiber_cube_benders import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def successful_producer(summary,manifest,relative):
    """Pure terminal/output gate, without importing any catalog publisher."""
    terminal={'complete','complete_with_failed_jobs','stopped_wall_limit',
              'stopped_low_system_memory','stopped_aggregate_memory_budget'}
    if summary.get('status') not in terminal or 'final_memory_events' not in summary:
        raise ValueError('finalized terminal campaign evidence required')
    matches=[]
    for job in manifest['jobs']:
        args=job['args']
        if '--output' in args and str(args[args.index('--output')+1]).replace('\\','/')==relative:
            matches.append(job['name'])
    completed={job['name']:job['returncode'] for job in summary['jobs']}
    if len(matches)!=1 or completed.get(matches[0])!=0:
        raise ValueError('unique output producer must have its own successful terminal exit')
    return matches


def check_producer(root,number,path):
    directory=root/f'round{number}'
    summary=json.loads((directory/'campaign_summary.json').read_text())
    manifest=json.loads((root/f'round{number}_manifest.json').read_text())
    relative=path.relative_to(ROOT).as_posix()
    jobs=successful_producer(summary,manifest,relative)
    return dict(round=number,producing_jobs=jobs,status=summary['status'],
                memory_events=summary['final_memory_events'],sampled_peak_RAM=summary['peak_cgroup_bytes'])


def audit_uniform(path):
    saved=json.loads(path.read_text());base=contracted_case(source=saved['source']);expected={}
    for digits,phase in normalized_quarter_grammar():
        for case in quarter_window_cases(base,digits,affine_phase=phase):
            expected[digits,phase,case['quarter_code']]=case
    seen=set();proofs=0
    for row in saved['records']:
        key=(tuple(row['output_digits']),row['affine_phase'],tuple(row['quarter_code']))
        if key in seen or key not in expected:
            raise ValueError('uniform grammar record duplicate or outside exact grammar')
        seen.add(key);proof=row['cube_proof'] or row.get('coefficient_search',{}).get('exact_proof')
        if proof:
            replay_farkas(expected[key],proof);proofs+=1
    complete=seen==set(expected)
    return dict(uniform_teachers=len(seen),expected_teachers=len(expected),exact_proofs_replayed=proofs,
                complete_fixed_uniform_grammar=complete,
                entire_fixed_uniform_grammar_excluded=complete and proofs==len(expected),
                other_teachers_or_radices_excluded=False)


def run(root,output):
    records=[]
    uniform=root/'round434/complete_grammar.json'
    records.append(dict(path=uniform.relative_to(ROOT).as_posix(),producer=check_producer(root,434,uniform),
                        audit=audit_uniform(uniform)))
    for number,pattern in ((435,'ANY*.json'),(437,'full*.json'),(438,'recovered*.json'),(439,'exact*.json')):
        for path in sorted((root/f'round{number}').glob(pattern)):
            saved=json.loads(path.read_text());audit=verify_record(saved)
            records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=check_producer(root,number,path),
                                audit=audit,status=saved['status'],
                                complete_arithmetic_fibers=saved.get('complete_arithmetic_fibers_released',False),
                                unproved_exploratory_exclusions=len(saved.get('exploratory_numeric_negative_exclusions',[]))))
    result=dict(format='cryptoqubo.quarter-family-independent-replay.v1',records=records,
                exact_cuts_replayed=sum(r['audit'].get('exact_cuts_replayed',0) for r in records),
                shared_integer_positives=sum(r['audit'].get('integer_positive_verified',False) for r in records),
                scoped_ANY_negatives=sum(r['audit'].get('scoped_UNSAT_verified',False) for r in records),
                public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result)
    print({k:result[k] for k in ('exact_cuts_replayed','shared_integer_positives','scoped_ANY_negatives')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=ROOT/'research_results/compact_campaign_20261001')
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.root.resolve(),a.output)
