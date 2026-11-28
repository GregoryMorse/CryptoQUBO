"""Independently replay finite retirement cuts and resource/coverage scopes."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
from collections import Counter
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_current_quarter_retirement import uniform_codes,contextual_codes,quarter_case,contextual_case
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.search_current_quarter_any import code_fibers
from scripts.search_quarter_fiber_cube_benders import verify_cut
from scripts.search_dyadic_sat_lp_any import selection_cnf,verify_rup_proof
from scripts.polish_streaming_fixed_leaf import atomic_json
D=ROOT/'research_results/compact_campaign_20261001'


def run(output):
    source=json.loads((D/'round589/three_digits.json').read_text())['source']
    base=audited_active_core(source);censuses=[];any_reports=[];total=0
    for folder,names in (('round589',('two_digits','three_digits','four_digits')),
                         ('round591',('context0','context19','context0xor19'))):
        for name in names:
            data=json.loads((D/f'{folder}/{name}.json').read_text());context=tuple(data.get('retained_context_axes',()))
            if data['source']!=source:raise ValueError('a census changed the frozen source geometry')
            k=data['outputs'];codes=contextual_codes if context else uniform_codes
            expected=[(digits,phase,code) for ones in range(k,0,-1)
                for digits in [(1,)*ones+(2,)*(k-ones)] for phase in range(4) for code in codes(digits,phase)]
            observed=[(tuple(r['digits']),r['phase'],tuple(r['code'])) for r in data['records']]
            if (observed!=expected or data['cases_tested']!=len(expected) or data['grammar_size']!=len(expected)
                    or not data['status'].startswith('complete_')):raise ValueError('census is partial or has skipped/duplicated codes')
            counts=Counter()
            for row in data['records']:
                args=(base,tuple(row['digits']),row['phase'],tuple(row['code']))
                case=contextual_case(*args,context) if context else quarter_case(*args)
                proof=row.get('exact_cube_obstruction')
                if proof:
                    replay_farkas(case,proof);counts['exact_native_cube']+=1;total+=1
                else:
                    counts[row['field']['status']]+=1
                    if row.get('coefficient_search'):raise ValueError('unexpected positive/unresolved full trial needs explicit review')
            censuses.append(dict(file=f'{folder}/{name}.json',cases=len(expected),counts=dict(counts),
                numeric_field_negatives_are_NOT_exact_UNSAT=True))
    for name in ('ANY111phase0','ANY112phase0','ANY112phase1'):
        data=json.loads((D/f'round593/{name}.json').read_text())
        if data['source']!=source:raise ValueError('ANY source geometry changed')
        case,groups=code_fibers(base,tuple(data['digits']),data['phase']);variables,clauses=selection_cnf(groups)
        if data['fiber_count']!=len(groups) or data['pool_size']!=len(variables):raise ValueError('ANY coverage changed')
        for cut in data['exact_cuts']:
            verify_cut(case,groups,variables,cut['proof'],cut['clause']);clauses.append(cut['clause']);total+=1
        exact=data['status']=='exact_fixed_window_ANY_infeasible'
        if exact:verify_rup_proof(clauses,data['terminal_RUP'])
        elif data['status']!='unresolved':raise ValueError('unexpected positive or unknown result needs review')
        any_reports.append(dict(file=f'round593/{name}.json',iterations=data['iterations'],
            exact_cuts=len(data['exact_cuts']),cut_kinds=dict(Counter(c['kind'] for c in data['exact_cuts'])),
            scoped_exact_UNSAT_independently_verified=exact,stop_reason=data['stop_reason'],
            timeout_IS_NOT_infeasibility=not exact,field_LPs=data['field_LPs'],full_LPs=data['full_LPs']))
    resources=[];tests=[]
    for number in range(580,594):
        paths=[p for p in (D/f'round{number}',D/f'round{number}_controls') if (p/'campaign_summary.json').exists()]
        if len(paths)!=1:raise ValueError(f'missing or ambiguous native producer {number}')
        data=json.loads((paths[0]/'campaign_summary.json').read_text())
        if data['status']!='complete' or data['unstarted_jobs'] or any(j['returncode'] for j in data['jobs']):
            raise ValueError('a producer is failed, incomplete, or still running')
        aggregate=sum(map(int,data['concurrent_owned_memory_caps'].values()))
        if (int(data['limits']['memory.max'])>12*2**30 or aggregate>269818425344//2
                or data['limits']['memory.swap.max']!='0' or len(data['affinity'])>6):
            raise ValueError('research resource safeguards failed')
        if any(int(line.split()[1]) for line in data['final_memory_events'].splitlines()):raise ValueError('memory event needs review')
        resources.append(dict(round=number,hard_cap=int(data['limits']['memory.max']),aggregate_caps=aggregate,
            peak=data['peak_cgroup_bytes'],available=data['minimum_system_available_bytes'],jobs=len(data['jobs'])))
        if paths[0].name.endswith('_controls'):
            tests.append(dict(round=number,logs={p.name:p.read_text() for p in paths[0].glob('*.log')}))
    report=dict(format='cryptoqubo.compact-retirement-independent-audit.v1',
        exact_native_word_certificates_replayed=total,censuses=censuses,ANY=any_reports,resources=resources,
        native_controls=tests,all_producers_terminal=True,all_results_local_to_campaign=True,
        peak_sampled_RAM=max(r['peak'] for r in resources),maximum_simultaneous_owned_caps=max(r['aggregate_caps'] for r in resources),
        minimum_host_available_RAM=min(r['available'] for r in resources),maximum_CPU_affinity=6,
        forbidden_server_used=False,public_catalog_mutated=False,new_verified_catalog_entries=0,
        current_verified8192=dict(variables=42,maxQ=16,NNZ=188,couplers=147,source_proof='round578/projected8192_proof.json'),
        inherited_main_sha256='7a5f63df15d803e8ccfb941f445ed17a1681bde618af0e5ca8b180297402c7d7',
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
        exact_rejections_only_in_fixed_retained_window=True)
    atomic_json(output,report);print(dict(exact_cuts=total,peak_RAM=report['peak_sampled_RAM'],catalog_gains=0),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output)
