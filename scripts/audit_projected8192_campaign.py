"""Replay all exact partition obstructions and the published42Q16 formula."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_six_star_state_projections import teacher_geometry
from scripts.search_relation_code_field_benders import replay_code_cut
from scripts.promote_projected8192 import replay
from scripts.generate_qubo_mod_cache import reject_inefficient_entries,cache_entry_score
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import load_modular_cache
D=ROOT/'research_results/compact_campaign_20261001'


def run(published_cache,output):
    counts=[];total=0
    for rd,names in ((572,('raw_two','raw_three','polished_two','polished_three')),
                     (574,('raw_all_four','polished_all_four'))):
        for name in names:
            data=json.loads((D/f'round{rd}/{name}.json').read_text())
            if data['status']!='complete_finite_partition_grammar' or data['cases_tested']!=data['grammar_size']:
                raise ValueError('partition census is not complete')
            base,g,_=teacher_geometry(data['teacher_cell'])
            X=np.asarray([[w>>j&1 for j in range(base['width']+1)] for w in g['words']],dtype=np.int8)
            cuts=0
            for case in data['cases']:
                for key in ('field','quadratic'):
                    proof=case.get(key,{})
                    if proof.get('status')=='exact_obstruction':replay_code_cut(X,proof);cuts+=1
            total+=cuts
            if data['outputs'] in (2,3) and cuts!=data['grammar_size']:
                raise ValueError('a purported exact lower-state partition boundary has an unresolved case')
            counts.append(dict(file=name,outputs=data['outputs'],partitions=data['grammar_size'],exact_obstructions_replayed=cuts,
                verified_candidates=len(data.get('verified_candidates',[])),global_other_teacher_infeasibility_NOT_claimed=True))
    proof=replay(D/'round576/divide4.json');cache=load_modular_cache(published_cache)
    if cache[8192,1,False]!=proof['legacy_entry']:raise ValueError('published snapshot differs from fresh full proof')
    reject_inefficient_entries(cache);resources=[]
    for number in range(563,578):
        paths=[p for p in (D/f'round{number}',D/f'round{number}_controls') if (p/'campaign_summary.json').exists()]
        if len(paths)!=1:raise ValueError(f'missing/ambiguous producer {number}')
        data=json.loads((paths[0]/'campaign_summary.json').read_text())
        if data['status']!='complete' or data['unstarted_jobs'] or any(j['returncode'] for j in data['jobs']):
            raise ValueError('producer failed or remains live')
        hard=int(data['limits']['memory.max']);aggregate=sum(map(int,data['concurrent_owned_memory_caps'].values()))
        if hard>12*2**30 or aggregate>269818425344//2 or data['limits']['memory.swap.max']!='0' or len(data['affinity'])>4:
            raise ValueError('resource safeguard violated')
        if any(int(line.split()[1]) for line in data['final_memory_events'].splitlines()):raise ValueError('memory event needs review')
        resources.append(dict(round=number,hard_cap=hard,aggregate_caps=aggregate,peak=data['peak_cgroup_bytes'],
            available=data['minimum_system_available_bytes'],terminal_jobs=len(data['jobs'])))
    report=dict(format='cryptoqubo.projected8192-campaign-independent-audit.v1',
        published_score=cache_entry_score(cache[8192,1,False]),metrics=proof['metrics'],
        core_assignments_each_order=1<<25,independent_coordinate_orders=2,raw_zeros=4096,unit_pairs=4096,
        binary_decoder_ports=12,COPY_and_four_offset_faces_verified=True,
        partition_censuses=counts,exact_projection_cuts_replayed=total,
        four_outputs_minimum_ONLY_in_partition_grammar_and_two_frozen_teachers=True,
        general_variable_or_coefficient_optimality_NOT_claimed=True,
        resources=resources,peak_sampled_RAM=max(v['peak'] for v in resources),
        maximum_simultaneous_owned_caps=max(v['aggregate_caps'] for v in resources),
        minimum_observed_available_RAM=min(v['available'] for v in resources),
        all_producers_terminal_and_retrieved=True,forbidden_server_used=False,
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False)
    atomic_json(output,report);print(dict(score=report['published_score'],exact_cuts=total,peak_RAM=report['peak_sampled_RAM']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--published-cache',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.published_cache,a.output)
