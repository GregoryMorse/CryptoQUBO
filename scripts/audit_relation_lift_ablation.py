"""Independent integer proof/lineage/cut replay for relation-lift rounds530--540."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.search_relation_code_field_benders import replay_code_cut,code_master,potential_orders
from scripts.polish_streaming_fixed_leaf import atomic_json

D=ROOT/'research_results/compact_campaign_20261001'


def normalized(x):return json.loads(json.dumps(x))


def replay(cell,stored):
    fresh=compile_record(cell,exact_local_minimum=True)
    for key in ('shared_leaf','disjoint_leaf','phase','parent_penalty_multiplier','port_accounting'):
        if normalized(fresh[key])!=stored[key]:raise ValueError('fresh exact formula or physical count differs')
    return fresh


def run(output):
    roots={};positives=[]
    for key,name in (('A','unbounded512'),('B','normalized512')):
        d=json.loads((D/f'round531/{name}.json').read_text());built=replay(d['cell'],d['compiled'])
        source=audited_active_core(d['source']);g=promoted_geometry(source)
        if not d['retain_all_parent_zeros'] or set(d['required_zero_patterns'])!=set(g['words']):
            raise ValueError('all-parent-witness ablation dropped a source representation')
        child=audited_active_core(built['shared_leaf']);M=child['modulus'];groups={}
        for w in child['selected']:
            y=(child['right_offset']+sum(v*(w>>i&1) for i,v in enumerate(child['right_weights'])))%(M//8)
            groups.setdefault(y,[]).append(w)
        if len(child['selected'])<len(g['words']):raise ValueError('promoted zero rows were not actually retained')
        roots[key]=built
        positives.append(dict(parent=key,modulus=M,variables=built['disjoint_leaf']['existing_variables'],
            maxQ=built['disjoint_leaf']['max_abs_coefficient'],NNZ=built['disjoint_leaf']['nonzero_coefficients'],
            all_unit_pairs=built['all_high_orbit_unit_pairs'],required_parent_rows=len(g['words']),
            actual_child_zero_codes=len(child['selected']),semantic_prefix_groups=len(groups),
            physical_increment=built['port_accounting']['increment'],not_catalog_improvement=True))
    chains=[]
    for key in ('A','B'):
        for mode in ('all','ANY'):
            d=json.loads((D/f'round532/parent{key}_{mode}_chain.json').read_text())
            previous=replay(json.loads((D/f'round531/{"unbounded" if key=="A" else "normalized"}512.json').read_text())['cell'],d['root_recompiled'])['shared_leaf']
            if normalized(previous)!=normalized(roots[key]['shared_leaf']):raise ValueError('root branch was substituted')
            for step in d['steps']:
                if step.get('source')!=normalized(previous):raise ValueError('actual retained child replaced by another parent')
                if bool(step.get('retain_all_parent_zeros'))!=(mode=='all'):raise ValueError('witness ablation mode changed')
                if step.get('compiled'):previous=replay(step['cell'],step['compiled'])['shared_leaf']
            chains.append(dict(parent=key,mode=mode,status=d['status'],step_statuses=[s['status'] for s in d['steps']],
                external_catalog_substitutions=0))
    cases=[];new_formulas=[]
    for rd in (534,536,538,540,543):
        for path in sorted((D/f'round{rd}').glob('*.json')):
            if path.name=='campaign_summary.json':continue
            d=json.loads(path.read_text());base=audited_active_core(d['source']);g=promoted_geometry(base)
            X=np.asarray([[w>>i&1 for i in range(base['width']+1)] for w in g['words']],dtype=np.int8)
            carry=np.asarray([g['carry']>>i&1 for i in range(len(X))],dtype=np.int8)
            info=d.get('potential_order_filter');canonical=bool(info and info.get('canonical_output_gauge'))
            _,variables,_,_=code_master(X,carry,outputs=d['outputs'],fix_first_code=not canonical)
            seen=set();kinds={};maximum_core=0
            for proof in d['cuts']:
                replay_code_cut(X,proof)
                clause=[-v if code>>j&1 else v for i,code in zip(proof['rows'],proof['codes']) for j,v in enumerate(variables[i])]
                if clause!=proof['learned_clause'] or tuple(clause) in seen:raise ValueError('invalid or duplicate exact code clause')
                seen.add(tuple(clause));kinds[proof['kind']]=kinds.get(proof['kind'],0)+1
                maximum_core=max(maximum_core,len(proof['rows']))
            if d.get('compiled'):
                fresh=replay(d['cell'],d['compiled']);new_formulas.append(dict(round=rd,file=path.name,
                    modulus=fresh['disjoint_leaf']['modulus'],variables=fresh['disjoint_leaf']['existing_variables'],
                    maxQ=fresh['disjoint_leaf']['max_abs_coefficient']))
            cases.append(dict(round=rd,file=path.name,target=d['modulus'],outputs=d['outputs'],
                status=d['status'],field_LPs=d['field_LPs'],quadratic_LPs=d['quadratic_LPs'],
                exact_cuts_replayed=len(seen),cut_kinds=kinds,largest_care_row_core=maximum_core,
                potential_filter=info,global_or_other_radix_infeasibility_NOT_claimed=True))
    safety=[]
    for name in ('round530_controls','round531','round532','round533_controls','round534','round535_controls',
                 'round536','round537_controls','round538','round539_controls','round540',
                 'round542_controls','round543'):
        d=json.loads((D/name/'campaign_summary.json').read_text())
        if d['status']!='complete' or d['unstarted_jobs'] or any(j['returncode'] for j in d['jobs']):
            raise ValueError('a producer remains incomplete or failed')
        if (int(d['limits']['memory.max'])>16*(1<<30) or d['limits']['memory.swap.max']!='0' or len(d['affinity'])>8
            or sum(map(int,d['concurrent_owned_memory_caps'].values()))>269818425344//2):
            raise ValueError('hard memory or CPU guard exceeded')
        if any(int(line.split()[1]) for line in d['final_memory_events'].splitlines()):raise ValueError('memory event requires review')
        safety.append(dict(campaign=name,peak_sampled_RAM=d['peak_cgroup_bytes'],
            minimum_host_available_RAM=d['minimum_system_available_bytes'],all_terminal=True,all_memory_events_zero=True))
    report=dict(format='cryptoqubo.relation-lift-ablation-independent-replay.v1',
        verified_all_parent_witness_controls=positives,actual_retained_child_chains=chains,
        Benders_cases=cases,exact_code_cuts_replayed=sum(c['exact_cuts_replayed'] for c in cases),
        complete_canonical_potential_order_counts=dict(two_outputs=len(potential_orders(2,True)),three_outputs=len(potential_orders(3,True))),
        canonical_gauge_is_UNBOUNDED_feasibility_only_not_QUBOmaxQ_invariant=True,
        potential_lemma='output_potential_lift_lemma.txt',new_frontier_formulas=new_formulas,
        no_uniform_linear_compiler_claimed=True,public_catalog_mutated=False,safety=safety,
        forbidden_server_used=False)
    atomic_json(output,report)
    print(dict(retained_small_controls=len(positives),exact_cuts=report['exact_code_cuts_replayed'],
        new_frontier_formulas=new_formulas),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output)
