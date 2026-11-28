"""Unit-complete arithmetic-only coordinate lineages, then final QUBO separation.

No intermediate energy is invented or required. Every representative has
correct inverse arithmetic; every coordinate arrow preserves all pairs.
Only a final independently integer/cube-audited separator is a QUBO leaf.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.inverse_witness_groups import census_wide
from compiler.arithmetic_unit_sections import paired_section
from compiler.rational_boolean_coordinates import enumerate_wide_forms,project_wide_numerator
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.witness_orbit_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.probe_small_NAE_merge_charts import canonical_lineage_chart,canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,quotient_candidate,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def beam_score(item):
    p=item['proposal'];f=p['root_numerator']
    return(p['proposed_variables'],p['root_denominator'],sum(map(abs,f)),max(map(abs,f)),item['chart_id'])


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable arithmetic beam experiment required')
    started=time.monotonic();deadline=started+275;generation_deadline=started+100
    cache=load_modular_cache();published=json.loads(SHARED_CATALOG.read_bytes())
    best={p['modulus']:p for p in published['entries']};parents={};portfolio={}
    report=dict(status='arithmetic_only_coordinate_beams_running',source_catalog_sha256=EXPECTED,
        legacy_source_sha256=sha(DEFAULT_MODULAR_CACHE),parents=[],seeds=[],censuses=[],proposals=[],records=[],
        verified_candidates=[],catalog_mutated=False,maximum_beam_width=3,maximum_depth=3,
        maximum_final_charts=1200,intermediate_QUBO_certificates_claimed=False,
        scope='41/49/53/67/71/73/79 legacy affine decoders; four deterministic unit-complete sections. '
              'Explicit20-port Boolean-minor profile,unit-numerator projections; beam3 to <=17ports. '
              'Arithmetic intermediates NOT QUBOs. Final unbounded LP then exact integer/cube proof before polish. '
              'Finite beam/section rules NOT exhaustive radix or ANY search.')
    for modulus in(73,79,71,67,53,49,41):
        if time.monotonic()>generation_deadline:break
        parent=quotient_candidate(modulus,cache[modulus,1,False]);parent['verification'],parent['independent_scalar_audit']=audit(parent)
        groups=census_wide(parent);parents[modulus]=parent
        if modulus not in best:best[modulus]=parent
        report['parents'].append(dict(modulus=modulus,parent=parent,fingerprint=inverse_leaf_fingerprint(parent),
            semantic_census={k:v for k,v in groups.items()if k!='groups'}))
        nodes=[];seed_seen=set()
        for rule in('verified_zero_section','paired_lex','paired_low_weight','paired_balanced'):
            seed=paired_section(parent,groups,rule);identity=chart_key(seed)
            if identity in seed_seen:continue
            seed_seen.add(identity);seed_key=f'{modulus}:{rule}'
            report['seeds'].append(dict(id=seed_key,chart=seed))
            nodes.append(dict(chart=seed,lineage=[],seed_id=seed_key))
        for depth in range(1,4):
            next_nodes={}
            for node in nodes:
                if time.monotonic()>generation_deadline:break
                chart=node['chart'];n=chart['variables'];words=chart['mapped_source_zero_words']
                B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
                try:census=enumerate_wide_forms(B)
                except ValueError as error:
                    if 'full-rank exact minor'not in str(error):raise
                    report['censuses'].append(dict(modulus=modulus,depth=depth,variables=n,seed_id=node['seed_id'],
                        status='arithmetic_chart_real_affine_dependency_NEEDS_separate_elimination',error=str(error)))
                    continue
                row=dict(modulus=modulus,depth=depth,variables=n,seed_id=node['seed_id'],census=census,
                    raw_proposals=0,new_final_charts=0,new_intermediate_charts=0)
                for form in census['forms']:
                    if time.monotonic()>generation_deadline:break
                    for proposal in project_wide_numerator(chart,words,form):
                        row['raw_proposals']+=1
                        child=canonical_lineage_chart(proposal);key=chart_key(child)
                        item=dict(modulus=modulus,proposal=proposal,chart_id=key,seed_id=node['seed_id'],
                            lineage=[*node['lineage'],dict(proposal=proposal)],depth=depth)
                        if child['variables']<=17:
                            if key not in portfolio and len(portfolio)<1200:
                                portfolio[key]=item;row['new_final_charts']+=1
                        elif depth<3 and key not in next_nodes:
                            next_nodes[key]=dict(item,chart=child);row['new_intermediate_charts']+=1
                report['censuses'].append(row)
                print('ARITHMETIC_BEAM',modulus,depth,n,len(census['forms']),row['new_final_charts'],row['new_intermediate_charts'],flush=True)
            if not next_nodes:break
            nodes=sorted(next_nodes.values(),key=beam_score)[:3]
        report['proposals']=list(portfolio.values());atomic_json(output,report)
    # Round-robin prevents a large low-prime portfolio from starving the
    # actual prime frontier. Within each modulus, variable count comes first.
    queues={m:[]for m in(73,79,71,67,53,49,41)}
    for identity,item in portfolio.items():queues[item['modulus']].append(item)
    for values in queues.values():values.sort(key=beam_score)
    ordered=[]
    for i in range(max(map(len,queues.values()),default=0)):
        ordered.extend(values[i]for values in queues.values()if i<len(values))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        polished={}
        for item in ordered:
            remaining=deadline-time.monotonic()
            if remaining<.3:break
            chart=canonical_medium_chart(item['proposal']);chart['arithmetic_coordinate_lineage']=item['lineage']
            chart['arithmetic_coordinate_seed_id']=item['seed_id']
            result=solve_chart(chart,env,seconds=min(3,remaining),exact_vertex=True)
            row=dict(chart_id=item['chart_id'],modulus=chart['modulus'],variables=chart['variables'],result=result)
            report['records'].append(row)
            if result['candidate']is not None:
                point=result['candidate'];m=point['modulus'];remaining=deadline-time.monotonic()
                if remaining>=5 and polished.get(m,0)<2:
                    refined=polish(point,env,seconds=min(10,remaining));row['polish']=refined;point=refined['candidate'];polished[m]=polished.get(m,0)+1
                point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
                if shared_leaf_rank(point)<shared_leaf_rank(best[m]):
                    path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,variables=point['variables'],
                        fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),independent_admission_STILL_required=True))
                    best[m]=point
            if len(report['records'])%8==0 or result['candidate']is not None:atomic_json(output,report)
            print('ARITHMETIC_BEAM_LP',chart['modulus'],chart['variables'],result['status'],
                metrics(best[chart['modulus']])['maxQ'],flush=True)
    report.update(status='arithmetic_beam_private_gains_NEED_admission'if report['verified_candidates']else
        'arithmetic_beam_finite_sections_checked_no_verified_gain',seconds=time.monotonic()-started,
        declared_final_charts=len(ordered),tested_final_charts=len(report['records']),
        all_declared_final_charts_tested=len(ordered)==len(report['records']),
        generation_budget_exhausted=time.monotonic()>generation_deadline,
        parent_moduli_examined=sorted(parents))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
