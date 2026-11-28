"""Fresh unbounded coefficient oracles for paired contextual unit sections.

Inherited context-free cuts are explicitly reprojected, not assumed useful.
Only a whole-cube integer certificate is a positive. Exact negatives concern
the specified decoder and local-context rule family, never arbitrary ANY.
"""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.local_pair_section_master import prepare,solve
from compiler.lazy_coefficient_polish import polish
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit as audit_candidate
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import metrics,shared_leaf_rank


def unique_native_cuts(rows):
    """Reuse literal exact certificates, never context-specific SAT clauses."""
    found={}
    for row in rows:
        proof=row['proof']
        key=json.dumps(proof,sort_keys=True,separators=(',',':'))
        found.setdefault(key,row)
    return list(found.values())


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh paired-context experiment required')
    base=ROOT/'research_results/compact_campaign_20261001'
    source=base/'round2510/contexts.json';successful(source.parent,1361)
    screen=json.loads(source.read_bytes())
    banks_path=base/'round2506/cells.json';banks=json.loads(banks_path.read_bytes())
    if (screen['source_catalog_sha256']!=EXPECTED or screen['local_source_sha256']!=sha(banks_path)
            or not screen['all_declared_context_families_tested']):
        raise ValueError('complete source-bound context screen required')
    parents=[p for p in screen['parents']if p['centered_negation_transport']]
    if len(parents)!=1:raise ValueError('expected exactly one centered source class')
    parent=parents[0];chart=parent['chart'];chart_id=parent['chart_id']
    bank=next(r['context_free']['learned_conflicts']for r in banks['records']if r['chart_id']==chart_id)
    schedule=[([7],45),([8],45),([11],45),([7,8],25),([7,11],25),([8,11],25)]
    report=dict(status='fresh_paired_context_oracles_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source),banks_path.relative_to(ROOT).as_posix():sha(banks_path)},
        chart=chart,chart_id=chart_id,records=[],candidate=None,
        coefficient_cap_before_feasibility=False,catalog_mutated=False,
        scope='ONLYpairedlocalmatchingruleswithTHESEone/twocontexts;notunrestrictedANYorall16-variableQUBOs')
    for contexts,_budget in schedule:
        old=next(r['result']for r in screen['records']if r['chart_id']==chart_id
                 and r['result']['paired']and r['result']['context_axes']==contexts)
        if old['surviving_rules_count_exact']!=old['possible_local_rules']:
            raise ValueError('recorded inherited-cut diagnostic changed')
        if prepare(chart,contexts,paired=True)['possible_local_rules']!=old['possible_local_rules']:
            raise ValueError('context matching rule count changed')
    started=time.monotonic()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.start()
        for contexts,budget in schedule:
            # Native Farkas cuts transfer across contexts only by reprojecting
            # all literal zero words. The oracle independently replays them.
            result=solve(chart,env,seconds=budget,context_axes=contexts,paired=True,seed_conflicts=bank)
            row=dict(context_axes=contexts,paired=True,result=result)
            report['records'].append(row)
            bank=unique_native_cuts([*bank,*result['learned_conflicts']])
            # The oracle guard is bounded: keep newest native cuts if sharing
            # across many contextual questions reaches the declared limit.
            bank=bank[-1024:]
            if result['candidate']is not None:
                candidate=result['candidate'];row['independent_candidate_audit']=audit_candidate(candidate)
                row['feasible_metrics']=metrics(candidate)
                improved=polish(candidate,env,seconds=25)
                row['post_feasibility_polish']=improved
                other=improved['candidate'];row['polished_independent_audit']=audit_candidate(other)
                report['candidate']=min((candidate,other),key=shared_leaf_rank)
                report['status']='fresh_paired_context_integer_QUBO_found_NOT_yet_catalog_admitted'
            atomic_json(output,report)
            print('PAIRED_CONTEXT',contexts,result['status'],result['iterations_completed'],
                  'cuts',len(bank),'rules',result['possible_local_rules'],flush=True)
            if report['candidate']is not None:break
    if report['candidate']is None:report['status']='fresh_paired_context_oracles_completed_NO_new_integer_QUBO'
    validate_current_catalog()
    report.update(seconds=time.monotonic()-started,final_native_cut_bank=bank)
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
