"""Resume local ambiguity-cell cuts; deduplicate exact decoder symmetries.

Six inequivalent charts represent the eight survivors. If the context-free
four-bit cell does not yield a leaf, also try one explicitly ranked context
bit. Native Farkas proofs are remapped to new selectors, not copied blindly.
"""
from pathlib import Path
import argparse
import copy
from collections import Counter
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.local_pair_section_master import solve,prepare
from compiler.affine_decoder_equivalence import canonical_medium_decoder_witness,apply_decoder_transform
from compiler.lazy_coefficient_polish import polish
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank,inverse_leaf_fingerprint


def context_order(chart):
    p=prepare(chart);preferred=set(chart['mapped_source_zero_words']);scores=[]
    edges={e:i for i,e in enumerate(p['edges'])}
    for axis in range(chart['variables']):
        if axis in p['axes']:continue
        counts={}
        for group in p['groups']:
            chosen=min(group,key=lambda w:(w not in preferred,w.bit_count(),w))
            pair=tuple(sorted(p['local_codes'][w]for w in group));key=(edges[pair],chosen>>axis&1)
            counts.setdefault(key,Counter())[p['local_codes'][chosen]]+=1
        errors=sum(sum(c.values())-max(c.values())for c in counts.values())
        scores.append(dict(axis=axis,teacher_local_rule_disagreements=errors))
    return sorted(scores,key=lambda r:(r['teacher_local_rule_disagreements'],r['axis']))


def run(output,resume_source=None,local_seconds=35,context_seconds=10):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh exact local-cell continuation required')
    if not 1<=local_seconds<=60 or not 0<=context_seconds<=30:raise ValueError('bounded local/context allocations required')
    base=ROOT/'research_results/compact_campaign_20261001';prior_path=base/'round2502/cells.json';prior=json.loads(prior_path.read_bytes())
    source=json.loads((base/'round2496/groups.json').read_bytes())
    if prior['source_catalog_sha256']!=EXPECTED or prior['tested_charts']!=8 or prior['verified_candidates']:
        raise ValueError('completed same-epoch unresolved eight-chart source required')
    charts={r['chart_id']:r['chart']for r in source['records']};classes={};witnesses={}
    for r in prior['records']:
        chart=charts[r['chart_id']];w=canonical_medium_decoder_witness(chart)
        if apply_decoder_transform(chart,w)!=w['canonical_geometry']:raise ValueError('canonical decoder symmetry did not replay')
        key=json.dumps(w['canonical_geometry'],separators=(',',':'));classes.setdefault(key,[]).append(r)
        witnesses[r['chart_id']]=w
    selected=[max(rows,key=lambda r:len(r['result']['learned_conflicts']))for rows in classes.values()]
    if len(selected)!=6:raise ValueError('reviewed six exact medium decoder classes required')
    report=dict(status='local2048_context_continuation_running',source_catalog_sha256=EXPECTED,prior_source_sha256=sha(prior_path),
        canonical_symmetry_witnesses=witnesses,classes=[[r['chart_id']for r in rows]for rows in classes.values()],
        records=[],verified_candidates=[],catalog_mutated=False,
        scope='Sixinequivalent16-portdecoderquestions;cachednativecutsreplayed. '
              'Completefour-bitLOCALrulemasterwhenRUPcloses;oneheuristicallyrankedcontextbitfollow-upNOTallcontextsorANY.')
    resumed={}
    if resume_source is not None:
        prior_resume=json.loads(resume_source.read_bytes())
        if(prior_resume['source_catalog_sha256']!=EXPECTED or prior_resume['tested_decoder_classes']!=6
                or prior_resume['verified_candidates']):raise ValueError('complete same-epoch six-class continuation required')
        resumed={r['chart_id']:r['context_free']for r in prior_resume['records']}
        report['resume_source']=resume_source.relative_to(ROOT).as_posix();report['resume_source_sha256']=sha(resume_source)
    best=compile_shared_inverse_leaf(2048);started=time.monotonic();deadline=started+300
    def retain(point,kind,rule):
        nonlocal best
        point['verification'],point['independent_scalar_audit']=audit(point)
        point.update(local_ambiguity_cell_rule=rule,ancestral_zero_chart_NOT_required=True,source_polynomial_restriction_claimed=False)
        if shared_leaf_rank(point)<shared_leaf_rank(best):
            path=output.parent/f'private2048_{len(report["verified_candidates"])}.json';atomic_json(path,point)
            report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),variables=point['variables'],
                metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),kind=kind,independent_admission_STILL_required=True));best=point
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for old in selected:
            remaining=deadline-time.monotonic()
            if remaining<1:break
            chart=copy.deepcopy(charts[old['chart_id']]);previous=resumed.get(old['chart_id'],old['result'])
            if previous['status']=='THIS_decoder_ALL_LOCAL_cell_rules_exactly_infeasible':
                report['records'].append(dict(chart_id=old['chart_id'],context_free=previous,reused_local_complete_proof=True))
                continue
            result=solve(chart,env,seconds=min(local_seconds,remaining),seed_conflicts=previous['learned_conflicts'])
            row=dict(chart_id=old['chart_id'],context_free=result);report['records'].append(row)
            if result['candidate']is not None:
                point=result['candidate'];rule=next(r['selected_local_patterns']for r in result['iterations']if r['result']['candidate']is not None)
                if deadline-time.monotonic()>8:
                    refined=polish(point,env,seconds=7);row['polish']=refined;point=refined['candidate']
                retain(point,'context_free',dict(axes=result['axes'],patterns=rule))
            elif context_seconds:
                ranking=context_order(chart);row['context_ranking']=ranking;remaining=deadline-time.monotonic()
                if remaining>=1:
                    context=ranking[0]['axis'];conditioned=solve(chart,env,seconds=min(context_seconds,remaining),context_axes=[context],
                        seed_conflicts=result['learned_conflicts']);row['one_context']=conditioned
                    if conditioned['candidate']is not None:
                        point=conditioned['candidate'];rule=next(r['selected_local_patterns']for r in conditioned['iterations']if r['result']['candidate']is not None)
                        retain(point,'one_context',dict(axes=conditioned['axes'],patterns=rule))
            atomic_json(output,report)
            print('RESUMED_LOCAL2048',old['chart_id'][:12],result['status'],result['initial_checked_cuts'],result['iterations_completed'],
                  row.get('one_context',{}).get('status'),flush=True)
    report.update(status='local2048_context_private_gains_NEED_admission'if report['verified_candidates']else
        'local2048_six_class_continuation_complete',seconds=time.monotonic()-started,
        declared_decoder_classes=6,tested_decoder_classes=len(report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--resume-source',type=Path);p.add_argument('--local-seconds',type=float,default=35)
    p.add_argument('--context-seconds',type=float,default=10);a=p.parse_args()
    run(a.output.resolve(),a.resume_source.resolve()if a.resume_source else None,a.local_seconds,a.context_seconds)
