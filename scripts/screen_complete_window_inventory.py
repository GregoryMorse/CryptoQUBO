"""Screen every decoder question in a retained dyadic window inventory.

Deduplicates only proven decoder symmetries, not fixed teacher sections.
Mandatory-zero negatives exclude every representative choice. An exact
negative on an equivalent previous question prevents rescheduling it; its
original certificate is replayed, never relabeled as a new chart's proof.
No coefficient cap, integer search, or physical auxiliary is introduced.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.audit_small_chart_ANY_obstructions import audit_chart, replay as replay_mandatory
from scripts.probe_dyadic_coordinate_windows import replay as replay_source
from scripts.probe_small_chart_cube_sat_lp import replay as replay_native
from scripts.polish_streaming_fixed_leaf import atomic_json


def question_inventory(source):
    if source.get('format')!='cryptoqubo.dyadic-two-column-windows.v1':
        raise ValueError('verified dyadic window inventory required')
    questions=[]; positions={}
    for index,row in enumerate(source['window_inventory']):
        chart=row['chart'];key=decoder_geometry_key(chart)
        if key not in positions:
            positions[key]=len(questions)
            questions.append(dict(geometry_key=key,representative_inventory_index=index,
                                  equivalent_inventory_indices=[],chart=chart))
        questions[positions[key]]['equivalent_inventory_indices'].append(index)
    return questions


def previous_negatives(paths,source_loader=None,*,include_mandatory=False):
    anchors={};refs=[]
    for path in paths:
        name=path.as_posix();raw=source_loader(name)if source_loader else(ROOT/path).read_bytes()
        data=json.loads(raw);refs.append(dict(path=name,sha256=hashlib.sha256(raw).hexdigest()))
        for index,row in enumerate(data.get('records',[])):
            mandatory=row.get('mandatory_audit')
            if include_mandatory and mandatory is not None and mandatory.get('proof')is not None:
                if not replay_mandatory(mandatory['chart'],mandatory['proof']):
                    raise ValueError('previous mandatory negative lacks an exact native refutation')
                key=decoder_geometry_key(mandatory['chart'])
                anchors.setdefault(key,dict(path=name,record_index=index,geometry_key=key,
                    negative_kind='exact_mandatory_zero_proof'))
            core=row.get('native_result')or row.get('ANY_result')
            if core is None:continue
            if core['status']not in('exact_ANY_infeasible_for_this_full_decoder_chart',
                    'exact_ANY_chart_infeasible_via_threshold_selector_grammar',
                    'exact_ANY_chart_infeasible_via_quadratic_response_preferences'):continue
            if not replay_native(core)['scoped_negative_verified']:
                raise ValueError('previous negative lacks an exact native refutation')
            key=decoder_geometry_key(core['chart'])
            anchors.setdefault(key,dict(path=name,record_index=index,geometry_key=key))
    return anchors,refs


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('complete window source changed')
    source=json.loads(raw)
    if replay_source(source)!=report['source_inventory_replay']:raise ValueError('window source replay changed')
    inventory=question_inventory(source)
    if inventory!=report['question_inventory']:raise ValueError('complete question inventory changed')
    anchors,refs=previous_negatives([Path(p)for p in report['previous_negative_sources']],source_loader)
    if refs!=report['verified_previous_negative_sources']:raise ValueError('previous negative sources changed')
    if len(report['records'])>len(inventory):raise ValueError('excess screening rows')
    mandatory=old=survivors=0
    for expected,row in zip(inventory,report['records']):
        if any(row[key]!=expected[key]for key in expected):raise ValueError('screened question rebound')
        key=expected['geometry_key']
        if key in anchors:
            if(row['question_status']!='previous_exact_negative_equivalent_question'or
               row.get('previous_negative_anchor')!=anchors[key]or row.get('mandatory_audit')is not None):
                raise ValueError('known negative question rescheduled or rebound')
            old+=1;continue
        audit=row['mandatory_audit']
        if audit['chart']!=expected['chart']:raise ValueError('mandatory audit decoder rebound')
        if audit['proof']is not None:
            if row['question_status']!='exact_mandatory_negative'or not replay_mandatory(audit['chart'],audit['proof']):
                raise ValueError('mandatory full-ANY negative failed replay')
            mandatory+=1
        else:
            if row['question_status']!='unresolved_survivor_NOT_a_leaf':raise ValueError('relaxation overclaimed')
            survivors+=1
    complete=len(report['records'])==len(inventory)
    if (report['status']=='complete_retained_window_question_screen')!=complete:
        raise ValueError('screen completeness overclaimed')
    return dict(retained_readouts_covered=sum(len(q['equivalent_inventory_indices'])for q in inventory),
                unique_decoder_questions=len(inventory),questions_screened=len(report['records']),
                previous_exact_negative_questions_skipped=old,exact_new_mandatory_negatives=mandatory,
                unresolved_surviving_questions=survivors,complete_within_retained_inventory=complete,
                arbitrary_radix_or_dictionary_exhaustion_NOT_claimed=True)


def run(source,output,previous=(),*,seconds=240):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=600:raise ValueError('fresh bounded complete-inventory screen required')
    raw=source.read_bytes();data=json.loads(raw);source_replay=replay_source(data)
    inventory=question_inventory(data);anchors,refs=previous_negatives(previous);records=[];started=time.monotonic()
    last_checkpoint=started
    def report(status):
        return dict(format='cryptoqubo.complete-window-question-screen.v1',status=status,
            source=dict(path=source.as_posix(),sha256=hashlib.sha256(raw).hexdigest()),
            source_inventory_replay=source_replay,question_inventory=inventory,
            previous_negative_sources=[p.as_posix()for p in previous],verified_previous_negative_sources=refs,
            records=records,verified_candidate_parent_portfolio=data.get('verified_candidate_parent_portfolio',[]),
            coefficient_cap_before_feasibility=False,public_catalog_mutated=False,
            uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for question in inventory:
            if time.monotonic()-started>=seconds:break
            row=dict(question,candidate=None);key=question['geometry_key']
            if key in anchors:
                row.update(question_status='previous_exact_negative_equivalent_question',
                           previous_negative_anchor=anchors[key],mandatory_audit=None)
            else:
                audit=audit_chart(question['chart'],env)
                row.update(mandatory_audit=audit,question_status='exact_mandatory_negative'if audit['proof']is not None
                           else'unresolved_survivor_NOT_a_leaf')
            records.append(row)
            if time.monotonic()-last_checkpoint>2:
                atomic_json(output,report('running'));last_checkpoint=time.monotonic()
            print('SCREEN',question['chart']['modulus'],len(records),len(inventory),row['question_status'],flush=True)
    result=report('complete_retained_window_question_screen'if len(records)==len(inventory)
                  else'partial_retained_window_question_screen_NOT_exhaustion')
    result['independent_replay']=replay(result);atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--previous-negatives',type=Path,nargs='*',default=[])
    p.add_argument('--seconds',type=float,default=240);a=p.parse_args()
    run(a.source,a.output,a.previous_negatives,seconds=a.seconds)
