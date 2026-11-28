"""Finite cap-free window tests after one nonlinear dictionary enrichment.

Both residue readouts must cancel the extra source-basis dimension exactly.
Only selected visible decoder bits are emitted. Previously refuted decoder
questions may be excluded only through a replayed complete-inventory proof.
No parent energy is projected, and no uniform or optimal family is claimed.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.enriched_dyadic_dictionary import enriched_dictionary
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.probe_dyadic_coordinate_windows import compile_windows,replay as replay_source
from scripts.close_complete_window_inventory import replay as replay_closure
from scripts.screen_complete_window_inventory import previous_negatives
from scripts.probe_window_ANY_frontier import select as rank_questions
from scripts.audit_small_chart_ANY_obstructions import audit_chart,replay as replay_mandatory
from scripts.solve_active_native_chart import solve as feasibility,replay as replay_feasibility
from scripts.probe_small_NAE_merge_charts import solve_chart,chart_key
from scripts.search_threshold_native_frontier import same_decoder
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,complement_shared_leaf,metrics


def load_sources(source_path,closure_path,source_loader=None):
    read=lambda name:source_loader(name)if source_loader else(ROOT/name).read_bytes()
    raw=read(source_path);source=json.loads(raw);checked=replay_source(source);excluded=set();closed_ref=None
    if closure_path is not None:
        closed_raw=read(closure_path);closed=json.loads(closed_raw);replay_closure(closed,source_loader)
        screen=json.loads(read(closed['screen']['path']))
        if screen['source']!=dict(path=source_path,sha256=hashlib.sha256(raw).hexdigest()):
            raise ValueError('excluded closure belongs to another source inventory')
        excluded={decoder_geometry_key(row['chart'])for row in source['window_inventory']}
        closed_ref=dict(path=closure_path,sha256=hashlib.sha256(closed_raw).hexdigest())
    return source,dict(path=source_path,sha256=hashlib.sha256(raw).hexdigest()),checked,closed_ref,excluded


def plan(parent,spec,parameters,excluded,maximum):
    data=enriched_dictionary(parent,spec,extra_columns=parameters['extra_columns'])
    inventory,stats=compile_windows(parent,data,**parameters);novel=[];seen=set()
    for index,row in enumerate(inventory):
        key=decoder_geometry_key(row['chart'])
        if key in excluded or key in seen:continue
        seen.add(key);novel.append(index)
    selected,questions=rank_questions(dict(records=[dict(chart=inventory[i]['chart'])for i in novel]),maximum)
    indices=[novel[row['source_record_index']]for row in selected]
    return dict(spec=spec,dictionary_metadata=data[5],window_inventory=inventory,compilation_statistics=stats,
                novel_question_inventory_indices=novel,novel_question_statistics=questions,selected_inventory_indices=indices)


def replay(report,source_loader=None):
    source,ref,checked,closed_ref,excluded=load_sources(report['source']['path'],
        None if report['prior_exact_closure']is None else report['prior_exact_closure']['path'],source_loader)
    if ref!=report['source']or checked!=report['source_replay']or closed_ref!=report['prior_exact_closure']:
        raise ValueError('enriched source bindings changed')
    anchors,negative_refs=previous_negatives([Path(p)for p in report.get('additional_negative_sources',[])],source_loader,
        include_mandatory=report.get('additional_sources_include_mandatory_proofs',False))
    if negative_refs!=report.get('verified_additional_negative_sources',[]):raise ValueError('enriched negative sources changed')
    excluded|=set(anchors)
    runs=[plan(source['source_parent'],spec,report['compilation_parameters'],excluded,report['maximum_per_enrichment'])
          for spec in report['enrichment_specs']]
    if runs!=report['enrichment_plans']:raise ValueError('enriched dictionary or window inventory changed')
    expected=[(e,i)for e,r in enumerate(runs)for i in r['selected_inventory_indices']];seen=[];positive=mandatory=fixed=0
    for row in report['records']:
        identity=(row['enrichment_index'],row['inventory_index'])
        if identity not in expected or identity in seen:raise ValueError('unknown or duplicate enriched test')
        seen.append(identity);chart=runs[identity[0]]['window_inventory'][identity[1]]['chart']
        if chart_key(chart)!=chart_key(row['chart']):raise ValueError('enriched decoder changed')
        audit=row['mandatory_audit']
        if audit['chart']!=chart:raise ValueError('enriched mandatory audit changed')
        if audit['proof']is not None:
            if not replay_mandatory(chart,audit['proof']):raise ValueError('enriched mandatory negative invalid')
            mandatory+=1
            if row['feasibility']is not None or row['candidate']is not None:raise ValueError('refuted chart emitted a candidate')
        else:
            f=row['feasibility']
            if chart_key(f['chart'])!=chart_key(chart):raise ValueError('enriched feasibility rebound')
            fixed+=int(replay_feasibility(f)['exact_fixed_code_negative'])
        point=row['candidate']
        if point is not None:
            if row['feasibility']['candidate']is None:raise ValueError('enriched polish preceded feasibility')
            vector=verify_shared_leaf(point)
            if vector['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('enriched integer audits disagree')
            care,_=teacher_words_in_current_frame(point,vector['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if care!=sorted(word^mask for word in chart['mapped_source_zero_words']):raise ValueError('enriched witness face changed')
            actual=complement_shared_leaf(point,mask)if mask else point
            if not same_decoder(actual,chart):raise ValueError('enriched polished decoder changed')
            positive+=1
    if report['status']=='finite_enriched_dyadic_window_tests_complete'and seen!=expected:
        raise ValueError('enriched test completeness overclaimed')
    return dict(nonlinear_enrichments_replayed=len(runs),new_arithmetic_windows=sum(len(r['window_inventory'])for r in runs),
        new_decoder_questions=sum(len(r['novel_question_inventory_indices'])for r in runs),
        tested_windows=len(seen),exact_mandatory_negatives=mandatory,exact_fixed_teacher_negatives=fixed,
        integer_positive_leaves=positive,unrestricted_ANY_or_global_radix_exhaustion_NOT_claimed=True)


def run(source_path,output,specs,*,closure_path=None,seconds=240,maximum=32,extra_columns=64,negative_paths=(),
        reuse_mandatory=False):
    import gurobipy as gp
    if output.exists()or not 1<=len(specs)<=4 or not 1<=maximum<=64 or not 1<=seconds<=600:
        raise ValueError('fresh bounded nonlinear enrichment pilot required')
    source,ref,checked,closed_ref,excluded=load_sources(source_path.as_posix(),None if closure_path is None else closure_path.as_posix())
    anchors,negative_refs=previous_negatives(negative_paths,include_mandatory=reuse_mandatory);excluded|=set(anchors)
    parent=source['source_parent'];parameters=dict(extra_columns=extra_columns,per_window=0,removed_width=3)
    runs=[plan(parent,spec,parameters,excluded,maximum)for spec in specs];records=[];started=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for e,run_data in enumerate(runs):
            for index in run_data['selected_inventory_indices']:
                if time.monotonic()-started>=seconds:break
                chart=run_data['window_inventory'][index]['chart'];mandatory=audit_chart(chart,env)
                row=dict(enrichment_index=e,inventory_index=index,chart=chart,mandatory_audit=mandatory,feasibility=None,candidate=None)
                if mandatory['proof']is None:
                    row['feasibility']=feasibility(chart,env,seconds=2)
                    if row['feasibility']['candidate']is not None:
                        row['polish']=solve_chart(chart,env,time.monotonic()+8,seed=row['feasibility']['candidate'],maxQ_seconds=6)
                        row['candidate']=row['polish']['candidate']
                records.append(row);atomic_json(output,dict(status='running',records=records))
                print('ENRICHED_WINDOW',e,index,chart['variables'],'mandatory_negative',mandatory['proof']is not None,
                    None if row['feasibility']is None else row['feasibility']['status'],
                    None if row['candidate']is None else metrics(row['candidate']),flush=True)
    expected=sum(len(r['selected_inventory_indices'])for r in runs)
    result=dict(format='cryptoqubo.enriched-dyadic-windows.v1',
        status='finite_enriched_dyadic_window_tests_complete'if len(records)==expected else'partial_enriched_dyadic_tests_NOT_exhaustion',
        source=ref,source_replay=checked,prior_exact_closure=closed_ref,enrichment_specs=specs,
        additional_negative_sources=[p.as_posix()for p in negative_paths],verified_additional_negative_sources=negative_refs,
        additional_sources_include_mandatory_proofs=reuse_mandatory,
        enrichment_plans=runs,compilation_parameters=parameters,maximum_per_enrichment=maximum,records=records,
        verified_candidate_parent_portfolio=[parent],public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    result['independent_replay']=replay(result);atomic_json(output,result)
    print('ENRICHED_RESULT',result['independent_replay'],flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--closure',type=Path)
    p.add_argument('--specs',required=True,help='JSON array of explicit majority3 or AND2 source-coordinate specs')
    p.add_argument('--seconds',type=float,default=240);p.add_argument('--maximum',type=int,default=32)
    p.add_argument('--extra-columns',type=int,default=64)
    p.add_argument('--additional-negative-sources',type=Path,nargs='*',default=[])
    p.add_argument('--reuse-mandatory-negative-sources',action='store_true');a=p.parse_args()
    run(a.source,a.output,json.loads(a.specs),closure_path=a.closure,seconds=a.seconds,maximum=a.maximum,
        extra_columns=a.extra_columns,negative_paths=a.additional_negative_sources,
        reuse_mandatory=a.reuse_mandatory_negative_sources)
