"""Cap-free fresh separators after exact decoder-only order-two quotienting."""
from pathlib import Path
import argparse,hashlib,json,sys,time,math
from itertools import combinations
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.order_two_decoder_quotient import (
    quotient_chart,recode_pure_cyclic_block,complete_local_integer_radices,bijective_dyadic_state_radices)
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.audit_small_chart_ANY_obstructions import audit_chart,replay as replay_mandatory
from scripts.solve_active_native_chart import solve as feasibility,replay as replay_feasibility
from scripts.probe_small_chart_ANY_sections import solve_ANY
from scripts.probe_small_NAE_merge_charts import solve_chart,chart_key
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.search_threshold_native_frontier import same_decoder
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,complement_shared_leaf,inverse_leaf_fingerprint


def inventory(source,*,pure_cyclic=False,record_indices=None,whole_port_radices=False,local_radix_indices=None,
        use_verified_source_parent=False,bijective_state_codes=False,target_local_digits=None,explicit_local_radices=None,
        encoder_mode='canonical',drop_state_position=None,affine_bases=None,prefix_local_shear=None):
    result=[];seen={}
    if pure_cyclic and not use_verified_source_parent and(record_indices is None or not 1<=len(record_indices)<=8):raise ValueError('explicit bounded cyclic source records required')
    if whole_port_radices and not pure_cyclic:raise ValueError('whole-port radix search requires cyclic mode')
    if bijective_state_codes and not whole_port_radices:raise ValueError('bijective state bases require whole-port radix mode')
    if target_local_digits is not None and(type(target_local_digits)is not int or not 1<=target_local_digits<=6 or not whole_port_radices or bijective_state_codes):
        raise ValueError('target digit count requires non-bijective whole-port mode')
    if explicit_local_radices is not None and(not whole_port_radices or bijective_state_codes or not 1<=len(explicit_local_radices)<=64):
        raise ValueError('bounded explicit whole-port radix family required')
    if (encoder_mode!='canonical'or drop_state_position is not None or affine_bases is not None or prefix_local_shear is not None)and not whole_port_radices:
        raise ValueError('local encoder controls require whole-port mode')
    if use_verified_source_parent:
        if record_indices is not None:raise ValueError('choose a verified parent OR source records')
        parent=source['source_parent'];checked=verify_shared_leaf(parent)
        original=dict(parent,mapped_source_zero_words=checked['all_zero_words'],
            source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent),
                construction_type='verified_parent_then_local_state_recode'))
        inputs=[(-2,0,original)]
    elif record_indices is None:
        inputs=[(e,i,old['chart'])for e,p in enumerate(source['enrichment_plans'])for i,old in enumerate(p['window_inventory'])]
    else:
        if len(set(record_indices))!=len(record_indices)or any(type(i)is not int or not 0<=i<len(source['records'])for i in record_indices):
            raise ValueError('distinct literal source record indices required')
        inputs=[(-1,i,source['records'][i]['chart'])for i in record_indices]
    for e,i,original in inputs:
        proposals=[]
        if pure_cyclic:
            m=original['modulus'];L=original['left_weights'];R=original['right_weights']
            pools=([j for j,(a,b)in enumerate(zip(L,R))if a and not b],
                   [j for j,(a,b)in enumerate(zip(L,R))if b and not a])
            for side,pool in enumerate(pools):
                if whole_port_radices:
                    if not 2<=len(pool)<=6:continue
                    order=m//math.gcd(m,*[(L if side==0 else R)[j]for j in pool])
                    if not 2<=order<=16:continue
                    digits=len(pool)if target_local_digits is None else target_local_digits
                    radices=([tuple(w)for w in explicit_local_radices]if explicit_local_radices is not None else
                             bijective_dyadic_state_radices(order)if bijective_state_codes else
                             complete_local_integer_radices(order,digits))
                    if explicit_local_radices is not None and any(len(w)!=digits for w in radices):
                        raise ValueError('explicit state radix has wrong target width')
                    indices=list(range(len(radices)))if local_radix_indices is None else local_radix_indices
                    if len(set(indices))!=len(indices)or any(type(i)is not int or not 0<=i<len(radices)for i in indices):
                        raise ValueError('literal complete local radix indices required')
                    bases=list(range(order))if affine_bases is None else affine_bases
                    if len(set(bases))!=len(bases)or not bases or any(type(b)is not int or not 0<=b<order for b in bases):
                        raise ValueError('literal distinct cyclic affine bases required')
                    for j in indices:
                        for base in bases:
                            proposals.append(recode_pure_cyclic_block(original,pool,mode='radix',base=base,local_radix=radices[j],
                                encoder_mode=encoder_mode,drop_state_position=drop_state_position,prefix_local_shear=prefix_local_shear))
                    continue
                for states in combinations(pool,3):
                    order=m//math.gcd(m,*[(L if side==0 else R)[j]for j in states])
                    if not 2<=order<=8:continue
                    modes=['binary']+(['simplex']if order<=4 else[])
                    for mode in modes:
                        for base in range(order):
                            chart,proof=recode_pure_cyclic_block(original,states,mode=mode,base=base)
                            if chart['variables']<=original['variables']:proposals.append((chart,proof))
        else:
            quotient=quotient_chart(original)
            if quotient is not None:proposals.append(quotient)
        for chart,proof in proposals:
            geometry=decoder_geometry_key(chart);key=chart_key(chart)if pure_cyclic else geometry
            if key not in seen:
                seen[key]=len(result);result.append(dict(chart=chart,proof=proof,geometry_key=geometry,source_windows=[]))
            result[seen[key]]['source_windows'].append([e,i])
    if pure_cyclic:result.sort(key=lambda row:(row['chart']['variables'],row['geometry_key'],chart_key(row['chart'])))
    return result


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('composed quotient source changed')
    questions=inventory(json.loads(raw),**report.get('inventory_parameters',{}))
    if questions!=report['question_inventory']:raise ValueError('composed arithmetic quotient changed')
    selected=list(range(min(len(questions),report['maximum_questions'])))
    if [r['question_index']for r in report['records']]!=selected[:len(report['records'])]:raise ValueError('quotient question rebound')
    negative=positive=fixed=0
    for row in report['records']:
        q=questions[row['question_index']];audit=row['mandatory_audit']
        if audit['chart']!=q['chart']or row['chart']!=q['chart']:raise ValueError('quotient audit decoder changed')
        if audit['proof']is not None:
            if not replay_mandatory(q['chart'],audit['proof']):raise ValueError('quotient mandatory refutation invalid')
            if row['feasibility']is not None or row['candidate']is not None or row.get('ANY_feasibility')is not None:raise ValueError('refuted quotient emitted a candidate')
            negative+=1
        else:
            if chart_key(row['feasibility']['chart'])!=chart_key(q['chart']):raise ValueError('quotient feasibility decoder changed')
            fixed+=int(replay_feasibility(row['feasibility'])['exact_fixed_code_negative'])
        point=row['candidate']
        if point is not None:
            any_result=row.get('ANY_feasibility')
            if any_result is not None:
                if (row['feasibility']['candidate']is not None or any_result.get('candidate')is None or
                    not same_decoder(any_result['chart'],q['chart'])or
                    inverse_leaf_fingerprint(point)!=inverse_leaf_fingerprint(any_result['candidate'])):
                    raise ValueError('unrestricted quotient ANY feasibility rebound')
                expected_care=any_result['selected_zero_words_before_polish']
            else:
                if row['feasibility']['candidate']is None:raise ValueError('quotient polish preceded feasibility')
                expected_care=q['chart']['mapped_source_zero_words']
            vector=verify_shared_leaf(point)
            if vector['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('quotient positive oracles disagree')
            care,_=teacher_words_in_current_frame(point,vector['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            actual=complement_shared_leaf(point,mask)if mask else point
            if not same_decoder(actual,q['chart']):raise ValueError('quotient positive decoder changed')
            if care!=sorted(w^mask for w in expected_care):raise ValueError('quotient witness face changed')
            positive+=1
        elif row.get('ANY_feasibility')is not None:
            if row['ANY_feasibility'].get('candidate')is not None or not same_decoder(row['ANY_feasibility']['chart'],q['chart']):
                raise ValueError('quotient ANY result changed')
    complete=len(report['records'])==len(selected)
    if (report['status']=='finite_composed_order_two_quotient_tests_complete')!=complete:
        raise ValueError('quotient test completeness overclaimed')
    result=dict(unique_arithmetic_quotients=len({q['geometry_key']for q in questions}),tested_questions=len(report['records']),
        exact_mandatory_negatives=negative,exact_fixed_teacher_negatives=fixed,integer_positives=positive,
        no_infeasibility_propagation_back_to_the_larger_chart=True)
    if report.get('unbounded_ANY_budget_per_failed_chart',0):
        result['unrestricted_ANY_attempts']=sum(r.get('ANY_feasibility')is not None for r in report['records'])
        result['ANY_recovered_integer_positives']=sum(r.get('ANY_feasibility')is not None and r['candidate']is not None for r in report['records'])
    return result


def run(source,output,*,seconds=240,maximum=256,pure_cyclic=False,record_indices=None,
        whole_port_radices=False,local_radix_indices=None,use_verified_source_parent=False,bijective_state_codes=False,
        target_local_digits=None,explicit_local_radices=None,any_seconds=0,
        encoder_mode='canonical',drop_state_position=None,affine_bases=None,prefix_local_shear=None):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=600 or not 1<=maximum<=256:raise ValueError('fresh bounded quotient probe required')
    if not 0<=any_seconds<=30:raise ValueError('bounded optional unrestricted ANY budget required')
    raw=source.read_bytes();data=json.loads(raw);parameters=dict(pure_cyclic=pure_cyclic,record_indices=record_indices,
        whole_port_radices=whole_port_radices,local_radix_indices=local_radix_indices,
        use_verified_source_parent=use_verified_source_parent,bijective_state_codes=bijective_state_codes,
        target_local_digits=target_local_digits,explicit_local_radices=explicit_local_radices,
        encoder_mode=encoder_mode,drop_state_position=drop_state_position,affine_bases=affine_bases)
    if prefix_local_shear is not None:parameters['prefix_local_shear']=prefix_local_shear
    questions=inventory(data,**parameters);records=[];started=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for index,question in enumerate(questions[:maximum]):
            if time.monotonic()-started>=seconds:break
            chart=question['chart'];audit=audit_chart(chart,env)
            row=dict(question_index=index,chart=chart,mandatory_audit=audit,feasibility=None,candidate=None)
            if audit['proof']is None:
                row['feasibility']=feasibility(chart,env,seconds=2)
                if row['feasibility']['candidate']is not None:
                    row['polish']=solve_chart(chart,env,time.monotonic()+8,seed=row['feasibility']['candidate'],maxQ_seconds=5)
                    row['candidate']=row['polish']['candidate']
                elif any_seconds:
                    remaining=seconds-(time.monotonic()-started)
                    if remaining>=.1:
                        row['ANY_feasibility']=solve_ANY(chart,env,seconds=min(any_seconds,remaining))
                        row['candidate']=row['ANY_feasibility']['candidate']
            records.append(row)
            print('COMPOSED_QUOTIENT',index,chart['variables'],audit['status'],
                  None if row['candidate']is None else metrics(row['candidate']),flush=True)
    report=dict(format='cryptoqubo.composed-order-two-decoder-quotients.v1',
        status='finite_composed_order_two_quotient_tests_complete'if len(records)==min(maximum,len(questions))else'partial_quotient_tests_NOT_exhaustion',
        source=dict(path=source.as_posix(),sha256=hashlib.sha256(raw).hexdigest()),question_inventory=questions,
        inventory_parameters=parameters,
        unbounded_ANY_budget_per_failed_chart=any_seconds,
        maximum_questions=maximum,records=records,verified_candidate_parent_portfolio=(
            [data['source_parent']]if use_verified_source_parent else data.get('verified_candidate_parent_portfolio',[])),
        upstream_inventory_is_a_hypothesis_NOT_a_proof=True,public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    report['independent_replay']=replay(report);atomic_json(output,report);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=240)
    p.add_argument('--maximum',type=int,default=256);p.add_argument('--pure-cyclic',action='store_true')
    p.add_argument('--source-record-indices',type=int,nargs='+');p.add_argument('--whole-port-radices',action='store_true')
    p.add_argument('--local-radix-indices',type=int,nargs='+');p.add_argument('--verified-source-parent',action='store_true')
    p.add_argument('--bijective-state-codes',action='store_true')
    p.add_argument('--target-local-digits',type=int);p.add_argument('--explicit-local-radices',help='JSON array of explicit complete local digit sets')
    p.add_argument('--any-seconds',type=float,default=0)
    p.add_argument('--encoder-mode',choices=('canonical','nearest_parent_projection'),default='canonical')
    p.add_argument('--drop-state-position',type=int);p.add_argument('--affine-bases',type=int,nargs='+')
    p.add_argument('--prefix-local-shear',help='JSON residual-group shifts in kept-coordinate order; no energy invariance assumed')
    a=p.parse_args()
    run(a.source,a.output,seconds=a.seconds,maximum=a.maximum,pure_cyclic=a.pure_cyclic,record_indices=a.source_record_indices,
        whole_port_radices=a.whole_port_radices,local_radix_indices=a.local_radix_indices,
        use_verified_source_parent=a.verified_source_parent,bijective_state_codes=a.bijective_state_codes,
        target_local_digits=a.target_local_digits,
        explicit_local_radices=None if a.explicit_local_radices is None else json.loads(a.explicit_local_radices),any_seconds=a.any_seconds,
        encoder_mode=a.encoder_mode,drop_state_position=a.drop_state_position,affine_bases=a.affine_bases,
        prefix_local_shear=None if a.prefix_local_shear is None else json.loads(a.prefix_local_shear))
