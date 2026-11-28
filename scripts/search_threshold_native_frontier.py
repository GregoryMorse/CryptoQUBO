"""Source-bound native ANY search with class-wise threshold circuit cuts.

Replays and reuses existing universal cube/Farkas clauses. Classifier cuts
are stored separately and are sound ONLY in the WLOG response-selector
grammar. A final negative additionally requires exact circuit/Farkas checks
and a portable RUP refutation. Positives remain full-cube integer QUBOs.
"""
from pathlib import Path
import argparse,copy,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_native_energy_ANY import native_chart
from scripts.probe_window_ANY_frontier import select
from scripts.probe_small_chart_cube_sat_lp import context,run as search,replay as replay_native
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict
from scripts.probe_small_NAE_merge_charts import solve_chart
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,complement_shared_leaf,metrics


def same_decoder(a,b):
    for key in('modulus','variables','left_offset','right_offset','left_weights','right_weights'):
        x,y=a[key],b[key]
        if isinstance(y,(list,tuple)):x,y=list(x),list(y)
        if x!=y:return False
    return True


def load_warm(chart,paths,source_loader=None,*,active_equality_positions=True,preserve_classifiers=True):
    F,valid,words,groups,selectors,clauses,digest=context(chart)
    cubes=[];rays=[];seen=set();sources=[];preferences=[];preference_seen=set();classifiers=[];classifier_seen=set()
    def add(proof,is_cube=False):
        p=copy.deepcopy(proof)
        contradiction=verify_farkas_conflict(F,(~valid).astype('int64'),F,p)
        p['strict_integer_contradiction']=contradiction
        p['learned_clause']=[-selectors[w]for w in p['zero_rows']]
        identity=tuple(sorted(p['learned_clause']))
        if identity in seen:return
        seen.add(identity);(cubes if is_cube else rays).append(p)
    for path in paths:
        relative=path.as_posix();raw=source_loader(relative)if source_loader else(ROOT/path).read_bytes()
        data=json.loads(raw);before=(len(cubes),len(rays));preferences_before=len(preferences);classifiers_before=len(classifiers)
        rows=data.get('records',[])
        if 'context_sha256'in data and 'chart'in data:rows=[dict(native_result=data)]
        for row in rows:
            native=row.get('ANY_result')or row.get('native_partial_face_proof')or row.get('native_result')
            if native is not None and same_decoder(native['chart'],chart):
                replay_native(native)
                for p in native['exact_cube_cuts']:add(p,True)
                for p in native['exact_Farkas_conflicts']:add(p)
                for p in native.get('exact_preference_conflicts',[]):
                    identity=tuple(sorted(p['learned_clause']))
                    if identity not in preference_seen:
                        preference_seen.add(identity);preferences.append(copy.deepcopy(p))
                if preserve_classifiers:
                    for p in native.get('exact_classifier_conflicts',[]):
                        identity=tuple(sorted(p['learned_clause']))
                        if identity not in classifier_seen:
                            classifier_seen.add(identity);classifiers.append(copy.deepcopy(p))
            f=row.get('feasibility')
            if f is not None and f.get('exact_farkas')is not None and same_decoder(f['chart'],chart):
                from scripts.solve_active_native_chart import replay as replay_active
                replay_active(f)
                old=f['exact_farkas']
                # Active-LP equality indices address required_zero_words,
                # NOT native cube words. Legacy passthrough is replay-only
                # for sealed reports that recorded the old discarded subset.
                care=f['required_zero_words']
                p=dict(gap_rows=[i for i,w in old['inequality_weights']],
                    gap_weights=[w for i,w in old['inequality_weights']],
                    zero_rows=[care[i]if active_equality_positions else i for i,w in old['equality_weights']],
                    zero_weights=[w for i,w in old['equality_weights']],
                    recovery_method='reused_exact_active_native_Farkas')
                # Only the ordinary semantic gap may justify an ANY cut.
                # A stronger strict-code ray is retained only if it still
                # gives a positive contradiction after weakening its RHS.
                try:add(p)
                except ValueError:continue
        source=dict(path=relative,sha256=hashlib.sha256(raw).hexdigest(),
            unique_cube_clauses_loaded=len(cubes)-before[0],unique_Farkas_clauses_loaded=len(rays)-before[1])
        if len(preferences)>preferences_before:source['unique_preference_clauses_loaded']=len(preferences)-preferences_before
        if len(classifiers)>classifiers_before:source['unique_classifier_clauses_loaded']=len(classifiers)-classifiers_before
        sources.append(source)
    warm=dict(status='unresolved_NOT_infeasibility',chart=copy.deepcopy(chart),context_sha256=digest,
        exact_cube_cuts=cubes,exact_Farkas_conflicts=rays,SAT_proof_RUP_lines=[],candidate=None)
    if preferences:
        from compiler.fiber_response_preferences import compile_preferences
        warm.update(quadratic_preference_grammar=compile_preferences(groups,chart['variables']),
                    exact_preference_conflicts=preferences)
    if classifiers:
        from compiler.fiber_threshold_classes import compile_fiber_classes
        warm.update(threshold_selector_grammar=compile_fiber_classes(groups,chart['variables']),
                    exact_classifier_conflicts=classifiers)
    replay_native(warm);return warm,sources


def select_portfolio(source,maximum,source_indices=None):
    if source_indices is None:return select(source,maximum)
    ranked,inventory=select(source,len(source['records']))
    if(len(set(source_indices))!=len(source_indices)or not 1<=len(source_indices)<=maximum or
       any(type(i)is not int for i in source_indices)):
        raise ValueError('distinct explicit source question indices required')
    chosen=[item for item in ranked if item['source_record_index']in set(source_indices)]
    if {r['source_record_index']for r in chosen}!=set(source_indices):
        raise ValueError('explicit source question unavailable or already excluded')
    return chosen,inventory


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('threshold portfolio source changed')
    source=json.loads(raw);selected,inventory=select_portfolio(source,len(report['selected_chart_records']),
        report.get('explicit_source_record_indices'))
    if selected!=report['selected_chart_records']or inventory!=report['source_chart_inventory']:
        raise ValueError('threshold portfolio selection changed')
    chosen={r['source_record_index']for r in selected};seen=set();positives=negatives=0
    for row in report['records']:
        index=row['source_record_index']
        if index not in chosen or index in seen:raise ValueError('unknown or repeated threshold source chart')
        seen.add(index);chart,_,_,_,_=native_chart(source['records'][index]['chart'])
        translation=report.get('active_Farkas_equality_translation')
        if translation not in(None,'required_zero_words_positions.v1'):raise ValueError('unknown active Farkas translation')
        warm,sources=load_warm(chart,[Path(p)for p in report['warm_sources']],source_loader,
            active_equality_positions=translation is not None,
            preserve_classifiers=report.get('retained_classifier_conflicts_from_warm_sources',False))
        if sources!=row['verified_warm_sources']:raise ValueError('warm sources or reused counts changed')
        core=row['native_result']
        if not same_decoder(core['chart'],chart):raise ValueError('threshold search decoder changed')
        for field in('exact_cube_cuts','exact_Farkas_conflicts'):
            wanted={tuple(sorted(p['learned_clause']))for p in warm[field]}
            actual={tuple(sorted(p['learned_clause']))for p in core[field]}
            if not wanted<=actual:raise ValueError('verified warm clauses were lost')
        wanted={tuple(sorted(p['learned_clause']))for p in warm.get('exact_preference_conflicts',[])}
        actual={tuple(sorted(p['learned_clause']))for p in core.get('exact_preference_conflicts',[])}
        if not wanted<=actual:raise ValueError('verified preference clauses were lost')
        wanted={tuple(sorted(p['learned_clause']))for p in warm.get('exact_classifier_conflicts',[])}
        actual={tuple(sorted(p['learned_clause']))for p in core.get('exact_classifier_conflicts',[])}
        if not wanted<=actual:raise ValueError('verified classifier clauses were lost')
        result=replay_native(core);negatives+=int(result['scoped_negative_verified'])
        point=row.get('candidate')
        if point is not None:
            seed=core['candidate']
            if seed is None:raise ValueError('threshold polish has no verified integer seed')
            audit=verify_shared_leaf(point)
            if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('threshold polished cube differs')
            care,_=teacher_words_in_current_frame(point,audit['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if care!=sorted(w^mask for w in seed['mapped_source_zero_words']):raise ValueError('threshold polished face changed')
            actual=complement_shared_leaf(point,mask)if mask else point
            if not same_decoder(actual,seed):raise ValueError('threshold polished decoder changed')
            positives+=1
    if seen!=chosen:raise ValueError('terminal threshold portfolio omitted a selected chart')
    return dict(threshold_native_charts_replayed=len(seen),integer_positives_replayed=positives,
        exact_fixed_chart_ANY_negatives_via_WLOG_grammar_replayed=negatives,
        global_radix_or_variable_minimality_NOT_claimed=True)


def validate_limits(seconds,maximum,maximum_models,maximum_lps,maximum_circuits):
    if not 1<=seconds<=120:
        raise ValueError('native section search seconds must be in [1,120]')
    if not 1<=maximum<=8 or not 1<=maximum_models<=20000 or not 1<=maximum_lps<=2000:
        raise ValueError('bounded native portfolio/model/LP limits required')
    if not 0<=maximum_circuits<=8192:
        raise ValueError('classifier circuit bank must be in [0,8192]')


def run(source,output,warm_sources,*,seconds=60,maximum=2,maximum_models=5000,maximum_lps=200,maximum_circuits=4096,
        quadratic_preferences=False,source_indices=None):
    validate_limits(seconds,maximum,maximum_models,maximum_lps,maximum_circuits)
    import gurobipy as gp
    if output.exists()or not 1<=maximum<=8:raise ValueError('fresh bounded threshold frontier required')
    raw=source.read_bytes();data=json.loads(raw);selected,inventory=select_portfolio(data,maximum,source_indices);records=[]
    for item in selected:
        index=item['source_record_index'];chart,_,_,_,_=native_chart(data['records'][index]['chart'])
        warm,sources=load_warm(chart,warm_sources)
        core=search(chart,output.with_name(output.stem+f'_core_{index}.json'),seconds=seconds,
            warm_native=warm,use_threshold_grammar=not quadratic_preferences or bool(warm.get('exact_classifier_conflicts')),maximum_models=maximum_models,
            maximum_lps=maximum_lps,maximum_classifier_circuits=maximum_circuits,
            use_quadratic_preferences=quadratic_preferences)
        row=dict(item,verified_warm_sources=sources,native_result=core,candidate=core['candidate'])
        if row['candidate']is not None:
            with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
                row['polish_after_integer_feasibility']=solve_chart(row['candidate'],env,time.monotonic()+10,
                    seed=row['candidate'],maxQ_seconds=7,secondary=False)
            row['candidate']=row['polish_after_integer_feasibility']['candidate']
        records.append(row);atomic_json(output,dict(status='running',records=records))
        print('THRESHOLD_FRONTIER',chart['modulus'],chart['variables'],index,core['status'],
            'models',core['SAT_models_examined'],'classifier_checks',core['classifier_checks'],
            'preference_checks',core['preference_checks'],
            'native_LPs',core['LPs_solved'],None if row['candidate']is None else metrics(row['candidate']),flush=True)
    result=dict(format='cryptoqubo.threshold-native-frontier.v1',status='finite_threshold_native_frontier_complete',
        active_Farkas_equality_translation='required_zero_words_positions.v1',
        retained_classifier_conflicts_from_warm_sources=True,explicit_source_record_indices=source_indices,
        source=dict(path=source.as_posix(),sha256=hashlib.sha256(raw).hexdigest()),
        warm_sources=[p.as_posix()for p in warm_sources],records=records,
        shared_quadratic_response_preferences_used=quadratic_preferences,
        source_chart_inventory=inventory,selected_chart_records=selected,
        verified_candidate_parent_portfolio=data.get('verified_candidate_parent_portfolio',[]),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    result['independent_replay']=replay(result);atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--warm-sources',type=Path,nargs='*',default=[])
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--maximum',type=int,default=2)
    p.add_argument('--maximum-models',type=int,default=5000);p.add_argument('--maximum-lps',type=int,default=200)
    p.add_argument('--maximum-circuits',type=int,default=4096)
    p.add_argument('--quadratic-preferences',action='store_true')
    p.add_argument('--source-indices',type=int,nargs='+');a=p.parse_args()
    run(a.source,a.output,a.warm_sources,seconds=a.seconds,maximum=a.maximum,maximum_models=a.maximum_models,
        maximum_lps=a.maximum_lps,maximum_circuits=a.maximum_circuits,quadratic_preferences=a.quadratic_preferences,
        source_indices=a.source_indices)
