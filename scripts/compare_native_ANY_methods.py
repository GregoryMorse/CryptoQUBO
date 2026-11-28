"""Source-bound comparison of existing cap-free native ANY feasibility tools.

No numerical MIP negative or timeout is an exact infeasibility certificate.
Integer positives receive both independent full-cube audits. Only the
SAT-LP lane can additionally return its replayable scoped refutation.
"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_small_chart_ANY_sections import solve_ANY
from scripts.probe_native_energy_ANY import search_chart,replay_chart,native_chart
from scripts.probe_small_chart_cube_sat_lp import run as run_native,replay as replay_native
from scripts.search_threshold_native_frontier import load_warm,same_decoder
from scripts.audit_small_chart_ANY_obstructions import audit_chart
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,complement_shared_leaf


def partial_anchors(chart,index,source_ref,partial_report,optional_limit=None):
    if partial_report['source']!=source_ref or len(partial_report['records'])!=1:
        raise ValueError('partial energy source does not bind this chart portfolio')
    row=partial_report['records'][0]
    if row['source_record_index']!=index or 'energy_search'not in row:
        raise ValueError('partial energy belongs to another comparison question')
    energy=row['energy_search'];replay_chart(energy)
    _,F,valid,groups,_=native_chart(chart)
    if not same_decoder(energy['chart'],chart):raise ValueError('partial energy decoder changed')
    partial=energy['best_numeric_partial_NOT_a_certificate']
    if partial is None:raise ValueError('saved partial cone point required')
    values=np.asarray(partial['values'],dtype=float)
    if values.shape!=(F.shape[1],)or not np.all(np.isfinite(values)):
        raise ValueError('finite partial coefficient vector required')
    energies=F@values
    if np.any(energies<(~valid).astype(float)-1e-6):raise ValueError('partial point lost its numeric semantic gap')
    preferred=set(partial['selected']);forced=[];optional=[]
    for group in groups:
        if len(group)==1:forced.append(group[0]);continue
        near=[w for w in group if abs(energies[w])<=1e-6]
        if near:optional.append(next((w for w in near if w in preferred),near[0]))
    if optional_limit is not None:
        if type(optional_limit)is not int or not 0<=optional_limit<=512:raise ValueError('bounded optional anchor count required')
        if len(optional)>optional_limit:
            take=np.linspace(0,len(optional)-1,optional_limit,dtype=int)if optional_limit else[]
            optional=[optional[int(i)]for i in take]
    return sorted([*forced,*optional])


def replay(report,source_loader=None):
    read=lambda path:source_loader(path)if source_loader else(ROOT/path).read_bytes()
    ref=report['source'];raw=read(ref['path'])
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('ANY comparison source changed')
    source=json.loads(raw);positive=negative=0
    if report.get('unresolved_or_numeric_negative_is_NOT_exact_infeasibility')is not True:
        raise ValueError('numeric result misrepresented as an exact proof')
    if len(report['records'])!=1:raise ValueError('one source-bound comparison case required')
    row=report['records'][0];index=row['source_record_index']
    if type(index)is not int or not 0<=index<len(source['records']):raise ValueError('comparison source index invalid')
    chart=source['records'][index]['chart'];method=report['method']
    if method=='indicator':result=row['direct_ANY_result']
    elif method=='energy':
        result=row['energy_search'];replay_chart(result)
        if bool(result.get('source_objective_start'))!=bool(report.get('prefer_source_objective')):
            raise ValueError('comparison source-objective mode changed')
    elif method=='sat_lp':
        result=row['native_result'];proof=replay_native(result);negative=int(proof['scoped_negative_verified'])
        warm,bindings=load_warm(chart,[Path(ref['path']),*[Path(p)for p in report.get('additional_warm_sources',[])]],read)
        if row['verified_warm_sources']!=bindings:raise ValueError('comparison warm source binding changed')
        for field in('exact_cube_cuts','exact_Farkas_conflicts'):
            required={tuple(sorted(p['learned_clause']))for p in warm[field]}
            actual={tuple(sorted(p['learned_clause']))for p in result[field]}
            if not required<=actual:raise ValueError('comparison dropped verified warm cuts')
    else:raise ValueError('unreviewed ANY comparison method')
    if report.get('partial_anchor_source')is not None:
        ref_partial=report['partial_anchor_source'];raw_partial=read(ref_partial['path'])
        if hashlib.sha256(raw_partial).hexdigest()!=ref_partial['sha256']:raise ValueError('partial anchor source changed')
        anchors=partial_anchors(chart,index,ref,json.loads(raw_partial),report['partial_anchor_optional_limit'])
        if method=='indicator':
            if anchors!=result.get('additional_required_zero_words',[]):raise ValueError('partial anchor face changed')
        elif method=='sat_lp':
            if(result['chart']['mapped_source_zero_words']!=anchors or
               report.get('partial_phase_hints_do_NOT_restrict_ANY_search')is not True):
                raise ValueError('partial phase hints changed or were made constraints')
        else:raise ValueError('partial source used by an unreviewed method')
    if not same_decoder(result['chart'],chart):raise ValueError('comparison searched decoder changed')
    point=row['candidate']
    if (point is None)!=(result.get('candidate')is None):raise ValueError('comparison candidate presence changed')
    if point is not None:
        if point!=result['candidate']:raise ValueError('comparison candidate rebound')
        vector=verify_shared_leaf(point);scalar=gray_audit(point)
        if vector['all_zero_words']!=scalar['all_zero_words']:raise ValueError('comparison integer oracles disagree')
        mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
        actual=complement_shared_leaf(point,mask)if mask else point
        if not same_decoder(actual,chart):raise ValueError('comparison positive decoder changed')
        positive=1
    return dict(source_bound_cases_replayed=1,integer_positives=positive,exact_scoped_ANY_negatives=negative,
                numerical_MIP_negatives_and_timeouts_are_NOT_exact_proofs=True)


def run(source,output,method,index,*,seconds=None,partial_source=None,optional_anchors=None,warm_sources=(),
        prefer_source_objective=False):
    import gurobipy as gp
    defaults=dict(indicator=40,energy=30,sat_lp=90)
    if method not in defaults:raise ValueError('reviewed comparison method required')
    seconds=defaults[method]if seconds is None else seconds
    if prefer_source_objective and method!='energy':raise ValueError('source-objective mode requires energy search')
    if output.exists()or not 1<=seconds<=(120 if method=='sat_lp'else 90):raise ValueError('fresh bounded method comparison required')
    raw=source.read_bytes();data=json.loads(raw)
    if type(index)is not int or not 0<=index<len(data['records']):raise ValueError('literal comparison source index required')
    relative=source.resolve().relative_to(ROOT.resolve()).as_posix();chart=data['records'][index]['chart']
    native_chart(chart)  # Check complete unit coverage before any solver model.
    source_ref=dict(path=relative,sha256=hashlib.sha256(raw).hexdigest());anchors=[];partial_ref=None
    if partial_source is not None:
        if method not in('indicator','sat_lp'):raise ValueError('partial repair requires indicators or unrestricted SAT phase hints')
        partial_raw=partial_source.read_bytes();partial_ref=dict(
            path=partial_source.resolve().relative_to(ROOT.resolve()).as_posix(),sha256=hashlib.sha256(partial_raw).hexdigest())
        anchors=partial_anchors(chart,index,source_ref,json.loads(partial_raw),optional_anchors)
    row=dict(source_record_index=index,candidate=None)
    additional_warm=[p.resolve().relative_to(ROOT.resolve()).as_posix()for p in warm_sources]
    if additional_warm and method!='sat_lp':raise ValueError('verified cut reuse requires SAT-LP mode')
    if method=='sat_lp':
        warm,bindings=load_warm(chart,[Path(relative),*[Path(p)for p in additional_warm]],lambda path:(ROOT/path).read_bytes())
        # The engine uses mapped_source_zero_words ONLY as SAT phases. Its
        # complete unit clauses and full-cube LP stay unchanged. In
        # particular, uncovered units are NOT removed or assumed solved.
        phase_chart=dict(chart,mapped_source_zero_words=anchors)if partial_ref is not None else chart
        result=run_native(phase_chart,output.with_name(output.stem+'_core.json'),seconds=seconds,
            maximum_lps=800,maximum_models=20000,warm_native=warm)
        row.update(native_result=result,verified_warm_sources=bindings,
            independent_native_replay=replay_native(result),candidate=result['candidate'])
    else:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
            if method=='indicator':
                mandatory=audit_chart(chart,env)
                if mandatory['proof']is not None:raise ValueError('exactly refuted comparison must not be rescheduled')
                result=solve_ANY(chart,env,seconds=seconds,required_zero_words=anchors)
                row.update(direct_ANY_result=result,candidate=result['candidate'])
            else:
                result=search_chart(chart,env,seconds=seconds,restarts=6,iterations=32,seed=20261029+index,anchor_units=0,
                    prefer_source_objective=prefer_source_objective)
                row.update(energy_search=result,independent_native_replay=replay_chart(result),candidate=result['candidate'])
    point=row['candidate']
    if point is not None:
        vector=verify_shared_leaf(point);scalar=gray_audit(point)
        if vector['all_zero_words']!=scalar['all_zero_words']:raise ValueError('comparison positive oracles disagree')
        row['independent_positive_audit']=dict(vector=vector,scalar=scalar)
    report=dict(format='cryptoqubo.finite-native-ANY-method-comparison.v1',
        status='finite_native_ANY_method_comparison_complete',method=method,
        source=source_ref,records=[row],
        verified_candidate_parent_portfolio=data.get('verified_candidate_parent_portfolio',[]),
        no_coefficient_cap_before_feasibility=True,public_catalog_mutated=False,
        unresolved_or_numeric_negative_is_NOT_exact_infeasibility=True,uniform_linear_recurrence_proved=False)
    if additional_warm:report['additional_warm_sources']=additional_warm
    if prefer_source_objective:report['prefer_source_objective']=True
    if partial_ref is not None:
        report.update(partial_anchor_source=partial_ref,partial_anchor_optional_limit=optional_anchors)
        if method=='indicator':report['anchors_are_a_restricted_positive_heuristic_NOT_an_ANY_negative_bound']=True
        else:report['partial_phase_hints_do_NOT_restrict_ANY_search']=True
    report['independent_replay']=replay(report);atomic_json(output,report)
    partial=result.get('best_numeric_partial_NOT_a_certificate')
    print('METHOD_COMPARISON',method,index,result['status'],None if point is None else metrics(point),
        None if partial is None else(partial['covered_groups'],partial['unit_groups'],partial['minimum_energy_sum']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--index',type=int,required=True)
    p.add_argument('--method',choices=('indicator','energy','sat_lp'),required=True);p.add_argument('--seconds',type=float)
    p.add_argument('--partial-source',type=Path);p.add_argument('--optional-anchors',type=int)
    p.add_argument('--warm-sources',type=Path,nargs='*',default=[])
    p.add_argument('--prefer-source-objective',action='store_true')
    a=p.parse_args();run(a.source,a.output,a.method,a.index,seconds=a.seconds,
        partial_source=a.partial_source,optional_anchors=a.optional_anchors,warm_sources=a.warm_sources,
        prefer_source_objective=a.prefer_source_objective)
