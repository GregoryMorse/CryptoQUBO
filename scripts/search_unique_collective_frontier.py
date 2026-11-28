"""LP-first, ANY-witness search on NEW affine decoder geometries only.

Mathematical equivalences remove duplicate questions, including differing
source transversals. A previous timeout is skipped as an already attempted
question for this short campaign, NEVER recorded as an infeasibility proof.
"""
from pathlib import Path
import argparse,copy,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.probe_small_NAE_merge_charts import canonical_chart,cube,solve_chart
from scripts.audit_small_chart_ANY_obstructions import audit_chart
from scripts.probe_small_chart_ANY_sections import solve_ANY
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,verify_shared_leaf


def prior_decoder_keys(paths):
    keys=set()
    for path in paths:
        data=json.loads(path.read_bytes())
        for row in data.get('records',[]):
            if row.get('chart')is not None:keys.add(decoder_geometry_key(row['chart']))
    return keys


def shortlist(paths,prior=(),per_modulus=6):
    if not 1<=per_modulus<=24:raise ValueError('bounded per-modulus shortlist required')
    seen=prior_decoder_keys(prior);groups={};provenance={};duplicates=0;proposals_count=0
    for path in paths:
        data=json.loads(path.read_bytes())
        if data['source_catalog_sha256']!=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest():
            raise ValueError('proposal parent catalog changed')
        parents={inverse_leaf_fingerprint(p):p for p in data['verified_candidate_parent_portfolio']}
        for p in parents.values():verify_shared_leaf(p)
        for proposal in data['proposals']:
            proposals_count+=1
            if proposal['source_fingerprint']not in parents:raise ValueError('unverified proposal lineage')
            chart=canonical_chart(proposal);key=decoder_geometry_key(chart)
            if key in seen:duplicates+=1;continue
            seen.add(key);_,_,X,valid=cube(chart);_,counts=np.unique(X[valid],return_counts=True)
            score=(chart['variables'],int(np.count_nonzero(counts==1)),-int(valid.sum()),key)
            groups.setdefault(chart['modulus'],[]).append((score,chart,key))
            provenance[key]=dict(source_report=path.resolve().relative_to(ROOT).as_posix(),
                source_report_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    selected=[(chart,key)for m in sorted(groups)for _,chart,key in sorted(groups[m],key=lambda x:x[0])[:per_modulus]]
    return selected,dict(proposals_received=proposals_count,duplicate_or_previously_attempted_geometries_skipped=duplicates,
        fresh_unique_geometries=sum(map(len,groups.values())),selected_geometry_counts={m:min(len(v),per_modulus)for m,v in groups.items()},
        selection_exhaustive=False,skipped_prior_timeouts_are_NOT_infeasibility=True),provenance


def run(paths,prior,output,per_modulus=6,seconds_per_chart=4):
    import gurobipy as gp
    if output.exists()or not .5<=seconds_per_chart<=12:raise ValueError('fresh finite unique-frontier search required')
    selected,selection,provenance=shortlist(paths,prior,per_modulus);records=[];began=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for chart,key in selected:
            mandatory=audit_chart(chart,env)
            result=dict(modulus=chart['modulus'],variables=chart['variables'],chart=copy.deepcopy(chart),
                decoder_geometry_key=key,mandatory_relaxation=mandatory,candidate=None,
                source_provenance=provenance[key],coefficient_cap_before_feasibility=False)
            if mandatory['proof']is not None:result['status']='exact_ANY_obstruction_for_this_decoder_chart'
            elif mandatory['status']=='mandatory_zeros_relaxation_feasible_NOT_an_encoding':
                fixed=solve_chart(chart,env,time.monotonic()+.75,
                    care_sections=[('collective_mapped_source_zero_code',chart['mapped_source_zero_words'])])
                result['fixed_source_section']=fixed
                if fixed['candidate']is not None:
                    result.update(candidate=fixed['candidate'],status='integer_verified_fixed_source_separator')
                else:
                    any_result=solve_ANY(chart,env,seconds_per_chart)
                    result.update(candidate=any_result['candidate'],status=any_result['status'],ANY_result=any_result)
            else:result['status']='mandatory_LP_unresolved_NOT_infeasibility'
            records.append(result)
            atomic_json(output,dict(status='in_progress',selection=selection,records=records))
            print(chart['modulus'],chart['variables'],result['status'],
                None if result['candidate']is None else result['candidate']['metrics'],flush=True)
    atomic_json(output,dict(status='finite_unique_geometry_LP_first_collective_search_complete',selection=selection,
        records=records,source_proposals=[p.resolve().relative_to(ROOT).as_posix()for p in paths],
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,seconds=time.monotonic()-began))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--proposals',type=Path,nargs='+',required=True);p.add_argument('--prior-attempts',type=Path,nargs='*',default=[])
    p.add_argument('--output',type=Path,required=True);p.add_argument('--per-modulus',type=int,default=6)
    p.add_argument('--seconds-per-chart',type=float,default=4)
    a=p.parse_args();run(a.proposals,a.prior_attempts,a.output,a.per_modulus,a.seconds_per_chart)
