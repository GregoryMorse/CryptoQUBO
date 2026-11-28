"""Exact coefficient-floor certificates for explicit finite root-basis charts.

This is coefficient polishing AFTER nonretiring constructive feasibility.
The LP radius is unbounded above;no coefficient feasibility cap is imposed.
Its dual only proposes integer weighted rows. A strict exact inequality
certifies a lower bound for this required teacher/canonical COPY split.
It is not a bound on all radix charts or arbitrary physical couplings.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.certify_counted_core_coefficient_bound import recover_shifted_dual,shifted_obstruction
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle


def validate_record(record):
    case=record['case'];n=case['width']
    if (case['modulus']!=4096 or not 1<=n<=20
            or any(d['retired_axes']for d in record['derivations'])):
        raise ValueError('explicit nonretiring finite4096 root-basis chart required')
    _,_,b=rows(case,case['selected'])
    if np.any(b):raise ValueError('invalid required zero in source')
    return case,record


def source_case(path,index):
    saved=json.loads(path.read_text())
    if saved['status']!='complete_finite_decoder_census_NOT_QUBO_feasibility':raise ValueError('finite geometry census required')
    return validate_record(saved['cases'][index])


def replay_record(report,record,actual_source_sha256):
    """Batch replay may reuse ONE read/hash of the immutable full census.

    The caller supplies the actual record and independently computed file
    digest,not a verification flag. Every bound is recomputed from literal
    Boolean rows,arithmetic semantics,and integer weights here.
    """
    case,_=validate_record(record)
    if actual_source_sha256!=report['source_sha256']or record['id']!=report['case_id']:
        raise ValueError('coefficient-floor source binding failed')
    cert=report['integer_certificate'];iw,lam=zip(*cert['inequality_word_weights'])
    zw,mu=zip(*cert['zero_word_weights'])if cert['zero_word_weights']else ((),())
    if (not set(zw)<=set(case['selected'])or any(type(w)is not int or not 0<=w<1<<case['width']for w in (*iw,*zw))):
        raise ValueError('coefficient-floor required-zero context changed')
    _,F,b=rows(case,iw);_,Z,_=rows(case,zw)
    proof=shifted_obstruction(F,b,Z,lam,mu,tuple(map(int,copy_objective_shift(case))),report['excluded_cap'])
    if proof['strict_integer_gap']<=0 or any(json.loads(json.dumps(v))!=cert[k]for k,v in proof.items()):
        raise ValueError('strict exact coefficient-floor replay failed')
    return dict(status='exact_fixed_basis_chart_coefficient_bound_verified',integer_maxQ_lower_bound=report['excluded_cap']+1,
        strict_integer_gap=proof['strict_integer_gap'],scope='Required teacher and canonical COPY/offset split only')


def replay(report):
    source=Path(report['source']);_,record=source_case(source,report['case_index'])
    return replay_record(report,record,hashlib.sha256(source.read_bytes()).hexdigest())


def run(source,index,output,*,cap=6,seconds=35):
    import gurobipy as gp
    if not 1<=cap<=64 or not 10<=seconds<=60:raise ValueError('finite coefficient certificate budget required')
    started=time.monotonic();deadline=started+seconds;case,record=source_case(source,index)
    shift=tuple(map(int,copy_objective_shift(case)));_,Z=features(case['selected'],case['width'])
    Z=Z.astype(np.int64);oracle=HalfCubeOracle(case,batch=16);known=set();blocks=[];all_words=[]
    report=dict(format='cryptoqubo.fixed-basis-coefficient-floor.v1',source=source.as_posix(),
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_index=index,case_id=record['id'],
        excluded_cap=cap,integer_certificate=None,status='no_exact_bound_yet',trace=[],public_catalog_mutated=False,
        coefficient_radius_is_minimized_unbounded_NOT_a_feasibility_cap=True,
        nonretiring_constructive_feasibility_precedes_coefficient_polish=True)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('finite_nonretiring_basis_coefficient_dual',env=env)as model:
            model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.SoftMemLimit=.8;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            q=model.addMVar(len(shift),lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
            equal=model.addConstr(Z.astype(float)@q==0);model.addConstr(q+np.asarray(shift)<=radius)
            model.addConstr(q+np.asarray(shift)>=-radius);model.setObjective(radius)
            def add(words):
                fresh=sorted(set(map(int,words))-known)
                if not fresh:return False
                known.update(fresh);all_words.extend(fresh);_,F,b=rows(case,fresh)
                blocks.append(model.addConstr(F.astype(float)@q>=b.astype(float)));return True
            add({w^(1<<i)for w in case['selected']for i in range(case['width'])})
            for iteration in range(40):
                if deadline-time.monotonic()<1:break
                model.Params.TimeLimit=min(5,deadline-time.monotonic());model.optimize()
                if model.Status!=gp.GRB.OPTIMAL:break
                trace=dict(iteration=iteration,numeric_radius=float(radius.X),rows=len(all_words));report['trace'].append(trace)
                if radius.X>cap+1e-7:
                    lam=np.concatenate([np.asarray(c.Pi).reshape(-1)for c in blocks]);mu=np.asarray(equal.Pi).reshape(-1)
                    _,F,b=rows(case,all_words);recovered=recover_shifted_dual(F,b,Z,lam,mu,shift,cap)
                    if recovered:
                        proof,l,z,scale=recovered
                        report['integer_certificate']=dict(proof,
                            inequality_word_weights=[(w,int(v))for w,v in zip(all_words,l)if v],
                            zero_word_weights=[(int(w),int(v))for w,v in zip(case['selected'],z)if v],
                            numeric_dual_scale_used_only_to_propose_integers=scale)
                        # JSON-normalize the proposed certificate before its
                        # scalar exact replay so tuple/list formatting is inert.
                        report['integer_certificate']=json.loads(json.dumps(report['integer_certificate']))
                        report['independent_integer_replay']=replay(report)
                        report['status']='exact_fixed_basis_chart_coefficient_bound_verified';break
                bad,audit=oracle.scan(q.X,deadline=deadline);trace['oracle_status']=audit['status'];save()
                if bad is None:break
                if not bad:
                    report.update(status='complete_numeric_chart_at_or_below_cap_NOT_integer_certificate',
                        numeric_coefficients=q.X.tolist(),numeric_cube_audit=audit);break
                if not add(bad):break
    save();print(dict(status=report['status'],case_index=index,seconds=report['seconds']),flush=True);return report


def prepare(source,manifest,*,cap=6,seconds=35):
    data=json.loads(source.read_text())
    if not data['all_matching_geometries_materialized']or len({r['id']for r in data['cases']})!=len(data['cases']):
        raise ValueError('complete deduplicated finite census required')
    output=manifest.parent/manifest.stem.removesuffix('_manifest');jobs=[]
    for i,record in enumerate(data['cases']):
        if any(d['retired_axes']for d in record['derivations']):continue
        jobs.append(dict(name=f'exact_coefficient_floor_case{i}',threads=1,args=[
            'scripts/certify_recharted_coefficient_floor.py','--source',source.as_posix(),'--case-index',str(i),
            '--output',(output/f'case{i}.json').as_posix(),'--cap',str(cap),'--seconds',str(seconds)]))
    result=dict(output_directory=output.as_posix(),jobs=jobs,
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),public_catalog_mutated=False,
        scope='All nonretiring geometries of this finite one/two integer-affine-root basis census only')
    atomic_json(manifest,result);print(dict(jobs=len(jobs),cap=cap),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path);p.add_argument('--case-index',type=int)
    p.add_argument('--output',type=Path);p.add_argument('--cap',type=int,default=6);p.add_argument('--seconds',type=float,default=35)
    p.add_argument('--replay',type=Path);p.add_argument('--prepare-manifest',type=Path);a=p.parse_args()
    if a.replay:print(replay(json.loads(a.replay.read_text())))
    elif a.prepare_manifest is not None and a.source is not None:prepare(a.source,a.prepare_manifest,cap=a.cap,seconds=a.seconds)
    elif a.source is not None and a.case_index is not None and a.output is not None:run(a.source,a.case_index,a.output,cap=a.cap,seconds=a.seconds)
    else:p.error('source/case-index/output or replay required')
