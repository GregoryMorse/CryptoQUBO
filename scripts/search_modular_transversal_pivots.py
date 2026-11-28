"""Pivot semantic zero representatives before polishing a fixed modular radix.

Each relaxed LP releases one fiber OR a complementary semantic PAIR. Its lower
coefficient point is only a heuristic: restore coverage with another actual
arithmetic representative, then enforce the full streamed Boolean cube.
Only integer full-cube/ALL-fiber coverage audits accept an improvement.
The search variables and coefficient-rounding binaries are not QUBO ports.
"""
from pathlib import Path
import argparse
import json
import math
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.regularize_modular_catalog_coefficients import chosen_semantic_zeros
from scripts.polish_streaming_fixed_leaf import features,side_residues,thresholds,separate,score,common_denominator_candidates,atomic_json


def semantic_groups(left,right,modulus):
    """All radix words, not merely the zeros of the incumbent polynomial."""
    lw=(len(left)-1).bit_length();groups={}
    if len(left)!=1<<lw or len(right)&(len(right)-1) or len(left)*len(right)>1<<20:
        raise ValueError('bounded exact radix Boolean cubes required')
    for a in range(modulus):
        if math.gcd(a,modulus)!=1:continue
        b=pow(a,-1,modulus);la=np.flatnonzero(left==a);rb=np.flatnonzero(right==b)
        group=tuple(int(i)|(int(j)<<lw) for i in la for j in rb)
        if not group:raise ValueError('radix decoder omits a unit fiber')
        groups[a]=group
    if sum(map(len,groups.values()))>16384:raise ValueError('finite semantic representative pool guard exceeded')
    return groups


def replacement_chart(selected,labels,modulus,label,word,width,paired=False):
    if len(set(labels))!=len(labels) or len(labels)!=len(selected) or type(word) is not int or not 0<=word<1<<width:
        raise ValueError('aligned distinct semantic labels and bounded replacement word required')
    indices={a:i for i,a in enumerate(labels)};chart=list(selected);changed=[indices[label]];chart[indices[label]]=word
    if paired:
        other=(-label)%modulus
        if other==label:raise ValueError('non-self-complementary unit pair required')
        changed.append(indices[other]);chart[indices[other]]=((1<<width)-1)^word
    return tuple(chart),tuple(changed)


def optimize_lp_with_budget(model,stop,*,time_limit_status=9,quantum=.8,clock=time.monotonic):
    """Resume an unfinished LP instead of discarding its entire query budget.

    A TIME_LIMIT without a primal solution is not an infeasibility decision.
    Keep the same model/basis until a solution, a different terminal status,
    or the caller's absolute deadline. No model reset or RHS change occurs.
    """
    if not .01<=quantum<=30:raise ValueError('bounded LP polling quantum required')
    statuses=[]
    while clock()+.05<stop:
        model.Params.TimeLimit=min(quantum,stop-clock());model.optimize()
        statuses.append(dict(status=int(model.Status),solutions=int(model.SolCount)))
        if model.SolCount or model.Status!=time_limit_status:break
    return statuses


def set_selected_zero_face(zero,indices,*,released):
    """Relax valid zero equations to their NECESSARY E>=0 inequalities.

    Dropping them via an infinite RHS is unnecessary: every selected word
    decodes a valid pair, so nonnegative energy remains compulsory anyway.
    Keeping a finite zero RHS avoids a badly conditioned vacuous row.
    """
    for axis in indices:zero[axis].Sense='>' if released else '=';zero[axis].RHS=0


def run(cache,modulus,output,*,prior=None,seconds=70,maximum_pivots=3,paired=False,release_limit=None):
    import gurobipy as gp
    if (not 5<=seconds<=120 or not 1<=maximum_pivots<=4
            or release_limit is not None and not 1<=release_limit<=64):raise ValueError('finite pivot budget required')
    start=time.monotonic();deadline=start+seconds;entry=load_modular_cache(cache)[modulus,1,False]
    lb,rb=tuple(entry[2]),tuple(entry[3]);width=len(lb)+len(rb);best=tuple(entry[6])
    if entry[7] or width>20 or not 2<=modulus<=127:raise ValueError('bounded aux-free fixed modular leaf required')
    left=side_residues(lb,modulus);right=side_residues(rb,modulus);groups=semantic_groups(left,right,modulus)
    if paired:
        from scripts.complement_consistent_transversals import source_complement_charts
        old=source_complement_charts(entry,modulus)[0]
    else:old=chosen_semantic_zeros(entry,left,right)
    mask=(1<<len(lb))-1
    selected=tuple(next(w for w in old if int(left[w&mask])==a) for a in groups)
    _,Z=features(selected,width);Z=Z.astype(np.int64)
    bad,audit=separate(best,left,right,modulus,1,exact=True,deadline=deadline)
    if bad is None or bad or audit['status']!='verified' or audit['covered_semantics']!=len(groups):raise ValueError('source proof failed')
    known={w^(1<<i) for w in selected for i in range(width)};records=[];pending=[]
    prior_data=json.loads(prior.read_text()) if prior else None
    if prior_data:
        if (prior_data['modulus']!=modulus or tuple(prior_data['left_basis'])!=lb or tuple(prior_data['right_basis'])!=rb
                or tuple(prior_data['coefficients'])!=best):raise ValueError('prior chart is not the current frozen source')
        known.update(prior_data['valid_constraint_words'])
    report=dict(format='cryptoqubo.modular-transversal-pivots.v1',modulus=modulus,target=1,source_snapshot=cache.as_posix(),
        variables=width,auxiliary_bits=0,left_basis=lb,right_basis=rb,baseline_score=score(best),
        original_selected=selected,status='running',records=records,pending_integer_candidates=pending,
        semantic_fibers=len(groups),all_arithmetic_representatives=sum(map(len,groups.values())),
        public_catalog_mutated=False,global_radix_or_coefficient_optimality_proved=False)
    report['paired_semantic_pivots']=bool(paired)
    report['released_zero_rows_remain_finite_required_nonnegative_inequalities']=True
    numeric_best=None;numeric_bound=None;numeric_chart=None
    reference=prior_data.get('numeric_continuous_bound',float(score(best)[0])) if prior_data else float(score(best)[0])
    report['numeric_reference_fixed_original_chart']=reference
    def save():
        report.update(coefficients=best,best_score=score(best),verification=audit,valid_constraint_words=sorted(known),
            best_numeric_chart=numeric_chart,best_numeric_bound=numeric_bound,best_numeric_coefficients=numeric_best,
            seconds=time.monotonic()-start)
        atomic_json(output,report)
    def accept(candidate,chart,row):
        nonlocal best,audit
        candidate=tuple(map(int,candidate));_,eq=features(chart,width)
        if score(candidate)>=score(best) or np.any(eq.astype(np.int64)@np.asarray(candidate)):return False
        point=dict(coefficients=candidate,selected=chart,status='pending_exact_cube_audit');pending.append(point);save()
        bad,check=separate(candidate,left,right,modulus,1,exact=True,deadline=deadline)
        point.update(status=check['status'],audit=check)
        if bad is not None and not bad and check['status']=='verified' and check['covered_semantics']==len(groups):
            best=candidate;audit=check;row['verified_score']=score(best);save();return True
        save();return False
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('single_semantic_fiber_pivot',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.7
            model.Params.Method=1;model.Params.FeasibilityTol=1e-9
            q=model.addMVar(len(best),lb=-score(best)[0],ub=score(best)[0]);zero=model.addMConstr(Z.astype(float),q,'=',np.zeros(len(Z)))
            radius=model.addVar(lb=0,ub=score(best)[0]);model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius)
            active=set()
            def add(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F=features(fresh,width)
                h=thresholds(fresh,left,right,len(lb),modulus,1);model.addConstr(F.astype(float)@q>=h.astype(float));return len(fresh)
            add(known)
            def solve(row,stop):
                for iteration in range(20):
                    if time.monotonic()+.05>=stop:return None
                    calls=optimize_lp_with_budget(model,stop,time_limit_status=gp.GRB.TIME_LIMIT)
                    row.setdefault('lp_calls',[]).extend(calls)
                    if not model.SolCount:
                        row.update(numeric_status=int(model.Status),query_deadline_reached=time.monotonic()+.05>=stop)
                        return None
                    values=q.X.copy();bad,check=separate(values,left,right,modulus,1,deadline=stop)
                    if bad is None:return None
                    if bad:
                        if not add(bad):return None
                        continue
                    row.update(numeric_full_cube_sound=True,numeric_maxQ=float(np.max(np.abs(values))),
                        numeric_coefficients=tuple(map(float,values)))
                    return values
                return None
            # Keep fifteen seconds for coefficient regularization/rounding;
            # never spend the full budget merely ranking incomplete fibers.
            stop_pivots=deadline-min(15,seconds*.3)
            # Phase I on the original known-feasible face can exceed one short
            # slice. Initialize it once, preserving the basis for later pivots.
            initialization=dict(stage='initialize_original_zero_face');records.append(initialization)
            initial=solve(initialization,min(stop_pivots,time.monotonic()+min(20,seconds*.25)))
            if initial is not None:
                reference=min(reference,initialization['numeric_maxQ'])
                report['numeric_reference_fixed_original_chart']=reference
            save()
            query_seconds=8 if width>=20 else 4
            order=sorted(range(len(groups)),key=lambda i:(-len(groups[list(groups)[i]]),list(groups)[i]))
            if paired:order=[i for i in order if list(groups)[i]<(-list(groups)[i])%modulus]
            if release_limit is not None:order=order[:release_limit]
            for released in order:
                if time.monotonic()+.2>=stop_pivots:break
                label=list(groups)[released];_,released_indices=replacement_chart(selected,tuple(groups),modulus,label,selected[released],width,paired)
                row=dict(stage='release_sign_pair' if paired else 'release_one_fiber',semantic_left=label,
                    original_word=selected[released],released_indices=released_indices);records.append(row)
                set_selected_zero_face(zero,released_indices,released=True)
                # Releasing equations preserves the old primal feasible
                # point, not necessarily its dual feasibility.
                model.Params.Method=0
                relaxed=solve(row,min(stop_pivots,time.monotonic()+query_seconds))
                if relaxed is not None and row['numeric_maxQ']<reference-1e-5:
                    pool=groups[label];_,F=features(pool,width);energy=F.astype(float)@relaxed
                    if paired:
                        _,complement_features=features([((1<<width)-1)^w for w in pool],width)
                        energy+=complement_features.astype(float)@relaxed
                    proposals=sorted(range(len(pool)),key=lambda i:(float(energy[i]),pool[i].bit_count(),pool[i]))
                    for index in [i for i in proposals if pool[i]!=selected[released]][:maximum_pivots]:
                        if time.monotonic()+.1>=stop_pivots:break
                        word=pool[index];chart,changed=replacement_chart(selected,tuple(groups),modulus,label,word,width,paired)
                        _,f=features([chart[i] for i in changed],width);new_zero=model.addConstr(f.astype(float)@q==0)
                        model.Params.Method=1
                        trial=dict(stage='restore_with_other_representative',semantic_left=label,new_word=word,
                            original_word=selected[released],changed_indices=changed,
                            relaxed_energy=float(energy[index]));records.append(trial)
                        point=solve(trial,min(stop_pivots,time.monotonic()+query_seconds))
                        if point is not None:
                            _,eq=features(chart,width)
                            bound=float(np.max(np.abs(point)))
                            if numeric_bound is None or bound<numeric_bound:
                                numeric_best=tuple(map(float,point));numeric_bound=bound;numeric_chart=chart;save()
                            for candidate in common_denominator_candidates(point,eq,maximum=score(best)[0],denominator_limit=32):
                                if accept(candidate,chart,trial):break
                        model.remove(new_zero);model.update()
                set_selected_zero_face(zero,released_indices,released=False)
                if len(records)%8==0:save()
            if numeric_best is not None and time.monotonic()+.5<deadline:
                # Restore the BEST alternative transversal, then L1 at its
                # first integer cap. This changes the chart, not the radix.
                model.remove(zero);_,eq=features(numeric_chart,width);eq=eq.astype(np.int64)
                model.Params.Method=1
                model.addConstr(eq.astype(float)@q==0)
                cap=min(score(best)[0],max(1,math.ceil(numeric_bound-1e-7)));radius.UB=cap
                absolute=model.addMVar(len(best),lb=0,ub=cap);model.addConstr(absolute>=q);model.addConstr(absolute>=-q);model.setObjective(absolute.sum())
                row=dict(stage='alternative_chart_L1',cap=cap);records.append(row)
                point=solve(row,min(deadline,time.monotonic()+3))
                if point is None:point=np.asarray(numeric_best)
                for candidate in common_denominator_candidates(point,eq,maximum=score(best)[0],denominator_limit=64):
                    if time.monotonic()+.1>=deadline:break
                    if accept(candidate,numeric_chart,row):break
                if time.monotonic()+.5<deadline:
                    lo=np.floor(point).astype(np.int64);hi=np.ceil(point).astype(np.int64);vary=np.flatnonzero(lo!=hi)
                    with gp.Model('alternative_chart_coefficient_rounding',env=env) as rounded:
                        rounded.Params.OutputFlag=0;rounded.Params.Threads=1;rounded.Params.SoftMemLimit=.7
                        rounded.Params.FeasibilityTol=1e-9;rounded.Params.IntFeasTol=1e-9;rounded.Params.MIPFocus=1;rounded.Params.SolutionLimit=1
                        z=rounded.addMVar(len(vary),vtype=gp.GRB.BINARY);rounded.addConstr(eq[:,vary].astype(float)@z==(-eq@lo).astype(float));used=set()
                        def add_round(words):
                            fresh=sorted(set(map(int,words))-used)
                            if not fresh:return 0
                            used.update(fresh);known.update(fresh);_,F=features(fresh,width);F=F.astype(np.int64)
                            h=thresholds(fresh,left,right,len(lb),modulus,1)
                            rounded.addConstr(F[:,vary].astype(float)@z>=(h-F@lo).astype(float));return len(fresh)
                        add_round(known)
                        for iteration in range(10):
                            if time.monotonic()+.1>=deadline:break
                            rounded.Params.TimeLimit=deadline-time.monotonic();rounded.optimize()
                            trial=dict(stage='alternative_chart_integer_rounding',iteration=iteration,
                                numeric_status=int(rounded.Status),solutions=int(rounded.SolCount),
                                binary_variables=len(vary),box_width=1);records.append(trial)
                            if not rounded.SolCount:break
                            candidate=lo.copy();candidate[vary]+=np.rint(z.X).astype(np.int64)
                            if accept(candidate,numeric_chart,trial):break
                            bad,check=separate(candidate,left,right,modulus,1,exact=True,deadline=deadline)
                            if bad is None or not bad or not add_round(bad):break
    report.update(status='verified_improvement' if score(best)<tuple(report['baseline_score']) else 'verified_source_only',
        representative_pivots_tested=sum(r['stage']=='restore_with_other_representative' for r in records))
    save();print(dict(modulus=modulus,status=report['status'],before=report['baseline_score'],after=score(best),
        numeric_alternative_bound=numeric_bound,pivots=report['representative_pivots_tested']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--modulus',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--prior',type=Path);p.add_argument('--seconds',type=float,default=70)
    p.add_argument('--paired',action='store_true',help='release/replace whole complementary semantic pairs instead of redundant single zero rows')
    p.add_argument('--release-limit',type=int,help='finite prefix of semantic pairs for controlled timing probes')
    a=p.parse_args();run(a.cache,a.modulus,a.output,prior=a.prior,seconds=a.seconds,paired=a.paired,release_limit=a.release_limit)
