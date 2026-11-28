"""Feasibility-first ANY-representative LP descent on a state-retired radix.

No inherited zero is mandatory. Every native alias in every inverse prefix
may be selected, with complementary pairing. Search variables are real QUBO
coefficients only. Full Boolean-cube and exact integer gates precede export.
Finite guards/local stationarity/timeouts are never infeasibility proofs.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates
from scripts.probe_positive_zero_face_pivot import right_prefix_axes
from scripts.search_collective_alias_lp_descent import choose_alias_rows
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.search_modular_transversal_pivots import optimize_lp_with_budget
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.audit_joint_collective_incumbent import prefix_coverage
from scripts.recover_positive_gap_alias_chart import rational_kernel_candidate
from itertools import combinations


def cut_features(words,width):
    bits=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(width,dtype=np.uint64))&1).astype(np.int8)
    return np.column_stack([*(bits[:,i]^bits[:,j] for i,j in combinations(range(width),2)),np.ones(len(bits),dtype=np.int8)])


def cut_to_native_matrix(width):
    pairs=tuple(combinations(range(width),2));matrix=np.zeros((width+len(pairs)+1,len(pairs)+1),dtype=np.int64)
    for k,(i,j) in enumerate(pairs):matrix[i,k]=matrix[j,k]=1;matrix[width+k,k]=-2
    matrix[-1,-1]=1
    return matrix


def all_pair_domains(case):
    n=case['width'];m=case['modulus'];H=m//8;mask=(1<<n)-1
    right=right_prefix_axes(case);left=tuple(i for i in range(n) if i not in right)
    if len(left)>18:raise ValueError('bounded complete alias enumeration required')
    if (any(v%2 for s in ('left','right') for v in case[s+'_weights'])
            or any(not case[s+'_offset']%2 for s in ('left','right'))):
        raise ValueError('odd decoded operands are required for the complement symmetry proof')
    shifts=[(2*case[s+'_offset']+sum(case[s+'_weights']))%m for s in ('left','right')]
    if any(v%H for v in shifts) or sum(shifts)%m or H*H%m:
        raise ValueError('arithmetic complement symmetry must be proved before pairing')
    digits=np.arange(1<<len(left),dtype=np.uint64);words=np.zeros(len(digits),dtype=np.uint64);residue=np.zeros(len(digits),dtype=np.int64)
    for j,i in enumerate(left):
        bit=((digits>>j)&1);words|=bit<<i;residue+=case['left_weights'][i]*bit.astype(np.int64)
    residue%=m;buckets={int(v):words[residue==v] for v in np.unique(residue)}
    rightmask=sum(1<<i for i in right);domains=[];representatives=[]
    for digit in range(1<<len(right)):
        fixed=sum((digit>>j&1)<<i for j,i in enumerate(right))
        if fixed>=(fixed^rightmask):continue
        y=(case['right_offset']+sum(v*(fixed>>i&1) for i,v in enumerate(case['right_weights'])))%m
        fixed_x=(case['left_offset']+sum(v*(fixed>>i&1) for i,v in enumerate(case['left_weights'])))%m
        required=(pow(y,-1,m)-fixed_x)%m
        domain=tuple(map(int,np.sort(buckets.get(required,np.asarray([],dtype=np.uint64))|np.uint64(fixed))))
        if not domain:raise ValueError('radix misses an entire inverse fiber')
        domains.append(domain);representatives.append(fixed)
    if len(domains)*2!=H//2:raise ValueError('prefix-pair domain count changed')
    return tuple(domains),tuple(representatives),dict(complement_decoder_shifts=shifts,
        all_raw_cube_words_partitioned=1<<n,canonical_pairs=len(domains),
        canonical_valid_aliases=sum(map(len,domains)),valid_aliases_including_complements=2*sum(map(len,domains)),
        pool_sha256=hashlib.sha256(json.dumps(domains).encode()).hexdigest())


def run(source,output,*,seconds=90,seed=0,guard=128,resume=None,symmetric_cut_space=False,lp_method=1,
        separate_stationary_positive=False,adaptive_fiber_weights=False):
    import gurobipy as gp
    if not 20<=seconds<=150 or not 16<=guard<=1024 or not 0<=seed<=31 or lp_method not in (1,2):raise ValueError('finite all-fiber descent budget required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());record=data['cases'][0];case=record['case'];n=case['width'];mask=(1<<n)-1
    domains,reps,census=all_pair_domains(case);pair_rows=[];transform=cut_to_native_matrix(n) if symmetric_cut_space else None
    def native(point):return transform@point if symmetric_cut_space else point
    for domain in domains:
        if symmetric_cut_space:pair_rows.append(2*cut_features(domain,n))
        else:
            _,F=features(domain,n);_,G=features(tuple(mask^w for w in domain),n);pair_rows.append(F+G)
    preferred=set(case['selected']);first=[]
    rng=np.random.default_rng(seed)
    for domain in domains:
        matches=[w for w in domain if w in preferred or mask^w in preferred]
        first.append(matches[0] if matches and seed<2 else domain[int(rng.integers(len(domain)))])
    known=set(case['selected']);known.update(w^(1<<i) for w in case['selected'] for i in range(n))
    if resume is not None:
        prior=json.loads(resume.read_text())
        if prior['case_id']!=record['id']:raise ValueError('different exact rechart resume')
        known.update(prior['known_constraint_words'])
    trace=[];pending=[];report=dict(format='cryptoqubo.recharted-all-fiber-energy.v1',status='LP_descent',
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_id=record['id'],case=case,
        target_counted_variables=record['target_counted_variables'],seed=seed,coefficient_guard=guard,alias_census=census,
        mandatory_inherited_zeros=0,all_fibers_may_change_representative=True,trace=trace,pending_integer_points=pending,
        public_catalog_mutated=False,no_general_infeasibility_or_uniform_compiler_claim=True,
        symmetric_cut_space=bool(symmetric_cut_space),lp_method=lp_method,
        cut_space_scope='WLOG for UNBOUNDED feasibility of paired charts: complement has identical arithmetic validity; symmetrization preserves gap and paired zeros',
        symmetrization_can_change_native_coefficient_norm_NOT_WLOG_at_a_fixed_guard=True)
    report.update(separate_stationary_positive=bool(separate_stationary_positive),adaptive_fiber_weights=bool(adaptive_fiber_weights))
    def save():report.update(seconds=time.monotonic()-started,known_constraint_words=sorted(known));atomic_json(output,report)
    save();checker=HalfCubeOracle(case);shift=copy_objective_shift(case);point=np.zeros(transform.shape[1] if symmetric_cut_space else n*(n+1)//2+1);point[-1]=1;seen=set();complete_point=None
    weights=np.ones(len(domains))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('no_fixed_teacher_all_fiber_LP',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.5;model.Params.Method=lp_method;model.Params.FeasibilityTol=1e-9
            if lp_method==2:model.Params.Crossover=0;model.Params.BarConvTol=1e-9
            q=model.addMVar(len(point),lb=-gp.GRB.INFINITY if symmetric_cut_space else -guard-shift,
                           ub=gp.GRB.INFINITY if symmetric_cut_space else guard-shift)
            moving=transform.astype(float)@q if symmetric_cut_space else q
            radius=model.addVar(lb=0,ub=guard)
            model.addConstr(moving+shift<=radius);model.addConstr(moving+shift>=-radius);active=set()
            def add(words):
                canonical={min(int(w),mask^int(w)) for w in words} if symmetric_cut_space else set(map(int,words))
                fresh=sorted(canonical-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F,h=rows(case,fresh)
                if symmetric_cut_space:F=cut_features(fresh,n)
                model.addConstr(F.astype(float)@q>=h.astype(float));return len(fresh)
            add(known)
            # The all-one constant polynomial is always a globally sound
            # partial primal. No assumed old zero chart is required.
            q.Start=point;radius.Start=max(np.max(np.abs(native(point)+shift)),2.)
            for iteration in range(32):
                if deadline-time.monotonic()<3:break
                if iteration==0:
                    chosen=tuple(first);objective=sum((F[domain.index(w)].astype(np.int64) for domain,F,w in zip(domains,pair_rows,chosen)),start=np.zeros(len(point),dtype=np.int64));values=(2.,)*len(chosen)
                else:chosen,objective,values=choose_alias_rows(domains,pair_rows,point,tie_rotation=iteration+seed,avoid=seen)
                if chosen in seen:report['status']='local_selection_stationary_NOT_infeasible';break
                if adaptive_fiber_weights:
                    objective=sum((float(weight)*F[domain.index(w)].astype(float) for weight,domain,F,w in zip(weights,domains,pair_rows,chosen)),start=np.zeros(len(point)))
                seen.add(chosen);chart=tuple(sorted({w for a in chosen for w in (a,mask^a)}));add(chart)
                row=dict(iteration=iteration,chosen_words=chosen,initial_pair_energy_sum=float(sum(values)),lp_calls=[],separations=[],fiber_weights=weights.tolist());trace.append(row)
                model.setObjective(objective.astype(float)@q);hold=None;accepted=False
                for inner in range(32):
                    if deadline-time.monotonic()<2:break
                    row['lp_calls'].extend(optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5))
                    if not model.SolCount:row['unresolved_status']=int(model.Status);break
                    candidate=q.X.copy();energy=float(objective@candidate);row.update(selected_energy=energy,numeric_coefficients=native(candidate).tolist());save()
                    if hold is None and energy>1e-6:
                        # Heuristic selection only; no global certificate or
                        # infeasibility cut is learned from this relaxed point.
                        if separate_stationary_positive:
                            minima=np.asarray([float(np.min(F@candidate)) for F in pair_rows])
                            lower=float(weights@minima) if adaptive_fiber_weights else float(sum(minima))
                            row['relaxed_lower_envelope_energy']=lower
                            if energy-lower<=1e-6:
                                bad,audit=checker.scan(native(candidate),deadline=deadline,diverse_prefixes=True,collect_near_zeros=True)
                                row['positive_stationary_cube_audits']=row.get('positive_stationary_cube_audits',[])+[audit];save()
                                if bad is None:break
                                if bad:
                                    row['stationary_bad_words']=list(map(int,bad));novel=add(bad)
                                    row['stationary_semantic_cuts']=row.get('stationary_semantic_cuts',0)+novel
                                    if novel:continue
                                    row['stationary_separation_stalled']=True;break
                                row['globally_sound_numeric_PARTIAL_point']=native(candidate).tolist()
                                row['actual_numeric_prefix_coverage']=prefix_coverage(case,audit['numeric_near_zero_words'])
                                report['latest_global_partial_point']=dict(coefficients=native(candidate).tolist(),audit=audit,
                                    actual_numeric_prefix_coverage=row['actual_numeric_prefix_coverage'])
                                if adaptive_fiber_weights:
                                    weights=np.minimum(weights*np.where(minima>1e-6,2.,1.),64.)
                                    weights/=float(np.mean(weights))
                                    row['positive_fibers_reweighted']=int(np.count_nonzero(minima>1e-6));save()
                        point=candidate;accepted=True;row['relaxed_reselection_ONLY']=True;break
                    if hold is None:
                        Z=cut_features(chart,n) if symmetric_cut_space else features(chart,n)[1]
                        hold=model.addConstr(Z.astype(float)@q==0);model.setObjective(radius);continue
                    bad,audit=checker.scan(native(candidate),deadline=deadline,diverse_prefixes=True,collect_near_zeros=True)
                    row['separations'].append(audit);save()
                    if bad is None:break
                    if audit['minimum_energy']>=-1e-8 and audit['minimum_invalid_energy']>1e-7:
                        normalized=native(candidate)/audit['minimum_invalid_energy'];near=sorted(set(audit['numeric_near_zero_words'])|set(chart))
                        coverage=prefix_coverage(case,near)
                        if not coverage['missing']:
                            complete_point=normalized;report.update(status='complete_numeric_chart_NOT_integer_certificate',
                                numeric_unit_gap_point=normalized.tolist(),numeric_near_zero_words=near,selected_zero_words=chart,
                                numeric_assembled_norm=float(np.max(np.abs(normalized+shift))),numeric_audit=audit)
                            save();break
                    if bad:
                        row['bad_words']=list(map(int,bad));novel=add(bad);row['new_cuts']=row.get('new_cuts',0)+novel
                        if not novel:break
                        continue
                    raise ValueError('full cube unit-gap audit unexpectedly lacks a positive gap')
                if hold is not None:model.remove(hold);model.update()
                if complete_point is not None:break
                if not accepted:
                    # A held sampled chart can become infeasible after real
                    # cube cuts. Release it and reselect; do not restart or
                    # discard the accumulated semantic rows.
                    point=candidate if 'candidate' in locals() else point
                    row['held_chart_unresolved_reselect']=True
                save()
            if complete_point is not None:
                near=report['numeric_near_zero_words'];chart=report['selected_zero_words'];_,Z=features(chart,n)
                trials=list(common_denominator_candidates(complete_point,Z,maximum=100000,denominator_limit=64))[:4]
                if not trials and deadline-time.monotonic()>3:
                    try:trials=[rational_kernel_candidate(complete_point,near,n,256)[0]]
                    except ValueError as exc:report['integer_recovery_guard']=str(exc)
                for candidate in trials:
                    if deadline-time.monotonic()<2:break
                    row=dict(coefficients=candidate,status='pending_exact_integer_cube',score=assembled_score(candidate,shift));pending.append(row);save()
                    bad,audit=checker.scan(candidate,exact=True,deadline=deadline);row.update(status=audit['status'],audit=audit);save()
                    if bad is None:break
                    if bad or audit['status']!='verified':continue
                    coverage=prefix_coverage(case,audit['all_zero_words'])
                    if coverage['missing']:continue
                    leaf,physical=export_audited_core(dict(case,selected=tuple(coverage['selected'])),candidate,audit)
                    report.update(status='verified_finite_state_retired_all_fiber_QUBO',best_core_coefficients=candidate,
                        shared_leaf=leaf,disjoint_leaf=physical,independent_publication_replay_STILL_REQUIRED=True);save();break
    if report['status']=='LP_descent':report['status']='finite_LP_descent_unresolved'
    save();print(dict(status=report['status'],iterations=len(trace),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--seed',type=int,default=0);p.add_argument('--guard',type=int,default=128);p.add_argument('--resume',type=Path)
    p.add_argument('--symmetric-cut-space',action='store_true');p.add_argument('--lp-method',type=int,default=1)
    p.add_argument('--separate-stationary-positive',action='store_true');p.add_argument('--adaptive-fiber-weights',action='store_true');a=p.parse_args()
    run(a.source,a.output,seconds=a.seconds,seed=a.seed,guard=a.guard,resume=a.resume,
        symmetric_cut_space=a.symmetric_cut_space,lp_method=a.lp_method,
        separate_stationary_positive=a.separate_stationary_positive,adaptive_fiber_weights=a.adaptive_fiber_weights)
