"""LP-only alternating descent over ALL left-only aliases of eight inverse pairs.

This searches the complete511nonidentity aliases per canonical affected fiber,
not the earlier63-option window. Selection minimizes true paired energies at
a globally sound primal; the next continuous LP minimizes those selected rows.
Every point claimed globally sound is full-cube separated. The optional
feasibility-first mode can use relaxed points for HEURISTIC selection only;
positive objectives learn rejections only through exact conditional proofs.
Stationary values/timeouts prove NO infeasibility. Only complete exact integer
QUBOs can export.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_positive_zero_face_pivot import fiber_aliases
from scripts.probe_collective_alias_chart import install_primal_start,check_prefix_chart,recover_alias_objective_obstruction
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.search_modular_transversal_pivots import optimize_lp_with_budget
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.search_counted_half_state_merges import replay_farkas


def choose_alias_rows(domains,pair_rows,point,*,tie_rotation=0,avoid=()):
    chosen=[];objective=np.zeros(len(point),dtype=np.int64);values=[]
    for domain,F in zip(domains,pair_rows):
        energy=F@np.asarray(point,dtype=float);minimum=float(np.min(energy))
        ties=np.flatnonzero(energy<=minimum+1e-7);index=int(ties[tie_rotation%len(ties)])
        chosen.append(int(domain[index]));objective+=F[index];values.append(float(energy[index]))
    if tuple(chosen) not in avoid:return tuple(chosen),objective,tuple(values)
    best=None
    for group,(domain,F) in enumerate(zip(domains,pair_rows)):
        energy=F@np.asarray(point,dtype=float)
        for index in np.argsort(energy,kind='stable'):
            trial=list(chosen);trial[group]=int(domain[index])
            if tuple(trial) in avoid:continue
            score=sum(values)-values[group]+float(energy[index]);key=(score,group,int(index))
            if best is None or key<best[0]:best=(key,tuple(trial),group,int(index))
            break
    if best is None:return tuple(chosen),objective,tuple(values)
    _,trial,group,index=best;old_index=domains[group].index(chosen[group])
    objective+=pair_rows[group][index]-pair_rows[group][old_index];values[group]=float(pair_rows[group][index]@np.asarray(point,dtype=float))
    return trial,objective,tuple(values)


def install_sampled_zero_norm_phase(model,q,radius,zero_rows,point,shift):
    constraint=model.addConstr(np.asarray(zero_rows,dtype=float)@q==0)
    model.setObjective(radius);install_primal_start(model,q,radius,point,shift);return constraint


def run(source,face_proof,direction,escape_primal,known_audit,output,*,seconds=100,coefficient_guard=64,relaxed_selection_first=False,resume=None,diverse_prefixes=False,regularize_sampled_zero=False):
    import gurobipy as gp
    if not 30<=seconds<=180 or not 32<=coefficient_guard<=256:raise ValueError('finite LP descent budget required')
    started=time.monotonic();deadline=started+seconds;face=json.loads(face_proof.read_text());d=json.loads(direction.read_text())
    frozen=json.loads(source.read_text());primal=json.loads(escape_primal.read_text());previous=json.loads(known_audit.read_text())
    face_hash=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    if (primal['source_face_sha256']!=face_hash or face['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or primal['status']!='verified_partial_escape_primal_NOT_complete_leaf' or primal['denominator']!=16):
        raise ValueError('different exact source or partial escape primal')
    base=audited_active_core(frozen['shared_leaf'],deadline=deadline);n=base['width'];mask=(1<<n)-1;checker=HalfCubeOracle(base)
    bad,check=checker.scan(primal['numerator_coefficients'],exact=True,deadline=deadline)
    if bad is None or bad or check['minimum_invalid_energy']<16:raise ValueError('partial primal failed fresh full-cube audit')
    point=np.asarray(primal['numerator_coefficients'],dtype=float)/16;shift=copy_objective_shift(base)
    if np.max(np.abs(point+shift))>coefficient_guard:raise ValueError('finite guard excludes sound source primal')
    positive=tuple(sorted(primal['released_words']));fixed=tuple(sorted(primal['retained_zero_words']));_,K=features(fixed,n);_,P=features(positive,n)
    domains=[];pair_rows=[];all_pool=set()
    for representative in d['released_antipodal_pair_words']:
        aliases,_y=fiber_aliases(base,representative);domain=tuple(int(w) for w in aliases if int(w)!=representative)
        if not domain or len(domain)>1024:raise ValueError('bounded complete left-only alias pool required')
        _,F=features(domain,n);_,G=features(tuple(mask^w for w in domain),n)
        all_pool.update(domain);all_pool.update(mask^w for w in domain);domains.append(domain);pair_rows.append((F+G).astype(np.int64))
    known=set(base['selected'])|all_pool
    known.update(w^(1<<i) for w in tuple(base['selected']) for i in range(n))
    known.update(w for event in previous.get('callback_records',[]) for w in (event.get('bad_words') or []))
    known.update(previous.get('known_constraint_words',()))
    inherited=[];resume_choice=None
    if resume is not None:
        saved=json.loads(resume.read_text())
        if saved['source_face_sha256']!=face_hash or saved['domains']!=[list(v) for v in domains]:raise ValueError('different full-alias resume grammar')
        known.update(saved['known_constraint_words'])
        inherited_choices=set()
        for row in [*saved.get('inherited_exact_conditional_charts',()),*saved['records']]:
            proof=row.get('exact_conditional_fixed_chart_obstruction',row.get('proof'))
            if proof is None:continue
            chosen=tuple(row['chosen_words']);chart=tuple(sorted(set(fixed)|{w for a in chosen for w in (a,mask^a)}))
            check_prefix_chart(base,chart);replay_farkas(dict(base,selected=chart),proof,positive_words=positive)
            if chosen not in inherited_choices:inherited.append(dict(chosen_words=chosen,proof=proof));inherited_choices.add(chosen)
        if saved['records'] and 'exact_conditional_fixed_chart_obstruction' not in saved['records'][-1]:
            resume_choice=tuple(saved['records'][-1]['chosen_words'])
    records=[];pending=[];report=dict(format='cryptoqubo.collective-all-alias-LP-descent.v1',status='searching',
        source_face_sha256=face_hash,domain_sizes=list(map(len,domains)),domains=domains,records=records,
        pending_integer_points=pending,strict_common_release_positive=True,coefficient_guard=coefficient_guard,
        auxiliary_search_selectors=0,public_catalog_mutated=False,no_uniform_compiler_or_negative_proof_claim=True)
    report['positive_relaxation_selection_before_full_cube']=bool(relaxed_selection_first)
    report.update(resume=resume.as_posix() if resume else None,inherited_exact_conditional_charts=inherited,
        diverse_prefix_separation=bool(diverse_prefixes),regularize_sampled_zero=bool(regularize_sampled_zero))
    def save():report.update(seconds=time.monotonic()-started,known_constraint_words=sorted(known));atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('full_alias_piecewise_linear_descent',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.;model.Params.FeasibilityTol=1e-9
            q=model.addMVar(K.shape[1],lb=-coefficient_guard-shift,ub=coefficient_guard-shift)
            radius=model.addVar(lb=0,ub=coefficient_guard);model.addConstr(q+shift<=radius);model.addConstr(q+shift>=-radius)
            zero_constraint=model.addConstr(K.astype(float)@q==0)
            positive_constraint=model.addConstr(P.astype(float)@q>=np.ones(len(positive)))
            active=set();inequality_blocks=[]
            def add(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F,h=rows(base,fresh)
                constraint=model.addConstr(F.astype(float)@q>=h.astype(float));inequality_blocks.append((fresh,constraint));return len(fresh)
            add(known);install_primal_start(model,q,radius,point,shift);seen={tuple(r['chosen_words']) for r in inherited};zero_chart=None;sound_point=point.copy()
            for iteration in range(16):
                if deadline-time.monotonic()<3:report['status']='deadline';break
                if iteration==0 and resume_choice is not None:
                    chosen=resume_choice;objective=np.zeros(len(point),dtype=np.int64);energies=[]
                    for domain,F,w in zip(domains,pair_rows,chosen):
                        index=domain.index(w);objective+=F[index];energies.append(float(F[index]@point))
                else:chosen,objective,energies=choose_alias_rows(domains,pair_rows,point,tie_rotation=iteration,avoid=seen if relaxed_selection_first else ())
                if chosen in seen:report['status']='positive_stationary_selection_NOT_infeasibility';break
                seen.add(chosen);chart=tuple(sorted(set(fixed)|{w for a in chosen for w in (a,mask^a)}));check_prefix_chart(base,chart)
                row=dict(iteration=iteration,chosen_words=chosen,initial_pair_energy_sums=energies,lp_calls=[],separations=[]);records.append(row);save()
                model.setObjective(objective.astype(float)@q);accepted=False;zero_hold=None;zero_reverts=0
                for inner in range(32):
                    if deadline-time.monotonic()<2:break
                    calls=optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5)
                    row['lp_calls'].extend(calls)
                    if not model.SolCount:
                        if zero_hold is not None and model.Status==gp.GRB.INFEASIBLE and zero_reverts<2:
                            model.remove(zero_hold);zero_hold=None;zero_reverts+=1
                            model.setObjective(objective.astype(float)@q);install_primal_start(model,q,radius,sound_point,shift)
                            row['sampled_zero_norm_reverts']=zero_reverts;save();continue
                        row['unresolved_numeric_status']=int(model.Status);break
                    candidate=q.X.copy();row['numeric_selected_energy_sum']=float(objective@candidate)
                    row['last_relaxed_coefficients']=candidate.tolist();save()
                    if relaxed_selection_first and row['numeric_selected_energy_sum']>1e-6:
                        if zero_hold is not None:row['sampled_zero_numeric_inconsistency']=True;break
                        if model.Status==gp.GRB.OPTIMAL:
                            proposal=dict(inequality_word_weights=[(int(w),float(v)) for words,c in inequality_blocks for w,v in zip(words,c.Pi) if abs(v)>1e-8]
                                +[(int(w),float(v)) for w,v in zip(positive,positive_constraint.Pi) if abs(v)>1e-8],
                                zero_word_weights=[(int(w),float(v)) for w,v in zip(fixed,zero_constraint.Pi) if abs(v)>1e-8]
                                +[(int(w),-1.) for w in chart if w not in set(base['selected'])],NOT_an_exact_proof=True)
                            row['conditional_dual_proposal']=proposal;save()
                            exact=recover_alias_objective_obstruction(base,chart,proposal,positive_words=positive)
                            if exact is not None:row['exact_conditional_fixed_chart_obstruction']=exact
                        point=candidate;accepted=True;row['relaxed_selection_heuristic_ONLY']=True;save();break
                    if regularize_sampled_zero and zero_hold is None and abs(row['numeric_selected_energy_sum'])<=1e-6:
                        _,held_rows=features(tuple(w for w in chart if w not in set(fixed)),n)
                        zero_hold=install_sampled_zero_norm_phase(model,q,radius,held_rows,candidate,shift)
                        row['sampled_zero_norm_phase']=True;save();continue
                    bad,audit=checker.scan(candidate,deadline=deadline,diverse_prefixes=diverse_prefixes);row['separations'].append(audit);save()
                    if bad is None:break
                    if bad:
                        if not add(bad):row['separation_stalled']=True;break
                        if zero_hold is None:install_primal_start(model,q,radius,sound_point,shift)
                        else:model.Params.Method=1
                        save();continue
                    point=candidate;sound_point=candidate.copy();accepted=True;row['globally_sound_numeric_coefficients']=point.tolist();save();break
                if not accepted:report['status']='LP_or_cube_search_unresolved';break
                new_chosen,_,new_energies=choose_alias_rows(domains,pair_rows,point)
                row['next_lower_envelope_energy_sum']=sum(new_energies);save()
                if float(objective@point)<=1e-6:
                    zero_chart=chart;report['status']='full_cube_numeric_chart_feasible';report['selected_zero_words']=chart;save();break
            else:report['status']='finite_descent_iteration_limit'
            if zero_chart is not None and deadline-time.monotonic()>4:
                _,Z=features(zero_chart,n);model.addConstr(Z.astype(float)@q==0);model.setObjective(radius)
                install_primal_start(model,q,radius,point,shift)
                for inner in range(16):
                    if deadline-time.monotonic()<2:break
                    optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5)
                    if not model.SolCount:break
                    candidate=q.X.copy();bad,audit=checker.scan(candidate,deadline=deadline)
                    if bad is None:break
                    if bad:
                        if not add(bad):break
                        install_primal_start(model,q,radius,point,shift);continue
                    point=candidate;report.update(numeric_coefficient_polish=np.max(np.abs(point+shift)),numeric_coefficients=point.tolist());save();break
                for candidate in common_denominator_candidates(point,Z,maximum=1024,denominator_limit=64):
                    if deadline-time.monotonic()<2 or len(pending)>=4:break
                    row=dict(coefficients=candidate,assembled_score=assembled_score(candidate,shift),status='pending_exact_cube_audit');pending.append(row);save()
                    bad,audit=checker.scan(candidate,exact=True,deadline=deadline);row.update(status=audit['status'],audit=audit);save()
                    if bad is None:break
                    if bad or audit['status']!='verified':continue
                    leaf,physical=export_audited_core(dict(base,selected=zero_chart),candidate,audit)
                    report.update(status='verified_finite_all_alias_descent_QUBO',shared_leaf=leaf,disjoint_leaf=physical,
                        best_core_coefficients=candidate,publication_independent_replay_STILL_REQUIRED=True);save();break
    report['last_globally_sound_numeric_coefficients']=sound_point.tolist();report['last_selection_heuristic_coefficients']=point.tolist();save()
    print(dict(status=report['status'],domains=report['domain_sizes'],iterations=len(records),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','direction','escape-primal','known-audit','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=100);p.add_argument('--coefficient-guard',type=int,default=64)
    p.add_argument('--relaxed-selection-first',action='store_true');p.add_argument('--resume',type=Path)
    p.add_argument('--diverse-prefixes',action='store_true');p.add_argument('--regularize-sampled-zero',action='store_true');a=p.parse_args()
    run(a.source,a.face_proof,a.direction,a.escape_primal,a.known_audit,a.output,seconds=a.seconds,coefficient_guard=a.coefficient_guard,
        relaxed_selection_first=a.relaxed_selection_first,resume=a.resume,diverse_prefixes=a.diverse_prefixes,
        regularize_sampled_zero=a.regularize_sampled_zero)
