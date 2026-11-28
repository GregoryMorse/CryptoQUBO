"""LP-first real feasibility of the concrete8192 collective alias chart.

Replace ALL16 released words together and choose complements consistently.
The LP coefficients are free, so unequal crossings on one scalar line are
not treated as infeasibility. Every real point is streamed over the full
25-bit cube; integer recovery is accepted only after exact cube/export checks.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
from collections import defaultdict
from fractions import Fraction
from math import lcm
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features,common_denominator_candidates
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score
from scripts.search_modular_transversal_pivots import optimize_lp_with_budget


def paired_alias_chart(selected,representatives,proposals,width):
    mask=(1<<width)-1;old=set(selected);removed=set();new=set()
    for a in representatives:
        if not 0<=a<mask^a or a not in old or mask^a not in old or a not in proposals:
            raise ValueError('aligned canonical source pairs and proposals required')
        b=proposals[a]
        if type(b) is not int or not 0<=b<=mask:raise ValueError('exact bounded replacement word required')
        removed.update((a,mask^a));new.update((b,mask^b))
    chart=(old-removed)|new
    if len(chart)!=len(old) or len(new)!=len(removed) or any(mask^w not in chart for w in chart):
        raise ValueError('replacement chart loses words or complementary consistency')
    return tuple(sorted(chart))


def swap_word(word,i,j):
    return word^(((word>>i&1)^(word>>j&1))*((1<<i)|(1<<j)))


def check_prefix_chart(base,selected):
    m=base['modulus'];H=m//8;labels=[]
    for word in selected:
        x=(base['left_offset']+sum(c*(word>>i&1) for i,c in enumerate(base['left_weights'])))%m
        y=(base['right_offset']+sum(c*(word>>i&1) for i,c in enumerate(base['right_weights'])))%m
        if x*y%m!=1:raise ValueError('replacement is not an actual modular inverse')
        labels.append(y%H)
    if len(labels)!=len(set(labels)) or set(labels)!=set(range(1,H,2)):
        raise ValueError('replacement chart must cover every odd high-orbit prefix exactly once')


def alias_phase_rows(old,chart,width):
    kept=tuple(sorted(set(old)&set(chart)));added=tuple(sorted(set(chart)-set(old)))
    return features(kept,width)[1].astype(np.int64),features(added,width)[1].astype(np.int64)


def install_primal_start(model,q,radius,point,shift):
    # Official LPWarmStart docs: primal simplex uses PStart, including its
    # crushed vector with LPWarmStart=2. Apply only AFTER all model updates.
    # https://docs.gurobi.com/projects/optimizer/en/current/reference/parameters.html#lpwarmstart
    model.update();model.Params.Method=0;model.Params.LPWarmStart=2
    q.PStart=np.asarray(point,dtype=float);radius.PStart=max(2.,float(np.max(np.abs(np.asarray(point)+shift))))


def recover_alias_objective_obstruction(base,chart,proposal,*,positive_words=()):
    """Convert a floating objective dual into an UNBOUNDED word certificate.

    Bounds/COPY-norm duals are deliberately absent. Only exact cancellation
    of native word moments plus a positive arithmetic RHS can accept a cut.
    """
    from scripts.search_relation_code_field_benders import recover_farkas
    from scripts.search_counted_half_state_merges import replay_farkas
    iw=[int(w) for w,v in proposal['inequality_word_weights'] if abs(v)>1e-8]
    ir=[float(v) for w,v in proposal['inequality_word_weights'] if abs(v)>1e-8]
    zw=[int(w) for w,v in proposal['zero_word_weights'] if abs(v)>1e-8]
    zr=[float(v) for w,v in proposal['zero_word_weights'] if abs(v)>1e-8]
    if not iw or not zw:return None
    _,G,h=rows(base,iw);_,Z=features(zw,base['width'])
    if positive_words:h=np.maximum(h,np.isin(iw,tuple(positive_words)).astype(np.int64))
    recovered=recover_farkas(G.astype(np.int64),h.astype(np.int64),Z.astype(np.int64),np.asarray(ir),np.asarray(zr))
    if recovered is None:return project_alias_inequality_duals(base,chart,proposal,positive_words=positive_words)
    zeros=defaultdict(int);inequalities=defaultdict(int);selected=set(chart)
    for i,v in recovered['zero_weights']:zeros[zw[i]]+=int(v)
    for i,v in recovered['inequality_weights']:
        # A selected valid inequality can be folded into its equality; this
        # exposes cancellations and removes unnecessary selector literals.
        (zeros if iw[i] in selected else inequalities)[iw[i]]+=int(v)
    proof=dict(inequality_word_weights=sorted((w,v) for w,v in inequalities.items() if v),
        zero_word_weights=sorted((w,v) for w,v in zeros.items() if v),
        positive_rhs=int(recovered['strict_integer_gap']),zero_weighted_moments=True,
        coefficient_cap_used=False,recovery_method='alias_objective_dual_then_exact_native_word_moments')
    if positive_words:proof['extra_positive_word_context']=sorted(set(positive_words))
    proof['independent_replay']=replay_farkas(dict(base,selected=tuple(chart)),proof,positive_words=positive_words)
    return proof


def project_alias_inequality_duals(base,chart,proposal,*,positive_words=()):
    """Keep simple inequality weights; solve redundant equality multipliers.

    Arbitrary floating equality duals need not have a useful rational scale.
    Recover them by an exact rectangular solve on independent OLD zero rows.
    Bound contributions are never included, so only an unbounded native-word
    contradiction can pass the final scalar integer moment replay.
    """
    import sympy as sp
    from scripts.diagnose_quadratic_zero_face import modular_pivots
    from scripts.search_counted_half_state_merges import replay_farkas
    iw=[int(w) for w,v in proposal['inequality_word_weights'] if v>1e-8]
    raw=[float(v) for w,v in proposal['inequality_word_weights'] if v>1e-8]
    fractions=[Fraction(v).limit_denominator(4096) for v in raw]
    if not fractions or any(abs(float(a)-b)>1e-6 for a,b in zip(fractions,raw)):return None
    denominator=lcm(*(v.denominator for v in fractions))
    if denominator.bit_length()>256:return None
    mu=[int(v*denominator) for v in fractions]
    kept=sorted(set(base.get('selected',()))&set(chart));added=sorted(set(chart)-set(base.get('selected',())))
    if not added:return None
    _,G,h=rows(base,iw);_,K=features(kept,base['width']);_,A=features(added,base['width'])
    if positive_words:h=np.maximum(h,np.isin(iw,tuple(positive_words)).astype(np.int64))
    G=G.astype(np.int64);K=K.astype(np.int64);A=A.astype(np.int64)
    rhs=sp.Matrix([denominator*sum(map(int,A[:,j]))-sum(v*int(c) for v,c in zip(mu,G[:,j])) for j in range(G.shape[1])])
    chosen=modular_pivots(K.T);matrix=sp.Matrix(K[list(chosen)].T.tolist())
    if not chosen:
        if any(rhs):return None
        solution=sp.zeros(0,1)
    else:
        try:solution,parameters=matrix.gauss_jordan_solve(rhs)
        except ValueError:return project_alias_dual_support(base,chart,proposal,positive_words=positive_words)
        if parameters.rows:raise AssertionError('modular independent rows were dependent over the rationals')
    multiplier=lcm(*(int(v.q) for v in solution)) if solution.rows else 1
    if multiplier.bit_length()>2048:return None
    zeros=defaultdict(int);inequalities=defaultdict(int);selected=set(chart)
    for index,value in zip(chosen,solution):zeros[kept[index]]+=int(value*multiplier)
    for w in added:zeros[w]-=denominator*multiplier
    for w,value in zip(iw,mu):(zeros if w in selected else inequalities)[w]+=value*multiplier
    gap=sum(value*int(bound)*multiplier for value,bound in zip(mu,h))
    if gap<=0:return None
    proof=dict(inequality_word_weights=sorted((w,v) for w,v in inequalities.items() if v),
        zero_word_weights=sorted((w,v) for w,v in zeros.items() if v),positive_rhs=gap,
        zero_weighted_moments=True,coefficient_cap_used=False,
        recovery_method='exact_zero_row_projection_of_rational_inequality_duals',
        independent_old_zero_rows=len(chosen),float_equality_duals_deliberately_NOT_rounded=True)
    if positive_words:proof['extra_positive_word_context']=sorted(set(positive_words))
    proof['independent_replay']=replay_farkas(dict(base,selected=tuple(chart)),proof,positive_words=positive_words)
    return proof


def project_alias_dual_support(base,chart,proposal,*,positive_words=()):
    """Solve all supported multipliers together when a dual is degenerate.

    Rounding each inequality multiplier independently need not preserve its
    exact affine constraints. Keep only the proposed support, solve exact
    stationarity, and rationalize FREE inequality coordinates, not dependent
    ones. Accept only nonnegative multipliers and a scalar moment replay.
    """
    import sympy as sp
    from scripts.diagnose_quadratic_zero_face import modular_pivots
    from scripts.search_counted_half_state_merges import replay_farkas
    supported=[(int(w),float(v)) for w,v in proposal['inequality_word_weights'] if v>1e-8]
    if not supported or len(supported)>256:return None
    iw,raw=zip(*supported);kept=sorted(set(base.get('selected',()))&set(chart))
    added=sorted(set(chart)-set(base.get('selected',())))
    if not added:return None
    _,K=features(kept,base['width']);_,A=features(added,base['width']);_,G,h=rows(base,iw)
    if positive_words:h=np.maximum(h,np.isin(iw,tuple(positive_words)).astype(np.int64))
    chosen=modular_pivots(K.T);count=len(chosen)
    matrix=sp.Matrix(K[list(chosen)].astype(np.int64).T.tolist()).row_join(sp.Matrix(G.astype(np.int64).T.tolist()))
    rhs=sp.Matrix([sum(map(int,A[:,j])) for j in range(A.shape[1])])
    try:solution,parameters,free=matrix.gauss_jordan_solve(rhs,freevar=True)
    except ValueError:return None
    if any(index<count for index in free):raise AssertionError('independent old zero rows acquired a free coordinate')
    substitutions={symbol:sp.Rational(Fraction(raw[index-count]).limit_denominator(4096))
        for symbol,index in zip(parameters,free)}
    solution=solution.subs(substitutions)
    mu=list(solution[count:])
    if any(v<0 for v in mu):return None
    multiplier=lcm(*(int(v.q) for v in solution))
    if multiplier.bit_length()>2048:return None
    zeros=defaultdict(int);inequalities=defaultdict(int);selected=set(chart)
    for index,value in zip(chosen,solution[:count]):zeros[kept[index]]+=int(value*multiplier)
    for w in added:zeros[w]-=multiplier
    for w,value in zip(iw,mu):(zeros if w in selected else inequalities)[w]+=int(value*multiplier)
    gap=sum(int(value*multiplier)*int(bound) for value,bound in zip(mu,h))
    if gap<=0:return None
    proof=dict(inequality_word_weights=sorted((w,v) for w,v in inequalities.items() if v),
        zero_word_weights=sorted((w,v) for w,v in zeros.items() if v),positive_rhs=gap,
        zero_weighted_moments=True,coefficient_cap_used=False,
        recovery_method='exact_supported_dual_affine_space_then_nonnegative_integer_moments',
        independent_old_zero_rows=count,free_inequality_multipliers=len(free),
        float_equality_duals_deliberately_NOT_rounded=True)
    if positive_words:proof['extra_positive_word_context']=sorted(set(positive_words))
    proof['independent_replay']=replay_farkas(dict(base,selected=tuple(chart)),proof,positive_words=positive_words)
    return proof


def run(source,face_proof,direction_path,crossings,output,*,seconds=100,swap=None,chart_report=None,alias_energy=False):
    import gurobipy as gp
    if not 10<=seconds<=180:raise ValueError('bounded real-first chart probe required')
    started=time.monotonic();deadline=started+seconds;saved=json.loads(source.read_text())
    face=json.loads(face_proof.read_text());direction=json.loads(direction_path.read_text());trace=json.loads(crossings.read_text())
    if face['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('different frozen source')
    base=audited_active_core(saved['shared_leaf'],deadline=deadline)
    if tuple(base['selected'])!=tuple(face['zero_face']['selected_zero_words']):raise ValueError('different actual zero chart')
    if chart_report is not None:
        proposal=json.loads(chart_report.read_text())
        if (swap is not None or proposal['status']!='native_cube_survivor_NOT_QUBO_feasibility'
                or proposal['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest()):
            raise ValueError('an unmodified cube-survivor report on this exact face is required')
        chart=tuple(proposal['selected_zero_words']);mask=(1<<base['width'])-1
        if len(chart)!=len(base['selected']) or len(set(chart))!=len(chart) or any(mask^w not in chart for w in chart):
            raise ValueError('cube-survivor chart lost size or complementary consistency')
    elif swap is None:
        proposals={r['original_word']:r['new_word'] for r in trace['records'] if r['new_word'] is not None}
    else:
        i,j=swap
        if (not 0<=i<j<base['width'] or base['right_weights'][i] or base['right_weights'][j]
                or not base['left_weights'][i] or (base['left_weights'][i]-base['left_weights'][j])%base['modulus']):
            raise ValueError('equal nonzero left-only weights required for conditional transposition')
        proposals={w:swap_word(w,i,j) for w in direction['released_antipodal_pair_words']}
    if chart_report is None:chart=paired_alias_chart(base['selected'],direction['released_antipodal_pair_words'],proposals,base['width'])
    check_prefix_chart(base,chart);n=base['width'];_,Z=features(chart,n);Z=Z.astype(np.int64)
    shift=copy_objective_shift(base);checker=HalfCubeOracle(base);known=set(base['selected'])|set(chart)
    Zkept,Fadded=alias_phase_rows(base['selected'],chart,n);phase=bool(alias_energy)
    known.update(w^(1<<i) for w in chart for i in range(n));records=[];pending=[]
    report=dict(format='cryptoqubo.collective8192-alias-chart-feasibility.v1',source=source.as_posix(),
        source_cell=saved['normalized_source_cell'],selected_zero_words=chart,original_selected=base['selected'],
        changed_old_words=sorted(set(base['selected'])-set(chart)),status='real_feasibility_search',
        proposal_rule='cube_screened_window' if chart_report is not None else 'first_crossing' if swap is None else 'conditional_equal_weight_transposition',
        conditional_swap=swap,chart_proposal_path=chart_report.as_posix() if chart_report is not None else None,
        alias_energy_phase_requested=bool(alias_energy),
        source_face_sha256=hashlib.sha256(face_proof.read_bytes()).hexdigest(),
        records=records,pending_integer_points=pending,public_catalog_mutated=False,
        bounded_numeric_infeasibility_NOT_a_general_leaf_proof=True)
    def save():report.update(valid_constraint_words=sorted(known),seconds=time.monotonic()-started);atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('collective_alias_chart_real_feasibility',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.
            model.Params.Method=1;model.Params.FeasibilityTol=1e-9;cap=10000
            q=model.addMVar(Z.shape[1],lb=-cap-shift,ub=cap-shift);radius=model.addVar(lb=2,ub=cap)
            zero_constraint=model.addConstr((Zkept if phase else Z).astype(float)@q==0)
            norm_upper=model.addConstr(q+shift<=radius);norm_lower=model.addConstr(q+shift>=-radius)
            model.setObjective(Fadded.sum(axis=0).astype(float)@q if phase else radius);active=set();inequality_blocks=[]
            def add(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F,h=rows(base,fresh)
                constraint=model.addConstr(F.astype(float)@q>=h.astype(float));inequality_blocks.append((fresh,constraint));return len(fresh)
            add(known)
            if phase:install_primal_start(model,q,radius,base['seed'],shift)
            for iteration in range(40):
                if time.monotonic()+2>=deadline:break
                calls=optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5)
                row=dict(iteration=iteration,stage='alias_energy' if phase else 'COPY_norm',numeric_status=int(model.Status),solutions=int(model.SolCount),lp_calls=calls);records.append(row)
                if not model.SolCount:
                    report['status']='numeric_bounded_infeasible' if model.Status==gp.GRB.INFEASIBLE else 'real_search_unresolved'
                    save();return report
                point=q.X.copy();row.update(numeric_COPY_norm=float(np.max(np.abs(point+shift))),numeric_coefficients=point.tolist());save()
                if phase:
                    value=float(np.sum(Fadded@point));row['numeric_alias_energy_sum']=value;save()
                    if value>1e-6:
                        if model.Status==gp.GRB.OPTIMAL:
                            kept_words=sorted(set(base['selected'])&set(chart));new_words=sorted(set(chart)-set(base['selected']))
                            proposal=dict(inequality_word_weights=[(int(w),float(v)) for words,c in inequality_blocks for w,v in zip(words,c.Pi) if abs(v)>1e-8],
                                zero_word_weights=[(int(w),float(v)) for w,v in zip(kept_words,zero_constraint.Pi) if abs(v)>1e-8]+[(int(w),-1.) for w in new_words],
                                maximum_coefficient_bound_reduced_cost=float(np.max(np.abs(q.RC))),
                                maximum_COPY_norm_dual=float(max(np.max(np.abs(norm_upper.Pi)),np.max(np.abs(norm_lower.Pi)))),
                                radius_reduced_cost=float(radius.RC),NOT_an_exact_proof=True)
                            report.update(status='numeric_alias_minimum_positive_in_bounded_relaxation',objective_dual_word_proposal=proposal);save()
                            proof=recover_alias_objective_obstruction(base,chart,proposal)
                            if proof is not None:report.update(status='exact_fixed_alias_chart_obstruction',exact_alias_chart_obstruction=proof)
                            save();return report
                        continue
                    if np.max(np.abs(Z@point),initial=0)>1e-6:
                        report['status']='numeric_alias_zero_residual_failed';save();return report
                bad,audit=checker.scan(point,deadline=deadline);row['numeric_cube_audit']=audit
                if bad is None:report['status']='numeric_audit_deadline';save();return report
                if bad:
                    row['new_cuts']=add(bad);model.Params.Method=1;save()
                    if not row['new_cuts']:report['status']='separation_stalled';save();return report
                    continue
                report.update(status='full_cube_numeric_chart_feasible',numeric_coefficients=point.tolist(),numeric_COPY_norm=row['numeric_COPY_norm']);save()
                for candidate in common_denominator_candidates(point,Z,maximum=256,denominator_limit=64):
                    if time.monotonic()+1>=deadline:break
                    if assembled_score(candidate,shift)[0]>256:continue
                    pending.append(dict(coefficients=candidate,status='pending_exact_cube_audit'));save()
                    bad,exact=checker.scan(candidate,exact=True,deadline=deadline);pending[-1].update(status=exact['status'],audit=exact);save()
                    if bad is None:break
                    if bad or exact['status']!='verified':continue
                    from scripts.polish_projected_six_star_core import export_audited_core
                    leaf,physical=export_audited_core(base,candidate,exact)
                    report.update(status='verified_finite_collective_alias_chart',shared_leaf=leaf,disjoint_leaf=physical,
                        best_core_coefficients=candidate,assembled_score=assembled_score(candidate,shift),
                        uniform_compiler_NOT_claimed=True);save();return report
                if phase and time.monotonic()+5<deadline:
                    report['phase1_full_cube_numeric_point']=point.tolist()
                    model.addConstr(Fadded.astype(float)@q==0);model.setObjective(radius)
                    install_primal_start(model,q,radius,point,shift);phase=False;save();continue
                return report
    report['status']='real_search_unresolved';save();return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--face-proof',type=Path,required=True);p.add_argument('--direction',type=Path,required=True)
    p.add_argument('--crossings',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=100);p.add_argument('--swap',type=int,nargs=2);p.add_argument('--chart-report',type=Path)
    p.add_argument('--alias-energy',action='store_true')
    a=p.parse_args();run(a.source,a.face_proof,a.direction,a.crossings,a.output,seconds=a.seconds,swap=a.swap,chart_report=a.chart_report,alias_energy=a.alias_energy)
