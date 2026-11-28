"""Free both COUNTED offset ports during finite physical-port resynthesis.

The old routed search fixed their cell to 1-A*B. Here they can participate in
any quadratic term. All four offset faces are audited on the complete active
cube. Three high COPY pairs are then restored by an integer composition
proof. There are no new variables, hidden auxiliaries, or changed decoders.
"""
from pathlib import Path
from itertools import combinations
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_routed_copy_inverse_leaf import geometry,rows,HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import score,features,atomic_json,common_denominator_candidates
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.modular_qubo import _covered_residues


def offset_geometry(modulus,source=None,extra_coordinates='none',*,gauge_override=None,frontier=False):
    old=geometry(modulus,source,gauge_override=gauge_override,extra_coordinates=extra_coordinates,frontier=frontier);n=old['width'];width=n+2
    if width>(30 if frontier else 26):raise ValueError('finite counted-offset active-cube guard exceeded')
    seed=restrict_coefficients(old['seed'],tuple((i,0,1) for i in range(n)),width)
    c,l,p=_zero_auxiliary_terms(seed,width);p=dict(p);p[n,n+1]=-1
    seed=tuple(_zero_auxiliary_vector(c+1,l,p))
    selected=tuple(w|(1<<n)|(1<<(n+1)) for w in old['selected'])
    case=dict(modulus=modulus,width=width,left_weights=(*old['left_weights'],old['left_offset'],0),
        right_weights=(*old['right_weights'],0,old['right_offset']),left_offset=0,right_offset=0,
        seed=seed,selected=selected,unpinned_case=old,source=old['source'],
        original_core_variables=n,offset_one_ports=(n,n+1),extra_coordinates=extra_coordinates)
    _,F,bounds=rows(case,selected)
    if np.any(bounds) or np.any(F.astype(np.int64)@np.asarray(seed)):
        raise AssertionError('counted offset source witnesses changed')
    return case


def wrap_offset(case,q,audit):
    n=case['width'];old=case['unpinned_case'];m=case['modulus'];na=old['left_active']
    if audit.get('status')!='verified' or not audit.get('integer_arithmetic') or audit['assignments']!=1<<n:
        raise ValueError('complete exact integer audit of ALL offset faces required')
    _,F,_=rows(case,case['selected'])
    if np.any(F.astype(np.int64)@np.asarray(q)):raise ValueError('complete source unit witnesses lost')
    high=old['free_right_weights'];H=m//8
    left=(old['left_offset'],*old['left_weights'][:na],*((-v)%m for v in high))
    right=(old['right_offset'],*old['right_weights'][na:],*high)
    if any(_covered_residues(m,b)!=frozenset(range(m)) for b in (left,right)):
        raise ValueError('full counted residue interfaces are not complete')
    nl=len(left);nf=nl+len(right);core=old['width']
    ports=(*range(1,na+1),*range(nl+1,nl+1+core-na),0,nl)
    cc,ll,pp=_zero_auxiliary_terms(q,n);linear=[0]*nf;pairs={}
    for i,v in enumerate(ll):linear[ports[i]]=v
    for (i,j),v in pp.items():pairs[tuple(sorted((ports[i],ports[j])))]=v
    high_pairs=[]
    for j in range(3):
        a,b=na+1+j,nl+1+core-na+j;high_pairs.append((a,b))
        linear[a]+=1;linear[b]+=1;pairs[a,b]=-2
    result=tuple(_zero_auxiliary_vector(cc,linear,pairs))
    aliases=[None]*nf
    for i,p in enumerate(ports):aliases[p]=(i,0,1)
    for j,(a,b) in enumerate(high_pairs):aliases[a]=aliases[b]=(n+j,0,1)
    expected=restrict_coefficients(q,tuple((i,0,1) for i in range(n)),n+3)
    if restrict_coefficients(result,tuple(aliases),n+3)!=expected:
        raise AssertionError('whole counted-offset polynomial contraction failed')
    # For ANY core residues, if xy!=1 mod8 a multiple-of8 high shift cannot
    # make it1. If xy==1 mod8, x,y are odd and x-y==0 mod8, so delta^2 and
    # delta*(x-y) vanish modm. Thus no assumption on digit parity is needed.
    # All offset faces themselves were already included in the core audit.
    if m<64 or m&(m-1) or H%8 or H*H%m or any(v%H for v in high):
        raise AssertionError('whole-face parity and high-orbit lemma hypotheses failed')
    zeros=[];unit_pairs=set()
    for w in case['selected']:
        cb=tuple(w>>i&1 for i in range(n))
        x=sum(v*b for v,b in zip(case['left_weights'],cb))%m
        y=sum(v*b for v,b in zip(case['right_weights'],cb))%m
        for hword in range(8):
            delta=sum(v for j,v in enumerate(high) if hword>>j&1)%m
            pair=((x-delta)%m,(y+delta)%m)
            if pair[0]*pair[1]%m!=1:raise AssertionError('high lift changed inverse truth')
            unit_pairs.add(pair)
            word=sum(bit<<port for bit,port in zip(cb,ports))
            word+=sum(((hword>>j)&1)*((1<<a)+(1<<b)) for j,(a,b) in enumerate(high_pairs))
            zeros.append(word)
    if len(unit_pairs)!=m//2 or {y for x,y in unit_pairs}!=set(range(1,m,2)):
        raise AssertionError('full modular unit coverage lost')
    quality=score(result)
    return dict(status='sat',mode='product',modulus=m,target=1,left_basis=left,right_basis=right,
        left_offset=0,right_offset=0,auxiliary_bits=0,coefficients=result,existing_variables=nf,
        max_abs_coefficient=quality[0],nonzero_coefficients=quality[1],coefficient_l1=quality[2],
        core_ports=ports,verification=dict(status='verified',all_zero_words=sorted(zeros),
            covered_semantics=len(unit_pairs),assignments=1<<nf,core_audit=audit,
            compositional_integer_proof=True,all_four_offset_faces_exhaustively_audited=True,
            whole_cube_high_orbit_truth_invariant=True,hidden_auxiliary_bits=0,
            free_high_COPY_pairs=high_pairs,full_residue_interface_method='exact_subset_sum_residue_dynamic_program'),
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)


def run(modulus,output,seconds=160,relaxation_only=False,extra_coordinates='none',*,frontier=False,integer_cap=2):
    import gurobipy as gp
    if not 1<=seconds<=(480 if frontier else 180) or integer_cap not in (2,4):raise ValueError('finite campaign budget and integer cap required')
    started=time.monotonic();deadline=started+seconds;case=offset_geometry(modulus,extra_coordinates=extra_coordinates,frontier=frontier)
    if frontier:
        from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
        oracle=GrayHalfCubeOracle(case)
    else:oracle=HalfCubeOracle(case)
    bad,audit=oracle.scan(case['seed'],exact=True)
    if bad:raise AssertionError('old exact joint-pin seed failed all offset faces')
    best=wrap_offset(case,case['seed'],audit);bestq=case['seed'];baseline=score(best['coefficients']);stages=[]
    _,zeroF,_=rows(case,case['selected']);master=set(case['selected'])
    master.update(w^(1<<i) for w in case['selected'] for i in range(case['width']))
    master.update(map(int,np.random.default_rng(395).choice(1<<case['width'],512,replace=False)))
    reason='deadline';iterations=0;last_numeric_point=None;last_numeric_radius=None;last_numeric_complete=False
    def report(status_reason):
        return dict(format='cryptoqubo.offset-routed-inverse-leaf.v1',modulus=modulus,
            status='verified_Q2' if score(best['coefficients'])[0]<=2 else 'no_new_Q2_certificate',
            frontier=frontier,integer_cap=integer_cap,
            stop_reason=status_reason,seed_source=case['source'],seed_core_coefficients=case['seed'],
            extra_coordinates=extra_coordinates,
            best_core_coefficients=bestq,core_variables=case['width'],actual_disjoint_variables=best['existing_variables'],
            baseline_score=baseline,best_score=score(best['coefficients']),best_certificate=best,stages=stages,
            LP_iterations=iterations,master_rows=len(master),master_words=sorted(master),
            last_numeric_coefficients=tuple(map(float,last_numeric_point)) if last_numeric_point is not None else None,
            last_numeric_radius=last_numeric_radius,last_numeric_point_complete_cube_verified=last_numeric_complete,
            last_numeric_point_is_integer_certificate=False,seconds=time.monotonic()-started,
            public_catalog_mutated=False,exact_UNSAT_proved=False,uniform_linear_recurrence_proved=False,
            scope='All quadratic terms on original counted core AND offset ports; original unit witnesses retained. Every offset face audited, three high COPY pairs restored and fully counted. Restricted-chart result only.')
    def consider(q,full=None):
        nonlocal best,bestq
        q=tuple(map(int,q))
        if np.any(zeroF.astype(np.int64)@np.asarray(q)):return False
        if full is None:
            bad,full=oracle.scan(q,exact=True,deadline=deadline)
            if bad is None or bad:return False
        elif full.get('status')!='verified' or not full.get('integer_arithmetic') or full['assignments']!=1<<case['width']:
            raise ValueError('complete exact oracle audit required for point reuse')
        candidate=wrap_offset(case,q,full)
        if score(candidate['coefficients'])<score(best['coefficients']):best,bestq=candidate,q
        atomic_json(output.with_name(output.stem+'_last_verified_point.json'),report('verified_integer_checkpoint_only'))
        return True
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('free_counted_offset_ports',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(len(case['seed']),lb=-gp.GRB.INFINITY)
            _,F,bounds=rows(case,sorted(master))
            model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
            model.addMConstr(zeroF.astype(float),q,gp.GRB.EQUAL,np.zeros(len(case['selected'])))
            model.setObjective(0);model.Params.TimeLimit=3;model.optimize()
            if model.Status==gp.GRB.INFEASIBLE:raise AssertionError('unbounded LP rejected verified seed')
            stages.append(dict(stage='unbounded_feasibility_first',status=int(model.Status),exact_seed_full_cube=audit))
            radius=model.addVar(lb=0);qenv=np.eye(len(case['seed']))
            caps=model.addMConstr(np.vstack((qenv,-qenv)),q,gp.GRB.LESS_EQUAL,np.zeros(2*len(qenv)))
            for c in caps.tolist():model.chgCoeff(c,radius,-1)
            model.setObjective(radius,gp.GRB.MINIMIZE)
            if frontier:
                model.update();q.PStart=np.asarray(case['seed'],dtype=float)
                radius.PStart=float(max(map(abs,case['seed'])))
            while time.monotonic()<deadline:
                model.Params.TimeLimit=min(20. if frontier else 3.,max(.01,deadline-time.monotonic()));model.optimize();iterations+=1
                if frontier:
                    stages.append(dict(stage='frontier_norm_master',iteration=iterations,numeric_status=int(model.Status),
                        solutions=int(model.SolCount),master_rows=len(master),solver_seconds=float(model.Runtime),
                        numeric_radius=float(radius.X) if model.SolCount else None))
                    print(dict(stage='frontier_norm_master',iteration=iterations,status=int(model.Status),
                        solutions=int(model.SolCount),master_rows=len(master),
                        numeric_radius=float(radius.X) if model.SolCount else None),flush=True)
                if not model.SolCount:
                    reason='solver_unresolved'
                    if frontier and model.Status==gp.GRB.TIME_LIMIT:continue
                    break
                last_numeric_point=q.X.copy();last_numeric_radius=float(radius.X);last_numeric_complete=False
                bad,full=oracle.scan(q.X,deadline=deadline,**({'early_violations':True} if frontier else {}))
                if bad is None:reason='oracle_deadline';break
                if bad:
                    novel=sorted(set(bad)-master)
                    if not novel:reason='numeric_repeat';break
                    master.update(novel);_,F,bounds=rows(case,novel)
                    model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                    if frontier and iterations%5==0:
                        atomic_json(output.with_name(output.stem+'_unverified_progress.json'),dict(
                            format='cryptoqubo.offset-routed-incomplete-search.v1',modulus=modulus,
                            frontier=True,status='unverified_numeric_point_not_a_certificate',
                            seed_source=case['source'],seed_core_coefficients=case['seed'],
                            extra_coordinates=extra_coordinates,core_variables=case['width'],
                            master_words=sorted(master),numeric_coefficients=tuple(map(float,last_numeric_point)),
                            numeric_radius=last_numeric_radius,complete_numeric_cube=False,
                            integer_certificate=False,exact_UNSAT_proved=False))
                    continue
                relaxed=q.X.copy();bound=float(radius.X)
                last_numeric_complete=True
                stages.append(dict(stage='all_counted_offset_faces_real_norm',numeric_radius=bound,
                    numeric_status=int(model.Status),master_rows=len(master),complete_numeric_cube=full))
                # Durable continuation state, explicitly NOT an integer leaf.
                # Recompute all row labels from these words on resumption.
                atomic_json(output.with_name(output.stem+'_relaxation.json'),dict(
                    format='cryptoqubo.offset-routed-relaxation.v1',modulus=modulus,
                    status='unverified_numeric_relaxation_not_catalog_entry',seed_source=case['source'],
                    seed_core_coefficients=case['seed'],core_variables=case['width'],
                    extra_coordinates=extra_coordinates,
                    frontier=frontier,integer_cap=integer_cap,
                    numeric_coefficients=tuple(map(float,relaxed)),numeric_radius=bound,
                    numeric_status=int(model.Status),master_words=sorted(master),
                    complete_numeric_cube=full,integer_certificate=False,
                    exact_UNSAT_proved=False,uniform_linear_recurrence_proved=False))
                if relaxation_only:
                    reason='saved_relaxation_only_not_integer_certificate';break
                for trial in common_denominator_candidates(relaxed,zeroF,maximum=integer_cap if frontier else 32,denominator_limit=8):
                    # A larger norm cannot beat this exact incumbent. Avoid
                    # spending the integer-refinement budget replaying it.
                    if score(trial)[0]>score(best['coefficients'])[0]:continue
                    consider(trial)
                    if time.monotonic()>=deadline:break
                if score(best['coefficients'])[0]<=2:reason='verified_Q2';break
                if bound>integer_cap+1e-7:reason='fixed_teacher_real_point_above_target_cap_not_exact';break
                # Nearest integer recovery on the completed LP face succeeded
                # at1024 where a direct min-radius MIP stalled at its root.
                from scripts.resume_offset_routed_integer import bounded_integer_point
                while time.monotonic()<deadline:
                    _,integerF,integerbounds=rows(case,sorted(master))
                    point,integer=bounded_integer_point(integerF,integerbounds,zeroF,relaxed,
                        'gurobi-nearest',min(25.,max(.01,deadline-time.monotonic())),
                        coefficient_cap=2 if bound<=2+1e-7 else integer_cap,maximum_coefficients=466 if frontier else 352)
                    stages.append(dict(stage='nearest_integer_after_feasibility',**integer))
                    if point is None:reason='integer_refinement_unresolved';break
                    trial=np.asarray(point,dtype=np.int64)
                    if np.any(integerF.astype(np.int64)@trial<integerbounds) or np.any(zeroF.astype(np.int64)@trial):
                        raise AssertionError('integer recovery failed master replay')
                    bad,full=oracle.scan(trial,exact=True,deadline=deadline,**({'early_violations':True} if frontier else {}))
                    if bad is None:reason='oracle_deadline';break
                    if not bad:
                        accepted=consider(trial,full)
                        reason=('verified_Q2' if score(best['coefficients'])[0]<=2 else 'verified_integer_bounded_point') if accepted else 'integer_point_rejected'
                        stages.append(dict(stage='integer_point',accepted=accepted,numeric_status=integer['numeric_status'],
                            core_score=score(tuple(map(int,trial))),complete_integer_cube=full));break
                    novel=sorted(set(bad)-master)
                    if not novel:reason='numeric_repeat';break
                    master.update(novel);_,F,bounds=rows(case,novel)
                    if len(master)>20000:reason='finite_integer_master_guard';break
                    relaxed=trial
                break
    data=report(reason);atomic_json(output,data)
    print(dict(modulus=modulus,status=data['status'],reason=reason,best=data['best_score'],seconds=data['seconds']),flush=True)
    return data


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,choices=(1024,2048,4096),required=True)
    p.add_argument('--seconds',type=float,default=160);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--relaxation-only',action='store_true')
    p.add_argument('--extra-coordinates',choices=('none','first','sign'),default='none')
    p.add_argument('--frontier',action='store_true');p.add_argument('--integer-cap',type=int,choices=(2,4),default=2)
    a=p.parse_args();run(a.modulus,a.output,a.seconds,a.relaxation_only,a.extra_coordinates,frontier=a.frontier,integer_cap=a.integer_cap)
