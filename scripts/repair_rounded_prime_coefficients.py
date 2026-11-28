"""Small integer-box repair of an actual zero-lattice nearest-plane point.

For delta in[-R,R]^d,a Boolean feature row F can lose at most R*||F||1.
Scan the ENTIRE cube and retain every row E_base<required+R*||F||1.
All skipped inequalities are then valid for every point in the repair box.
The integer model keeps the chosen semantic zeros exactly. A positive still
faces an independent complete integer energy/semantic audit before export.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.recover_catalog_zero_lattice import profile_case,verify_actual_units
from scripts.recondition_leaf_integer_lattice import babai_nearest_rows,babai_qr_rows
from scripts.polish_streaming_fixed_leaf import features,side_residues,thresholds,separate,score,atomic_json
from scripts.exactify_fixed_modular_candidate import qubo_energies


def critical_rows(base,width,left,right,modulus,radius,*,deadline=None,limit=100000):
    words=[];energies=[];bounds=[];checked=0
    for start in range(0,1<<width,32768):
        if deadline is not None and time.monotonic()>=deadline:raise TimeoutError('interval screen incomplete')
        w=np.arange(start,min(start+32768,1<<width),dtype=np.uint64)
        bits=((w[:,None]>>np.arange(width,dtype=np.uint64))&1).astype(np.int8);energy=qubo_energies(bits,base)
        required=thresholds(w,left,right,(len(left)-1).bit_length(),modulus,1)
        population=bits.sum(axis=1,dtype=np.int64);features_count=1+population*(population+1)//2
        active=np.flatnonzero(energy<required+radius*features_count)
        words.extend(map(int,w[active]));energies.extend(map(int,energy[active]));bounds.extend(map(int,required[active]));checked+=len(w)
        if len(words)>limit:raise ValueError('critical interval row pool exceeded explicit100000guard')
    return np.asarray(words,dtype=np.uint64),np.asarray(energies,dtype=np.int64),np.asarray(bounds,dtype=np.int64),checked


def run(profile_path,relaxation,recovery,output,*,scale=1.375,radius=2,seconds=45,export_box=None):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if not 1<=radius<=8 or not 10<=seconds<=90:raise ValueError('finite coefficient-box repair required')
    profile=json.loads(profile_path.read_text());prior=json.loads(relaxation.read_text());basis_record=json.loads(recovery.read_text());case,L,R=profile_case(profile)
    if (basis_record['profile_sha256']!=hashlib.sha256(profile_path.read_bytes()).hexdigest() or basis_record['relaxation_sha256']!=hashlib.sha256(relaxation.read_bytes()).hexdigest()
            or prior['modulus']!=case['modulus'] or tuple(prior['selected_words'])!=case['selected']):raise ValueError('source-bound full lattice and LP center required')
    point=np.asarray(next(a['continuous_coefficients'] for a in prior['attempts'] if a.get('status')=='lp_feasible'),dtype=float)
    B=sp.Matrix(basis_record['full_reduced_integer_basis']);base,_=babai_nearest_rows(B,scale*point,babai_qr_rows(B))
    n=case['width'];m=case['modulus'];_,Z=features(case['selected'],n);Z=Z.astype(np.int64);cap=max(map(abs,profile['source_coefficients']))-1
    if np.any(Z@np.asarray(base,dtype=np.int64)) or score(base)[0]+radius>cap:raise ValueError('exact lattice base or strict coefficient-gain box invalid')
    left,right=side_residues(L,m),side_residues(R,m)
    words,energy,required,checked=critical_rows(base,n,left,right,m,radius,deadline=deadline)
    _,F=features(words,n);F=F.astype(np.int64);lower=required-energy
    result=dict(format='cryptoqubo.interval-integer-prime-repair.v1',status='prepared_exact_global_repair_box',modulus=m,case=case,
        profile_sha256=hashlib.sha256(profile_path.read_bytes()).hexdigest(),source_catalog_sha256=profile['catalog_sha256'],
        relaxation_sha256=hashlib.sha256(relaxation.read_bytes()).hexdigest(),recovery_sha256=hashlib.sha256(recovery.read_bytes()).hexdigest(),
        base_coefficients=base,base_maxQ=score(base)[0],radius=radius,scale=scale,strict_gain_cap=cap,
        entire_interval_cube_assignments=checked,critical_rows=len(words),all_omitted_rows_proved_safe_for_every_box_point=True,
        selected_semantic_zero_rows_kept=True,global_optimality_NOT_claimed=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():result['seconds']=time.monotonic()-started;atomic_json(output,result)
    save()
    if export_box is not None:
        if export_box.exists():raise ValueError('fresh immutable box destination required')
        export_box.parent.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(export_box,F=F.astype(np.int8),Z=Z.astype(np.int8),lower=lower,
            base=np.asarray(base,dtype=np.int64),radius=np.asarray(radius),
            hint=np.clip(np.rint(scale*point-np.asarray(base)), -radius,radius).astype(np.int64),
            metadata=np.asarray(json.dumps(dict(profile=profile_path.as_posix(),profile_sha256=result['profile_sha256'],
                case=case,complete_interval_cube_assignments=checked,critical_rows=len(words),strict_gain_cap=cap))))
        result.update(status='exact_interval_integer_box_exported_NOT_solved',box=export_box.as_posix(),box_sha256=hashlib.sha256(export_box.read_bytes()).hexdigest())
        save();print({k:result[k] for k in ('status','radius','critical_rows','seconds')},flush=True);return result
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('small_coefficient_rounding_box',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=2
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1;model.Params.Heuristics=.5
            delta=model.addMVar(len(base),lb=-radius,ub=radius)
            model.addMConstr(Z.astype(float),delta,gp.GRB.EQUAL,np.zeros(len(Z)))
            model.addMConstr(F.astype(float),delta,gp.GRB.GREATER_EQUAL,lower.astype(float));model.setObjective(0)
            model.Params.TimeLimit=min(2,max(.01,deadline-time.monotonic()));model.optimize()
            result['LP_status']=int(model.Status)
            if model.Status==gp.GRB.INFEASIBLE:result['status']='solver_reported_local_REAL_box_infeasible_NOT_global';save();return result
            if model.SolCount:delta.Start=np.rint(delta.X)
            delta.VType=gp.GRB.INTEGER;model.Params.SolutionLimit=1;model.Params.TimeLimit=max(.01,deadline-time.monotonic());model.optimize()
            result.update(integer_solver_status=int(model.Status),solutions=int(model.SolCount))
            if model.SolCount:
                change=np.rint(delta.X).astype(np.int64)
                if np.max(np.abs(delta.X-change))>1e-6 or np.any(np.abs(change)>radius) or np.any(Z@change) or np.any(F@change<lower):raise ValueError('integer repair point violated exact box rows')
                q=tuple(int(a+b) for a,b in zip(base,change));bad,audit=separate(q,left,right,m,1,exact=True)
                if bad or audit['status']!='verified' or score(q)[0]>cap:raise ValueError('interval proof contradicted complete integer cube audit')
                audit.update(integer_arithmetic=True,assignments=1<<n);pairs=verify_actual_units(case,q,audit)
                zeros=tuple((w&((1<<len(L))-1),w>>len(L),0) for w in audit['all_zero_words']);entry=(len(L),len(R),L,R,(),zeros,list(q),[])
                result.update(status='verified_conditioned_prime_gain_REQUIRES_independent_replay',coefficients=q,integer_audit=audit,
                    all_unit_pairs=len(pairs),actual_score=score(q),legacy_entry=entry,integer_delta=tuple(map(int,change)))
            else:result['status']='no_local_integer_box_point_NOT_global_infeasibility'
    save();print({k:result.get(k) for k in ('status','modulus','base_maxQ','radius','critical_rows','actual_score','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('profile','relaxation','recovery','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--scale',type=float,default=1.375);p.add_argument('--radius',type=int,default=2);p.add_argument('--seconds',type=float,default=45);p.add_argument('--export-box',type=Path)
    a=p.parse_args();run(a.profile,a.relaxation,a.recovery,a.output,scale=a.scale,radius=a.radius,seconds=a.seconds,export_box=a.export_box)
