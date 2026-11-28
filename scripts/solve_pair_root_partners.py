"""Finish the higher-nullity partner search in original integer coordinates.

Primitive rational-nullspace vectors need not span the saturated INTEGER
kernel. Solve for the40original affine coefficients instead;full care
bounds derive finite exact coefficient bounds. LP first;integer search
only where the LP permits additional uncovered-row coverage.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_pair_root_cover_cell import pair_cover
from scripts.quadratic_teacher_rank_screen import modular_rank_certificate
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify_upper(A,Z,forced,obj,constant,certificate):
    D=certificate['scale'];lo=certificate['lower_row_weights'];up=certificate['upper_row_weights'];eq=certificate['forced_row_weights']
    if type(D)is not int or D<=0 or any(type(a)is not int or a>0 for _,a in lo)or any(type(a)is not int or a<0 for _,a in up):
        raise ValueError('exact signs of range dual weights required')
    forced=set(forced);total=[-D*int(v)for v in obj];rhs=D*constant
    for rows,kind in((lo,'lower'),(up,'upper'),(eq,'forced')):
        if len({i for i,a in rows})!=len(rows):raise ValueError('distinct proof rows required')
        for i,a in rows:
            if type(i)is not int or not 0<=i<len(A)or type(a)is not int or kind=='forced'and i not in forced:raise ValueError('proof row outside actual forced/range domain')
            for j,v in enumerate(A[i]):total[j]+=a*int(v)
            if kind=='upper':rhs+=a
            elif kind=='forced':rhs+=a*int(Z[i])
    if any(total)or rhs!=certificate['coverage_upper_bound_numerator']or rhs>=D:
        raise ValueError('exact integer new-coverage upper bound below1required')
    return dict(all_affine_coefficients_cancel_exactly=True,upper_bound_numerator=rhs,upper_bound_denominator=D,
        no_integer_affine_partner_covers_a_new_row_for_this_known_root=True)


def solve(source,pool,root_index,literal_phase,output,*,seconds=10):
    import gurobipy as gp
    from sympy import Matrix
    started=time.monotonic();saved=json.loads(pool.read_text());n=39;prefix=saved['prefix_words'];N=len(prefix);universe=(1<<N)-1
    if saved['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or not 0<=root_index<len(saved['root_functions'])or literal_phase not in(0,1):
        raise ValueError('source-bound current root and literal phase required')
    U,(c,row)=saved['root_functions'][root_index]
    if literal_phase:U^=universe;c,row=1-c,[-a for a in row]
    A=np.asarray([[1,*(w>>i&1 for i in range(n))]for w in prefix],dtype=np.int64)
    truth=np.asarray([U>>i&1 for i in range(N)],dtype=np.int64);Z=np.asarray([saved['target_output_column']>>i&1 for i in range(N)],dtype=np.int64)
    if not np.array_equal(A@np.asarray((c,*row),dtype=np.int64),truth):raise ValueError('known Boolean input root failed exact full care replay')
    forced=np.flatnonzero(truth!=Z);holes=np.zeros(N,dtype=np.int64);holes[saved['uncovered_care_indices']]=1
    weights=(2*truth-1)*holes;constant=int(np.sum((1-truth)*holes));obj=A.T@weights;baseline=np.asarray((1-c,*(-a for a in row)),dtype=np.int64)
    report=dict(format='cryptoqubo.original-coordinate-pair-root-completion.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        pool_sha256=hashlib.sha256(pool.read_bytes()).hexdigest(),root_index=root_index,literal_phase=literal_phase,
        status='unresolved',new_root_functions=[],original_integer_coordinates_used_no_unsaturated_basis_restriction=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('targeted_root_partner_original_coordinates',env=env)as model:
            model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.TimeLimit=seconds;model.Params.SoftMemLimit=.8
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9;model.Params.NumericFocus=2
            v=model.addMVar(n+1,lb=-gp.GRB.INFINITY);low=model.addConstr(A.astype(float)@v>=0);high=model.addConstr(A.astype(float)@v<=1)
            equal=model.addConstr(A[forced].astype(float)@v==Z[forced].astype(float));model.setObjective(obj.astype(float)@v+constant,gp.GRB.MAXIMIZE)
            model.optimize();report['LP_status']=int(model.Status)
            if model.SolCount:report['numeric_LP_new_cover_upper_bound']=float(model.ObjVal)
            if model.Status==gp.GRB.OPTIMAL and model.ObjVal<1-1e-7:
                a=np.asarray(low.Pi);b=np.asarray(high.Pi);mu=np.asarray(equal.Pi)
                for D in range(1,257):
                    aa=np.rint(a*D).astype(np.int64);bb=np.rint(b*D).astype(np.int64);mm=np.rint(mu*D).astype(np.int64)
                    if np.any(aa>0)or np.any(bb<0):continue
                    rhs=int(D*constant+np.sum(bb)+mm@Z[forced]);cert=dict(scale=D,coverage_upper_bound_numerator=rhs,
                        lower_row_weights=[(i,int(x))for i,x in enumerate(aa)if x],upper_row_weights=[(i,int(x))for i,x in enumerate(bb)if x],
                        forced_row_weights=[(int(i),int(x))for i,x in zip(forced,mm)if x])
                    try:checked=verify_upper(A,Z,forced,obj,constant,cert)
                    except ValueError:continue
                    report.update(status='exact_no_new_integer_partner_coverage_for_this_known_root',exact_coverage_upper_bound=cert,independent_replay=checked);break
                if report['status']=='unresolved':report['status']='numeric_zero_cover_LP_NOT_exact'
            else:
                remaining=seconds-(time.monotonic()-started)
                if remaining>1:
                    minor=modular_rank_certificate(A)
                    if minor['rank']!=n+1:raise ValueError('full affine care rank required for finite original coefficient bounds')
                    inverse=Matrix(A[minor['row_indices']].tolist()).inv()
                    lb=np.asarray([math.ceil(sum(min(0,x)for x in inverse.row(i)))for i in range(n+1)],dtype=np.int64)
                    ub=np.asarray([math.floor(sum(max(0,x)for x in inverse.row(i)))for i in range(n+1)],dtype=np.int64)
                    if np.any(baseline<lb)or np.any(baseline>ub):raise ValueError('derived coefficient bound excludes known complement')
                    v.VType=gp.GRB.INTEGER;v.LB=lb;v.UB=ub
                    model.addConstr(obj.astype(float)@v+constant>=1)
                    model.Params.TimeLimit=max(1,seconds-(time.monotonic()-started));model.Params.SolutionLimit=1;model.Params.MIPFocus=1
                    model.optimize();report['integer_status']=int(model.Status)
                    if model.SolCount:
                        point=np.rint(v.X).astype(np.int64);values=A@point
                        if np.any((values<0)|(values>1))or np.any(values[forced]!=Z[forced]):raise ValueError('integer partner failed exact domain/forced-row check')
                        V=sum(int(x)<<i for i,x in enumerate(values));cover=pair_cover(U,V,saved['target_output_column'],universe)
                        new=sum(1<<i for i in saved['uncovered_care_indices'])&cover
                        if not new:raise ValueError('positive coverage solution failed exact new-row check')
                        form=(int(point[0]),tuple(map(int,point[1:])));value=V
                        if universe^value<value:value^=universe;form=(1-form[0],tuple(-a for a in form[1]))
                        report.update(status='verified_new_integer_affine_Boolean_partner',new_root_functions=[(value,form)],new_pair_cover_rows=new.bit_count(),
                            new_pair_cover_union=new,full_care_Boolean_and_forced_conditions_checked=True,original_coordinate_bounds=dict(lower=lb.tolist(),upper=ub.tolist()))
                    else:report['status']='integer_completion_no_incumbent_NOT_external_infeasibility'
                else:report['status']='LP_deadline_NOT_infeasibility'
    report['seconds']=time.monotonic()-started;atomic_json(output,report);print({k:report.get(k)for k in('status','root_index','literal_phase','new_pair_cover_rows','seconds')},flush=True);return report


def prepare(source,pool,analyses,manifest):
    rows=[];seen=set();sourcehash=hashlib.sha256(source.read_bytes()).hexdigest();poolhash=hashlib.sha256(pool.read_bytes()).hexdigest()
    for path in sorted(analyses.glob('completion*.json')):
        data=json.loads(path.read_text())
        if data['source_sha256']!=sourcehash or data['pool_sha256']!=poolhash or not data['complete_requested_interval']:raise ValueError('complete matching kernel analyses required')
        for row in data['cases']:
            key=(row['root_index'],row['literal_phase'])
            if key in seen:raise ValueError('duplicate root analysis')
            seen.add(key)
            if row['nullity']>1:rows.append(key)
    if len(seen)!=910 or len(rows)!=36:raise ValueError('complete455signed-root census and36higher-nullity cases required')
    directory=manifest.parent/manifest.stem.removesuffix('_manifest')
    jobs=[dict(name=f'partner_{i}_{p}',threads=1,args=['scripts/solve_pair_root_partners.py','solve','--source',source.as_posix(),
        '--pool',pool.as_posix(),'--root-index',str(i),'--literal-phase',str(p),'--output',(directory/f'partner_{i}_{p}.json').as_posix(),'--seconds','12'])for i,p in sorted(rows)]
    atomic_json(manifest,dict(output_directory=directory.as_posix(),jobs=jobs));print(dict(jobs=len(jobs)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='mode',required=True)
    a=sub.add_parser('prepare')
    for name in('source','pool','analyses','manifest'):a.add_argument('--'+name,type=Path,required=True)
    b=sub.add_parser('solve')
    for name in('source','pool','output'):b.add_argument('--'+name,type=Path,required=True)
    b.add_argument('--root-index',type=int,required=True);b.add_argument('--literal-phase',type=int,required=True);b.add_argument('--seconds',type=float,default=10)
    a=p.parse_args()
    if a.mode=='prepare':prepare(a.source,a.pool,a.analyses,a.manifest)
    else:solve(a.source,a.pool,a.root_index,a.literal_phase,a.output,seconds=a.seconds)
