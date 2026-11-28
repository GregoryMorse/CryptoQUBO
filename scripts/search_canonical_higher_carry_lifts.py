"""Canonical dyadic count-cell prediction,then only targeted height solves.

Let A be the complete0/1affine care matrix and N an INTEGER inverse of a
selected square minor. For a parity mask a,let r be its0/1truth vector,
R=A*N*r_minor. A divisor D=2^t cell S in{0,1,D,D+1} can exist only if
R-r is divisible by D. Define z=(R-r)/D. EVERY such cell has

    y = z + C*h, C=A*N, h in{0,1}^minor_width,

up to complementing the low remainder. Thus y modulo the old affine phase
is predicted by z mod2,INDEPENDENTLY of the unknown height h. Unimodularity
also proves that repeated lifts of the same mask cannot add function classes.
If z is0/1or-1/0,the cell is constructed directly,without an ILP.
Only predictions that can improve the stored carry program trigger height LP
and integer checks. Every accepted program still needs native compilation.
"""
from pathlib import Path
from itertools import combinations
from threading import Timer
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.search_cross_chart_affine_cells import physical_program_score
from compiler.affine_root_qubo import adjacent_root_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def canonical_refinement(A,inverse,minor,mask,divisor):
    if divisor not in(2,4,8):raise ValueError('reviewed dyadic count divisor required')
    bits=np.asarray([mask>>i&1 for i in range(A.shape[1]-1)],dtype=np.int64);r=(A[:,1:]@bits)%2
    coeff=inverse@r[minor];difference=A@coeff-r
    if np.any(difference%divisor):return None
    height=difference//divisor;free=None
    if int(height.min())>=0 and int(height.max())<=1:free=coeff.copy()
    elif int(height.min())>=-1 and int(height.max())<=0:free=-coeff;free[0]+=1
    if free is not None:
        S=A@free
        if np.any(~np.isin(S,[0,1,divisor,divisor+1]))or not np.array_equal(S//divisor,height%2):raise ValueError('direct canonical cell failed exact range/function identity')
    return dict(coeff=coeff,height=height,truth=height%2,free=free)


def height_lift(C,inverse,prototype,divisor,*,seconds):
    import gurobipy as gp
    z=prototype['height'];d=C.shape[1];report={}
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('canonical_height_LP',env=env)as model:
            model.Params.Threads=1;model.Params.TimeLimit=min(.7,seconds);model.Params.SoftMemLimit=1.
            h=model.addMVar(d,lb=0,ub=1);model.addConstr(C.astype(float)@h>=-z);model.addConstr(C.astype(float)@h<=1-z);model.setObjective(0);model.optimize()
            report['LP_status']=int(model.Status)
            if not model.SolCount:return None,report
            hint=np.rint(h.X)
        with gp.Model('canonical_height_integer',env=env)as model:
            model.Params.Threads=1;model.Params.TimeLimit=max(.05,seconds-.7);model.Params.SoftMemLimit=1.;model.Params.SolutionLimit=1
            h=model.addMVar(d,vtype=gp.GRB.BINARY);h.Start=hint;model.addConstr(C.astype(float)@h>=-z);model.addConstr(C.astype(float)@h<=1-z);model.setObjective(0);model.optimize();report['integer_status']=int(model.Status)
            if not model.SolCount:return None,report
            values=np.rint(h.X).astype(np.int64);y=z+C@values
            if np.any((y!=0)&(y!=1)):raise ValueError('canonical integer height failed exact full care')
            return prototype['coeff']+divisor*(inverse@values),report


def run(source,problem,roots,old_carry,old_bank,output,*,seconds=75,maximum_masks=256):
    from pysat.solvers import Solver
    started=time.monotonic();deadline=started+seconds
    if not 25<=seconds<=150 or not 1<=maximum_masks<=2048:raise ValueError('bounded canonical lift scan required')
    data=json.loads(source.read_text());old=json.loads(old_carry.read_text());pool=json.loads(roots.read_text());g=promoted_geometry(data['parent_base']);n=data['inputs'];words=data['input_words']
    with np.load(problem,allow_pickle=False)as f:A=f['A'];C=f['C'];N=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    if(pool['source_problem_sha256']!=hashlib.sha256(problem.read_bytes()).hexdigest()or meta['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or old['parent_carry_sha256']!=data['source_parent_carry_sha256']or not np.array_equal(N@A[minor],np.eye(n+1,dtype=np.int64))):raise ValueError('bound actual unimodular source required')
    affine=g['span'];quad=[affine.reduce(g['columns'][i]&g['columns'][j])[0]for i,j in combinations(range(n),2)];space=BinarySpan(quad);pivots=sorted(space.basis)
    def compact(v):return sum((v>>p&1)<<i for i,p in enumerate(pivots))
    if len(BinarySpan(compact(v[0])for v in space.basis.values()).basis)!=len(pivots):raise ValueError('quadratic care projection not injective')
    clauses,variables=geometry_master([compact(v)for v in quad],[0],n,outputs=1,fix_all=True)
    for coeff in pool['root_coefficients']:
        mask=sum((v&1)<<i for i,v in enumerate(coeff[1:]));clauses.append([-(i+1)if mask>>i&1 else i+1 for i in range(n)])
    prototypes={};seen_masks=[];predictions=[];complete=False;outside=0;direct=0
    with Solver(name='g4',bootstrap_with=clauses)as solver:
        timer=Timer(max(1,seconds-25-(time.monotonic()-started)),solver.interrupt);timer.start()
        try:
            for _ in range(maximum_masks):
                answer=solver.solve_limited(expect_interrupt=True)
                if answer is not True:complete=answer is False;break
                assignment={abs(v):int(v>0)for v in solver.get_model()};mask=sum(assignment[i+1]<<i for i in range(n));seen_masks.append(mask)
                solver.add_clause([-(i+1)if mask>>i&1 else i+1 for i in range(n)])
                value=0
                for (i,j),col in zip(combinations(range(n),2),quad):
                    if mask>>i&1 and mask>>j&1:value^=col
                if value:raise ValueError('enumerated refinement mask failed exact care quadratic identity')
                for D in(4,8):
                    proto=canonical_refinement(A,N,minor,mask,D)
                    if proto is None:
                        if D==4:raise ValueError('zero refinement failed its exact modulo4 interpolation consequence')
                        continue
                    q=affine.reduce(bit_column(proto['truth']))[0]
                    if not q:continue
                    new=bool(space.reduce(q)[0]);outside+=int(new);direct+=int(proto['free']is not None)
                    proto.update(mask=mask,divisor=D);prototypes.setdefault(q,[]).append(proto)
                    predictions.append(dict(mask=mask,divisor=D,direct=proto['free']is not None,outside_quadratic_space=new,height_range=[int(proto['height'].min()),int(proto['height'].max())]))
        finally:timer.cancel()
    with np.load(old_bank,allow_pickle=False)as f:packed=f['quotients'];root_forms=f['root_forms'];kinds=f['kinds'];indices=f['root_indices'];stored_target=int.from_bytes(f['target'].tobytes(),'little')
    if stored_target!=affine.reduce(g['carry'])[0]:raise ValueError('old root bank targets a different actual carry')
    old_lookup={int.from_bytes(row.tobytes(),'little'):i for i,row in enumerate(packed)}
    records={};old_columns=[]
    def add_record(q,form,D):
        S=A@np.asarray(form,dtype=np.int64)
        if np.any((S!=0)&(S!=1)&(S!=D)&(S!=D+1)):raise ValueError('labelled canonical cell failed exact range')
        if affine.reduce(bit_column(S//D))[0]!=q:raise ValueError('labelled cell changes its predicted affine coset')
        native=adjacent_root_penalty(form[0],(*form[1:],-D));score=(max(map(abs,native)),sum(v!=0 for v in native),sum(map(abs,native)))
        if q not in records or score<records[q]['local_score']:records[q]=dict(form=tuple(map(int,form)),divisor=D,local_score=score)
    for cell in old['cells']:
        form=(sum(c for c,_ in cell['forms']),*(sum(row[j]for _,row in cell['forms'])for j in range(n)));S=A@np.asarray(form,dtype=np.int64);q=affine.reduce(bit_column(S//2))[0]
        old_columns.append(q);add_record(q,form,2)
    if __import__('functools').reduce(int.__xor__,old_columns,0)!=stored_target:raise ValueError('current teacher no longer implements the stored carry')
    attempts=[];unresolved_labels=set()
    def label(q):
        if q in records:return records[q]
        if q in unresolved_labels:return None
        if q in old_lookup:
            at=old_lookup[q];ids=[int(i)for i in indices[at]if i>=0];form=np.asarray(root_forms[ids],dtype=np.int64).sum(axis=0)
            add_record(q,form,2);return records[q]
        for proto in prototypes.get(q,[])[:4]:
            if proto['free']is not None:add_record(q,proto['free'],proto['divisor']);return records[q]
            if time.monotonic()>=deadline-2:break
            form,report=height_lift(C,N,proto,proto['divisor'],seconds=min(2,deadline-time.monotonic()))
            attempts.append(dict(mask=proto['mask'],divisor=proto['divisor'],**report))
            if form is not None:add_record(q,form,proto['divisor']);return records[q]
        unresolved_labels.add(q);return None
    baseline=set(old_columns);best=set(baseline)
    def score(program):
        values=[records[q]for q in sorted(program)];return physical_program_score(old['parent_base'],[(v['form'][0],v['form'][1:])for v in values],[v['divisor']for v in values])
    baseline_score=score(best);best_score=baseline_score;trace=[];prospective=0
    wanted={}
    for mask in range(1,1<<len(old_columns)):
        q=0
        for i,v in enumerate(old_columns):
            if mask>>i&1:q^=v
        if q and(q not in wanted or mask.bit_count()>wanted[q].bit_count()):wanted[q]=mask
    def consider(subset,added):
        nonlocal best,best_score,prospective
        prospective+=1
        program=set(baseline)
        for i,q in enumerate(old_columns):
            if subset>>i&1:program.symmetric_difference_update((q,))
        for q in added:program.symmetric_difference_update((q,))
        if len(program)>len(best):return
        if any(label(q)is None for q in program):return
        value=score(program)
        if value<best_score:best=program;best_score=value;trace.append(dict(score=value,old_subset=subset,new_cells=len(added)))
    for q in prototypes:
        if q in wanted and wanted[q].bit_count()>=2:consider(wanted[q],[q])
    checks=0;search_complete=True
    for q in prototypes:
        for target,subset in sorted(wanted.items(),key=lambda x:-x[1].bit_count()):
            if time.monotonic()>=deadline:search_complete=False;break
            if subset.bit_count()<3 or len(old_columns)-subset.bit_count()+2>len(best):continue
            other=q^target;checks+=1
            if other!=q and(other in old_lookup or other in prototypes):consider(subset,[q,other])
        if not search_complete:break
    result=dict(format='cryptoqubo.canonical-dyadic-cell-lift-search.v1',status='finite_canonical_lift_scan_no_carry_improvement',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),known_carry_sha256=hashlib.sha256(old_carry.read_bytes()).hexdigest(),
        canonical_prediction_identity='r=parity(mask),R=A*inverse*r_minor,z=(R-r)/D;all feasible outputs have coset zmod2',
        masks=seen_masks,enumerated_masks=len(seen_masks),solver_reported_zero_fiber_exhaustion_NOT_independent=complete,
        predictions=predictions,distinct_predicted_function_cosets=len(prototypes),outside_quadratic_predictions=outside,direct_constructible_predictions=direct,
        targeted_height_attempts=attempts,prospective_program_matches=prospective,mixed_complement_checks=checks,generated_program_search_complete=search_complete,
        baseline_score=baseline_score,best_score=best_score,trace=trace,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if best_score<baseline_score:
        values=[records[q]for q in sorted(best)];k=len(values);qpoly=[0]*((n+k)*(n+k+1)//2+1);parity=np.zeros(len(A),dtype=np.int64);terms=[]
        for j,record in enumerate(values):
            form=record['form'];D=record['divisor'];S=A@np.asarray(form,dtype=np.int64);parity^=S//D
            row=[*form[1:],*([0]*k)];row[n+j]=-D;term=adjacent_root_penalty(form[0],row);qpoly=[a+b for a,b in zip(qpoly,term)]
            terms.append(dict(constant=form[0],input_coefficients=list(form[1:]),divisor=D))
        residual=parity^np.asarray(data['carry_bits'],dtype=np.int64);phase=N@residual[minor]%2
        if not np.array_equal(A@phase%2,residual):raise ValueError('complete mixed dyadic carry program failed arithmetic phase')
        result.update(status='verified_mixed_divisor_carry_REQUIRES_native_compilation',parent_base=data['parent_base'],outputs=k,
            reference_sha256=old['reference_sha256'],parent_carry_sha256=old['parent_carry_sha256'],parent_proof_sha256=old['parent_proof_sha256'],
            integer_divisor_terms=terms,cell_record=dict(input_axes=list(range(n)),outputs=k,affine_phase=list(map(int,phase)),integer_cell=dict(coefficients=qpoly),
                nonnegative_integer_divisor_sum=terms,balance_top_phase=True,parity_by_live_pattern=[(w,int(parity[i]))for i,w in enumerate(words)]))
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print({k:result.get(k)for k in('status','enumerated_masks','distinct_predicted_function_cosets','best_score','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','roots','old-carry','old-bank','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=75);p.add_argument('--maximum-masks',type=int,default=256)
    a=p.parse_args();run(a.source,a.problem,a.roots,a.old_carry,a.old_bank,a.output,seconds=a.seconds,maximum_masks=a.maximum_masks)
