"""LP-first divisor alternatives for an EXACT current carry-output teacher.

For each known y,ask for integer-affine S in[D*y,D*y+1]. Then
(S-D*y)*(S-D*y-1)/2 is globally nonnegative and preserves that exact output.
Continuous margin screening precedes each34binary minor-value integer check.
Generated finite alternatives are scored jointly with full COPY/offset costs.
No native publication or coefficient optimality is inferred from LP statuses.
"""
from itertools import product
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_cross_chart_affine_cells import physical_program_score
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(problem,carry,output,*,seconds=45):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds;old=json.loads(carry.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];C=f['C'];N=f['inverse'];minor=f['minor_rows']
    base=old['parent_base'];g=promoted_geometry(base);n=A.shape[1]-1
    if not np.array_equal(A,np.asarray([[1,*(w>>j&1 for j in range(n))]for w in g['words']],dtype=np.int64)):raise ValueError('exact actual parent care mismatch')
    forms=[];targets=[]
    for cell in old['cells']:
        c=sum(a for a,_ in cell['forms']);row=tuple(sum(v[j]for _,v in cell['forms'])for j in range(n));S=A@np.asarray((c,*row),dtype=np.int64)
        if np.any(S<0)or np.any(S>3):raise ValueError('current exact teacher is not a0..3count')
        forms.append((int(c),row));targets.append(S//2)
    k=len(forms);baseline=physical_program_score(base,forms);alternatives=[[(f,2)]for f in forms];reports=[]
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for index,y in enumerate(targets):
            if time.monotonic()>=deadline-2:break
            entry=dict(output=index,integer_attempts=[])
            with gp.Model('continuous_divisor_margin',env=env)as model:
                model.Params.Threads=1;model.Params.TimeLimit=min(2,deadline-time.monotonic());model.Params.SoftMemLimit=1.
                b=model.addMVar(n+1,lb=-gp.GRB.INFINITY);D=model.addMVar(1,lb=2,ub=4)
                counted=y.astype(float)[:,None]@D
                model.addConstr(C.astype(float)@b-counted>=0);model.addConstr(C.astype(float)@b-counted<=1);model.setObjective(D[0],gp.GRB.MAXIMIZE);model.optimize()
                entry['LP_status']=int(model.Status);entry['max_continuous_divisor']=float(D.X[0])if model.SolCount else None
            for divisor in(3,4):
                if entry['max_continuous_divisor']is None or entry['max_continuous_divisor']<divisor-1e-7:continue
                if time.monotonic()>=deadline-1:break
                with gp.Model('integer_divisor_label',env=env)as model:
                    model.Params.Threads=1;model.Params.TimeLimit=min(3,deadline-time.monotonic());model.Params.SoftMemLimit=1.;model.Params.SolutionLimit=1
                    r=model.addMVar(n+1,vtype=gp.GRB.BINARY);offset=divisor*y[minor];S0=C@offset
                    model.addConstr(C.astype(float)@r>=divisor*y-S0);model.addConstr(C.astype(float)@r<=divisor*y+1-S0)
                    coeff=N.astype(float)@r+N@offset;model.addConstr(coeff[0]>=-3);model.addConstr(coeff[0]<=4);model.addConstr(coeff[1:]>=-4);model.addConstr(coeff[1:]<=4)
                    model.setObjective(0);model.optimize();attempt=dict(divisor=divisor,status=int(model.Status),solutions=int(model.SolCount))
                    if model.SolCount:
                        values=offset+np.rint(r.X).astype(np.int64);literal=N@values;S=A@literal
                        if np.any((S!=divisor*y)&(S!=divisor*y+1)):raise ValueError('divisor alternative failed whole exact teacher')
                        form=(int(literal[0]),tuple(map(int,literal[1:])));alternatives[index].append((form,divisor));attempt['integer_affine_form']=list(map(int,literal))
                    entry['integer_attempts'].append(attempt)
            reports.append(entry)
    best=baseline;winner=None;evaluations=0
    for choice in product(*[range(len(v))for v in alternatives]):
        ff=[alternatives[i][j][0]for i,j in enumerate(choice)];dd=[alternatives[i][j][1]for i,j in enumerate(choice)];score=physical_program_score(base,ff,dd);evaluations+=1
        if score<best:best=score;winner=(ff,dd)
    result=dict(format='cryptoqubo.teacher-preserving-divisor-cell-probe.v1',status='no_score_gain_in_generated_divisor_alternatives',
        source_problem_sha256=hashlib.sha256(problem.read_bytes()).hexdigest(),source_carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        outputs=k,baseline_score=baseline,best_score=best,reports=reports,generated_choice_combinations_checked=evaluations,
        scope='These fixed teacher functions and generated divisor3/4forms with input coefficients bounded4and constant-3..4. LP failure is not an independent infeasibility proof.',
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    if winner is not None:result.update(status='strict_teacher_divisor_score_gain_REQUIRES_native_compilation',integer_affine_forms=[(c,*row)for c,row in winner[0]],divisors=winner[1])
    atomic_json(output,result);print(dict(status=result['status'],baseline=baseline,best=best,seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('problem','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);a=p.parse_args();run(a.problem,a.carry,a.output,seconds=a.seconds)
