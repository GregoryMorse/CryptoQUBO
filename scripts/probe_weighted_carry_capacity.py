"""Find exact nonnegative capacity certificates for a stored parity code.

For code columns B,positive costs w,and target t,any parity code satisfies
B*x=t+2z with z>=0. Thus any lambda>=0 with B.T*lambda<=w proves
w*x>=lambda*t. Recover rational lambda and check every column with Python
integers. This lower bound concerns only the supplied technology bank.
"""
from pathlib import Path
from fractions import Fraction
from math import lcm
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def check_capacity(q,costs,target,rows,weights,denominator):
    if denominator<=0 or len(rows)!=len(weights)or any(type(v)is not int or v<0 for v in weights):raise ValueError('nonnegative literal rational capacity required')
    maximum=None
    for column,cost in zip(q,costs):
        value=sum(weight*((int(column[bit//64])>>(bit%64))&1)for bit,weight in zip(rows,weights))-denominator*int(cost)
        maximum=value if maximum is None else max(maximum,value)
        if value>0:raise ValueError('capacity exceeds a technology cell output cost')
    bound=sum(weight*((int(target[bit//64])>>(bit%64))&1)for bit,weight in zip(rows,weights))
    return dict(checked_columns=len(q),maximum_column_slack=maximum,lower_bound_numerator=bound,lower_bound_denominator=denominator)


def conservative_capacity(q,costs,target,rows,values):
    best=None
    for D in(10000,1000000,100000000):
        for shrink in(0,1e-9,1e-7,1e-5):
            weights=[max(0,int(np.floor(float(v)*(1-shrink)*D)))for v in values]
            try:audit=check_capacity(q,costs,target,rows,weights,D)
            except ValueError:continue
            bound=Fraction(audit['lower_bound_numerator'],D)
            if best is None or bound>best[0]:best=(bound,weights,D,audit)
    return best


def run(cost_bank,seed_report,output,*,parent_bank=None):
    import gurobipy as gp
    started=time.monotonic();saved=json.loads(seed_report.read_text());digest=hashlib.sha256(cost_bank.read_bytes()).hexdigest()
    with np.load(cost_bank,allow_pickle=False)as f:q=f['quotients'];costs=f['costs'];meta=json.loads(str(f['metadata']))
    transfer=False
    if saved['technology_bank_sha256']!=digest:
        if parent_bank is None or saved['technology_bank_sha256']!=hashlib.sha256(parent_bank.read_bytes()).hexdigest():raise ValueError('bound known weighted seed required')
        with np.load(parent_bank,allow_pickle=False)as f:old_q=f['quotients'];old_cost=f['costs']
        if not np.array_equal(q[:len(old_q)],old_q)or not np.array_equal(costs[:len(old_cost)],old_cost):raise ValueError('seed prefix changed under technology enrichment')
        transfer=True
    indices=saved['known_seed_indices'];target=np.bitwise_xor.reduce(q[indices],axis=0)
    rows=[bit for bit in range(224)if int(target[bit//64])>>(bit%64)&1]
    active=np.flatnonzero(costs>0);B=np.asarray([[int(col[bit//64])>>(bit%64)&1 for bit in rows]for col in q[active]],dtype=float)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('nonnegative_carry_capacity_dual',env=env)as model:
            model.Params.Threads=1;model.Params.TimeLimit=20;model.Params.SoftMemLimit=1.
            values=model.addMVar(len(rows),lb=0);model.addConstr(B@values<=costs[active].astype(float));model.setObjective(values.sum(),gp.GRB.MAXIMIZE);model.optimize()
            result=dict(format='cryptoqubo.weighted-carry-capacity.v1',status='capacity_search_unresolved_NOT_a_bound',
                technology_bank_sha256=digest,seed_report_sha256=hashlib.sha256(seed_report.read_bytes()).hexdigest(),
                source_metadata=meta,solver_status=int(model.Status),target_positive_rows=len(rows),
                known_seed_indices=list(map(int,indices)),seed_transferred_from_unchanged_prefix=transfer,
                public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
            if model.SolCount:
                result['numerical_capacity_bound']=float(model.ObjVal);floats=values.X
                for limit in(1,2,4,16,64,1024,1000000):
                    parts=[Fraction(float(v)).limit_denominator(limit)for v in floats];D=lcm(*(v.denominator for v in parts))
                    if D>1<<40:continue
                    numerators=[int(v*D)for v in parts]
                    try:audit=check_capacity(q,costs,target,rows,numerators,D)
                    except ValueError:continue
                    if sum(numerators)/D<model.ObjVal-1e-7:continue
                    nonzero=[j for j,v in enumerate(numerators)if v]
                    result.update(status='exact_nonnegative_capacity_certificate_verified_FOR_THIS_BANK',
                        capacity_rows=[rows[j]for j in nonzero],capacity_weights=[numerators[j]for j in nonzero],
                        capacity_denominator=D,exact_audit=audit,
                        source_known_cost=int(costs[indices].sum()),finite_bank_optimum_attained_by_known_seed=(audit['lower_bound_numerator']==D*int(costs[indices].sum())))
                    break
                if result['status']!='exact_nonnegative_capacity_certificate_verified_FOR_THIS_BANK':
                    safe=conservative_capacity(q,costs,target,rows,floats)
                    if safe is not None:
                        bound,numerators,D,audit=safe;nonzero=[j for j,v in enumerate(numerators)if v]
                        result.update(status='exact_nonnegative_capacity_certificate_verified_FOR_THIS_BANK',
                            capacity_rows=[rows[j]for j in nonzero],capacity_weights=[numerators[j]for j in nonzero],
                            capacity_denominator=D,exact_audit=audit,conservative_rounding_NOT_exact_LP_optimum=True,
                            source_known_cost=int(costs[indices].sum()),finite_bank_optimum_attained_by_known_seed=(bound==int(costs[indices].sum())))
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print({k:result.get(k)for k in('status','numerical_capacity_bound','capacity_rows','capacity_weights','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('cost-bank','seed-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--parent-bank',type=Path)
    a=p.parse_args();run(a.cost_bank,a.seed_report,a.output,parent_bank=a.parent_bank)
