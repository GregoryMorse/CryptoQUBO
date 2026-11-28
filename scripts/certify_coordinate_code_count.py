"""Try an exact counting certificate for a finite carry-coordinate bank.

Every odd-target linear character must be hit by a selected coordinate.
Nonnegative rational weights on such characters,with total load<=1 per
coordinate,give an exact lower bound on the selected coordinate count.
The LP only proposes weights;all inequalities are replayed as integers.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time,math
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.sparse_coordinate_code import compact_coordinates,sparse_checks
from scripts.solve_conditioned_coordinate_code import members
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output):
    import gurobipy as gp
    from scipy.sparse import coo_matrix
    started=time.monotonic();data=json.loads(source.read_text());columns=[e['quotient']for e in data['coordinate_bank']];target=data['target_affine_quotient']
    basis,compact,t=compact_coordinates(columns,target);rows,rhs,proof=sparse_checks(compact,t,len(basis))
    original=[(mask,(i,))for i,(mask,r)in enumerate(zip(rows,rhs))if r];candidates={mask:parts for mask,parts in original}
    for i,a in enumerate(rows):
        for j in range(i):
            if rhs[i]^rhs[j]:candidates.setdefault(a^rows[j],(i,j))
    ranked=sorted(candidates.items(),key=lambda p:p[0].bit_count());chosen=dict(ranked[:1000])
    chosen.update(dict(original));checks=list(chosen.items());rr=[];cc=[]
    for i,(mask,_)in enumerate(checks):
        for j in members(mask):rr.append(j);cc.append(i)
    A=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(columns),len(checks))).tocsr()
    result=dict(format='cryptoqubo.exact-coordinate-bank-count-bound.v1',status='no_exact_count_certificate_yet',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),coordinate_functions=len(columns),candidate_odd_characters=len(checks),
        physical_affine_phase_already_quotiented=True,general_QUBO_lower_bound_NOT_claimed=True,check_sparsification=proof)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('exact_odd_character_packing',env=env)as m:
            m.Params.OutputFlag=0;m.Params.Threads=1;m.Params.TimeLimit=25;m.Params.SoftMemLimit=1
            v=m.addMVar(len(checks),lb=0);m.addMConstr(A,v,gp.GRB.LESS_EQUAL,np.ones(len(columns)));m.setObjective(v.sum(),gp.GRB.MAXIMIZE);m.optimize()
            result['solver_status']=int(m.Status)
            if m.SolCount:
                weights=v.X;result['numeric_packing_bound_NOT_certificate']=float(sum(weights))
                for D in[*range(1,129),256,512,1024,4096,16384,65536]:
                    nums=[max(0,int(round(float(w)*D)))for w in weights]
                    if sum(nums)<=7*D:continue
                    capacity=[0]*len(columns)
                    for a,(mask,_)in zip(nums,checks):
                        if a:
                            for j in members(mask):capacity[j]+=a
                    if max(capacity)>D:continue
                    active=[dict(character_rows=parts,numerator=a)for a,(_,parts)in zip(nums,checks)if a]
                    # Rebuild each stated character from the exact equivalent
                    # equations,then recheck every single capacity and RHS.
                    replay=[0]*len(columns)
                    for entry in active:
                        mask=0;r=0
                        for i in entry['character_rows']:mask^=rows[i];r^=rhs[i]
                        if r!=1:raise ValueError('count certificate used an even-target character')
                        for j in members(mask):replay[j]+=entry['numerator']
                    if replay!=capacity or max(replay)>D:raise ValueError('integer capacity certificate failed replay')
                    known=data['known_bank_indices'];upper=0
                    for j in known:upper^=columns[j]
                    if upper!=target:raise ValueError('known eight-coordinate witness changed')
                    result.update(status='exact_coefficient_free_count_bound_verified_for_this_finite_bank',
                        denominator=D,weighted_odd_characters=active,total_numerator=sum(nums),
                        exact_lower_bound=(sum(nums)+D-1)//D,known_constructive_upper_bound=len(known),
                        every_coordinate_capacity_at_most_denominator=True,integer_arithmetic_verified=True)
                    break
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','numeric_packing_bound_NOT_certificate','exact_lower_bound','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source,a.output)
