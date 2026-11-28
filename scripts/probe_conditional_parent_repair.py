"""Find exact negative witnesses for small parent multipliers,not optimism.

Gurobi only proposes Boolean words. Every reported negative energy and
required-multiplier lower bound is replayed with Python integer arithmetic.
Failure to find a witness never certifies a nonnegative Hamiltonian.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,math,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as prepare,composed_base_identity
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_qubo import qubo_energy


def run(reference,parent_carry,parent_proof,source,conditional,output):
    import gurobipy as gp
    started=time.monotonic();fresh=prepare(reference,parent_carry,parent_proof,output.with_suffix('.parent-preflight.json'))
    base=fresh['source_base'];data=json.loads(source.read_text());saved=json.loads(conditional.read_text());q=saved['integer_cell']['coefficients'];index=saved['case_index']
    if(saved['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or composed_base_identity(data['parent_case'])!=composed_base_identity(base)):
        raise ValueError('actual verified parent and conditional source binding required')
    oracle=CareOutputOracle(data,index);E=oracle.energies(q,integer=True)
    if(E-oracle.rhs<0).any():raise ValueError('conditional cell failed full exact parent-care audit')
    n=oracle.width;P=restrict_coefficients(base['seed'],tuple((i,0,1)for i in range(base['width'])),n);known=[];results=[]
    def energy(word,coefficients):return qubo_energy(coefficients,tuple(word>>i&1 for i in range(n)))
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for multiplier in(1,2,4,8):
            total=tuple(multiplier*a+b for a,b in zip(P,q));witness=next((w for w in known if energy(w,total)<0),None);numeric=None
            if witness is None:
                with gp.Model('find_negative_combined_parent_cell',env=env)as model:
                    model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.TimeLimit=5;model.Params.SoftMemLimit=1
                    model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.NonConvex=2;model.Params.Seed=874;model.Params.Cutoff=-.5
                    x=model.addVars(n,vtype=gp.GRB.BINARY);obj=total[-1]+gp.quicksum(total[i]*x[i]for i in range(n))
                    obj+=gp.quicksum(a*x[i]*x[j]for(i,j),a in zip(combinations(range(n),2),total[n:-1])if a)
                    model.setObjective(obj,gp.GRB.MINIMIZE);found=[]
                    def callback(engine,where):
                        if where==gp.GRB.Callback.MIPSOL:
                            point=engine.cbGetSolution(x);word=sum(int(point[i]>.5)<<i for i in range(n))
                            if energy(word,total)<0:found.append(word);engine.terminate()
                    model.optimize(callback)
                    if found:witness=found[0]
                    numeric=dict(status=int(model.Status),runtime=float(model.Runtime),external_nonnegativity_certificate=False)
            if witness is not None:
                parent=energy(witness,P);cell=energy(witness,q);combined=multiplier*parent+cell
                if parent<=0 or combined>=0:raise ValueError('negative repair witness failed exact integer replay')
                known.append(witness);results.append(dict(multiplier=multiplier,status='exact_negative_combined_energy_witness',word=witness,
                    parent_energy=parent,cell_energy=cell,combined_energy=combined,
                    required_multiplier_for_global_nonnegativity_at_least=(-cell+parent-1)//parent,
                    required_multiplier_for_strict_off_parent_gap_at_least=(-cell)//parent+1,numeric=numeric))
            else:results.append(dict(multiplier=multiplier,status='no_negative_witness_found_NOT_positive_certificate',numeric=numeric))
    report=dict(format='cryptoqubo.conditional-parent-repair-negative-witnesses.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        conditional_sha256=hashlib.sha256(conditional.read_bytes()).hexdigest(),case_index=index,status='finite_exact_negative_witness_probe_complete',
        probes=results,conditional_cell_still_NOT_a_leaf=True,global_positive_certificate_NOT_claimed=True,public_catalog_mutated=False,
        uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','parent-carry','parent-proof','source','conditional','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.parent_carry,a.parent_proof,a.source,a.conditional,a.output)
