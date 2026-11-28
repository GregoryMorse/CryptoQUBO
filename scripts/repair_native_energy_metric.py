"""Local integer-coordinate repair with exact finite/neighborhood separation.

A small global Boolean-product MILP is a counterexample oracle only. Its
timeout or numeric infeasibility is not a positivity proof; a surviving
point still requires the exact global certificate and native compilation.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.synthesize_native_zero_basis import nearby_words,near_energies,hamming_counterexample
from scripts.profile_conditional_parent_ratio import evaluate
from compiler.diverse_neighborhood_cuts import choose as diverse_cuts


def global_counterexample(env,parent,q,n,seconds=4):
    import gurobipy as gp
    with gp.Model('native_global_counterexample_only',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
        model.Params.TimeLimit=seconds;model.Params.MIPFocus=1;model.Params.SolutionLimit=1
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        x=model.addVars(n,vtype=gp.GRB.BINARY)
        products={}
        for index,(i,j)in enumerate(combinations(range(n),2)):
            if not parent[n+index]and not q[n+index]:continue
            y=model.addVar(lb=0,ub=1);products[i,j]=y
            model.addConstr(y<=x[i]);model.addConstr(y<=x[j]);model.addConstr(y>=x[i]+x[j]-1)
        def expression(coefficients):
            return(coefficients[-1]+gp.quicksum(coefficients[i]*x[i]for i in range(n))+
                   gp.quicksum(v*products[i,j]for(i,j),v in zip(combinations(range(n),2),coefficients[n:-1])if v))
        model.addConstr(expression(parent)>=1);model.addConstr(expression(q)<=0);model.setObjective(0)
        model.optimize();result=dict(solver_status=int(model.Status),nodes=float(model.NodeCount),seconds=float(model.Runtime),
                                    global_positivity_NOT_proved=True)
        if model.SolCount:
            word=sum(int(x[i].X>.5)<<i for i in range(n));P=evaluate(tuple(parent),word,n);Q=evaluate(tuple(q),word,n)
            if P<1 or Q>0:raise ValueError('global MILP witness failed exact native scalar replay')
            result.update(word=word,parent_energy=P,candidate_energy=Q)
        return result


def run(source,parent_path,output,radius=1,seconds=100,cap=128,resume=None,maximum_iterations=48,diverse=True):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if output.exists()or radius not in(1,2)or not 20<=seconds<=150 or not 1<=maximum_iterations<=512:raise ValueError('fresh finite local repair required')
    saved=json.loads(source.read_text());parent_record=json.loads(parent_path.read_text())
    n=saved['core_variables'];B=np.asarray(saved['native_basis'],dtype=np.int64);base=np.asarray(saved['best_sampled_candidate'],dtype=np.int64)
    zeros=saved['complete_good_zero_words'];wrong=saved['complete_conditional_wrong_words'];known=set(saved['invalid_words']);P=parent_record['parent_coefficients']
    resumed=None
    if resume:
        resumed=json.loads(resume.read_text())
        if(resumed['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
           or resumed['base_coefficients']!=base.tolist()or resumed['radius']!=radius
           or not known<=set(resumed['invalid_words'])):raise ValueError('resume changed local chart/box or lost retained cuts')
        known.update(resumed['invalid_words'])
    if n!=40 or B.shape!=(475,821)or len(P)!=821 or any(type(v)is not int for v in P):raise ValueError('reviewed native40 frontier only')
    _,Z=features(zeros,n)
    if np.any(Z.astype(np.int64)@B.T)or np.any(Z.astype(np.int64)@base):raise ValueError('repair basis/base changes the required zero graph')
    if any(evaluate(tuple(P),w,n)for w in(*zeros,*wrong)):raise ValueError('parent polynomial does not vanish on conditional care')
    if any(evaluate(tuple(P),w,n)<0 for w in known):raise ValueError('parent polynomial negative at saved word')
    W,invalid=nearby_words(zeros,n);zero_set=set(zeros)
    report=dict(format='cryptoqubo.native-energy-metric-local-repair.v1',status='native_local_repair_unresolved_NOT_infeasibility',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),parent_sha256=hashlib.sha256(parent_path.read_bytes()).hexdigest(),
        kernel_sha256=saved['kernel_sha256'],source_query=saved['source_query'],core_variables=n,
        complete_good_zero_words=zeros,complete_conditional_wrong_words=wrong,
        inherited_invalid_words=sorted(known),invalid_words=sorted(known),base_coefficients=base.tolist(),radius=radius,cap=cap,
        trace=[],candidates=[],maximum_iterations=maximum_iterations,diverse_neighborhood_cuts=diverse,
        full_global_positivity_NOT_proved=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if resume:report.update(resumed_from_sha256=hashlib.sha256(resume.read_bytes()).hexdigest(),previous_candidate_count=len(resumed['candidates']))
    def save():report.update(seconds=time.monotonic()-started,invalid_words=sorted(known));atomic_json(output,report)
    save()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('native_energy_metric_local_integer_repair',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.8
            model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            z=model.addMVar(len(B),vtype=gp.GRB.INTEGER,lb=-radius,ub=radius)
            model.addConstr(B.T.astype(float)@z<=cap-base);model.addConstr(B.T.astype(float)@z>=-cap-base)
            distance=model.addMVar(len(B),lb=0,ub=radius);model.addConstr(distance>=z);model.addConstr(distance>=-z)
            model.setObjective(distance.sum());z.Start=np.zeros(len(B))
            active=set();row_signatures=set()
            def add(words):
                words=sorted(set(map(int,words))-active)
                if not words:return
                _,F=features(words,n);F=F.astype(np.int64);images=F@B.T;rhs=1-F@base
                rows=[];bounds=[]
                for word,row,bound in zip(words,images,rhs):
                    active.add(word);known.add(word);signature=tuple(map(int,row))
                    # Equal basis energies imply equal base energy because
                    # base is in this same basis lattice;retain the RHS too.
                    key=(signature,int(bound))
                    if key in row_signatures:continue
                    row_signatures.add(key);rows.append(row);bounds.append(int(bound))
                if rows:model.addMConstr(np.asarray(rows,dtype=float),z,gp.GRB.GREATER_EQUAL,np.asarray(bounds,dtype=float))
            add(known);save()
            for iteration in range(maximum_iterations):
                remaining=deadline-time.monotonic()
                if remaining<5:break
                model.Params.TimeLimit=min(15,max(.1,remaining-4));model.optimize()
                row=dict(iteration=iteration,solver_status=int(model.Status),solutions=int(model.SolCount),
                         active_words=len(active),distinct_integer_rows=len(row_signatures),nodes=float(model.NodeCount));report['trace'].append(row);save()
                if not model.SolCount:
                    if model.Status==gp.GRB.INFEASIBLE:report['status']='solver_local_coordinate_box_infeasible_NOT_global';break
                    continue
                coordinates=np.rint(z.X).astype(np.int64);q=base+coordinates@B
                candidate=tuple(map(int,q));record=dict(coefficients=list(candidate),delta_coordinates=coordinates.tolist(),maxQ=int(np.max(np.abs(q))))
                report['candidates'].append(record)
                if np.any(Z.astype(np.int64)@q)or np.max(np.abs(q))>cap:raise ValueError('repair left exact zero/cap envelope')
                words=sorted(known);_,F=features(words,n);E=F.astype(np.int64)@q
                if np.any(E<1):raise ValueError('repair violates an exactly retained native row')
                record['all_retained_words_passed']=True;save()
                near=near_energies(candidate,n,zeros);bad=np.flatnonzero(invalid&(near<1))
                if len(bad):
                    selection=(diverse_cuts(W,near,invalid,maximum=512,phase=iteration*117)if diverse else
                               [dict(word=int(W.flat[int(i)]),energy=int(near.flat[int(i)]))for i in bad[:128]])
                    chosen=[v['word']for v in selection]
                    record['radius_two_witnesses']=[dict(v,energy=evaluate(candidate,v['word'],n))for v in selection]
                    if any(v['word']in zero_set or v['energy']>0 for v in record['radius_two_witnesses']):raise ValueError('radius2 witness invalid')
                    add(chosen);save();continue
                word,complete,checks=hamming_counterexample(candidate,n,zeros,3,min(5,max(.01,deadline-time.monotonic()-1)))
                record.update(radius_three_complete=complete,radius_three_checks=checks)
                if word is not None:
                    record['radius_three_witness']=dict(word=word,energy=evaluate(candidate,word,n));add([word]);save();continue
                remaining=deadline-time.monotonic()
                if remaining<1:save();break
                counter=global_counterexample(env,P,candidate,n,min(4,remaining));record['global_MILP_query']=counter
                if counter.get('word')is not None:add([counter['word']]);save();continue
                report.update(status='finite_native_metric_point_REQUIRES_exact_global_gap_proof',coefficients=list(candidate),maxQ=int(np.max(np.abs(q))))
                save();break
    save();print(radius,report['status'],report.get('maxQ'),len(report['candidates']),report['seconds'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in('source','parent','output'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--radius',type=int,default=1);parser.add_argument('--seconds',type=float,default=100)
    parser.add_argument('--cap',type=int,default=128);parser.add_argument('--resume',type=Path)
    parser.add_argument('--iterations',type=int,default=48);parser.add_argument('--flat-prefix-cuts',action='store_true')
    a=parser.parse_args();run(a.source,a.parent,a.output,a.radius,a.seconds,a.cap,a.resume,a.iterations,not a.flat_prefix_cuts)
