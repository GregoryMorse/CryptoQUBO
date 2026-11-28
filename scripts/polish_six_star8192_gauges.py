"""Optimize8**6exact input-literal gauges of the new8192tile.

Six8-way choices;physical QUBO coefficients are fixed integer affine sums.
Lex objectives:maxQ,NNZ,L1. This is NOT a free coefficient search or global
optimality claim. Majority literal changes add affine GF2 terms,so the
decoder's top-bit phase can absorb them without changing the physical count.
Every chosen candidate is rebuilt by the exact conditional compiler.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record,direct_literal_gate_polynomial
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json,score
from sat_qubo.shared_inverse_leaf import restrict_coefficients,metrics


def run(source,output,*,seconds=40):
    import gurobipy as gp
    start=time.monotonic();d=json.loads(source.read_text());record=d['cell']
    initial=compile_record(record,exact_local_minimum=True);leaf=initial['disjoint_leaf'];shared=initial['shared_leaf']
    if leaf['modulus']!=8192 or leaf['existing_variables']!=44 or len(record['nonnegative_gate_sum'])!=6:
        raise ValueError('explicit finite44-port/six-majority source required')
    base=audited_active_core(record['source']);g=promoted_geometry(base);inputs=len(record['input_axes']);width=inputs+6
    if record['input_axes']!=list(range(inputs)) and tuple(record['input_axes'])!=tuple(range(inputs)):
        raise ValueError('all literal current-parent input axes required')
    ln=[i for i,w in enumerate(shared['left_weights']) if w];rn=[i for i,w in enumerate(shared['right_weights']) if w]
    ls={i:j+1 for j,i in enumerate(ln)};rs={i:len(ln)+2+j for j,i in enumerate(rn)}
    home=[ls.get(i,rs.get(i)) for i in range(shared['variables'])]
    local=[];physical=[];columns=[];mask=(1<<len(g['words']))-1
    for j,gate in enumerate(record['nonnegative_gate_sum']):
        if gate['kind']!='majority':raise ValueError('six majority cells required')
        options=[];embedded=[];values=[]
        for phase in range(8):
            p=tuple(phase>>t&1 for t in range(3));ports=gate['inputs']
            q=direct_literal_gate_polynomial('majority',ports,p,inputs+j,width);options.append(q)
            embedded.append(restrict_coefficients(q,tuple((home[i],0,1) for i in range(width)),44))
            a,b,c=[g['columns'][i]^(mask if v else 0) for i,v in zip(ports,p)]
            values.append((a&b)|(a&c)|(b&c))
        local.append(options);physical.append(embedded);columns.append(values)
    opt=np.asarray(physical,dtype=np.int64);baseline=np.asarray(leaf['coefficients'],dtype=np.int64)-opt[:,0,:].sum(axis=0)
    active=np.flatnonzero((baseline!=0)|np.any(opt!=0,axis=(0,1)))
    bound=np.abs(baseline[active])+np.max(np.abs(opt[:,:,active]),axis=1).sum(axis=0)
    report=dict(format='cryptoqubo.finite8192-majority-gauge-polish.v1',source=source.as_posix(),
        status='running',before=score(leaf['coefficients']),gauge_choices=8**6,
        physical_variables=44,auxiliaries=0,public_catalog_mutated=False,
        global_coefficient_optimality_NOT_claimed=True,uniform_linear_compiler_proved=False)
    atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('six_majority_input_gauges_only',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.MIPGap=0
            model.Params.TimeLimit=max(.01,seconds-(time.monotonic()-start))
            choice=model.addMVar((6,8),vtype=gp.GRB.BINARY);model.addConstr(choice.sum(axis=1)==1)
            Q=baseline[active].astype(float)+opt[:,:,active].reshape(48,len(active)).T.astype(float)@choice.reshape(48)
            maximum=model.addVar(lb=0,ub=int(max(bound)),vtype=gp.GRB.INTEGER)
            model.addConstr(Q<=maximum);model.addConstr(Q>=-maximum)
            nz=model.addMVar(len(active),vtype=gp.GRB.BINARY);absolute=model.addMVar(len(active),lb=0,ub=bound.astype(float))
            model.addConstr(Q<=bound*nz);model.addConstr(Q>=-bound*nz)
            model.addConstr(absolute>=Q);model.addConstr(absolute>=-Q)
            model.ModelSense=gp.GRB.MINIMIZE
            model.setObjectiveN(maximum,0,priority=3,abstol=0,reltol=0)
            model.setObjectiveN(nz.sum(),1,priority=2,abstol=0,reltol=0)
            model.setObjectiveN(absolute.sum(),2,priority=1,abstol=0,reltol=0)
            start_choice=np.zeros((6,8));start_choice[:,0]=1;choice.Start=start_choice
            maximum.Start=max(map(abs,leaf['coefficients']));model.optimize()
            report.update(numeric_status=int(model.Status),solutions=int(model.SolCount),
                finite_gauge_lex_optimality_reported=(model.Status==gp.GRB.OPTIMAL))
            if model.SolCount:
                selected=tuple(map(int,np.argmax(choice.X,axis=1)));qsum=np.sum([local[j][v] for j,v in enumerate(selected)],axis=0)
                parity=0;gates=[]
                for j,v in enumerate(selected):
                    parity^=columns[j][v]
                    gates.append(dict(kind='majority',inputs=record['nonnegative_gate_sum'][j]['inputs'],phases=tuple(v>>t&1 for t in range(3))))
                candidate=dict(source=record['source'],input_axes=record['input_axes'],outputs=6,
                    integer_cell=dict(coefficients=tuple(map(int,qsum))),nonnegative_gate_sum=gates,
                    parity_by_live_pattern=tuple((w,int(parity>>i&1)) for i,w in enumerate(g['words'])))
                built=compile_record(candidate,exact_local_minimum=True)
                expected=baseline+np.sum([opt[j,v] for j,v in enumerate(selected)],axis=0)
                if tuple(map(int,expected))!=tuple(built['disjoint_leaf']['coefficients']):raise ValueError('gauge objective differs from actual emitted physical QUBO')
                after=score(built['disjoint_leaf']['coefficients'])
                if after>tuple(report['before']):raise ValueError('warm-start gauge polish worsened its source')
                f=built['disjoint_leaf'];l=f['left_basis'];r=f['right_basis']
                bqm=dict(variables=44,coefficients=f['coefficients'],left_weights=(*l,*([0]*len(r))),right_weights=(*([0]*len(l)),*r))
                report.update(status='verified_gauge_polish',selected_input_phase_words=selected,after=after,
                    cell=candidate,compiled=built,disjoint_metrics=metrics(bqm))
    report['seconds']=time.monotonic()-start;atomic_json(output,report)
    print({k:report.get(k) for k in ('status','before','after','finite_gauge_lex_optimality_reported','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=40)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds)
