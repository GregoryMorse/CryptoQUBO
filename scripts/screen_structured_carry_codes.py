"""Fast fixed-code LP screens before a joint small-window representative search."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_actual_carry_gate_union import run as prepare_union
from scripts.synthesize_promoted_carry_relation_cell import audit_cell,verify_parity_family
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json


def seed_functions(phase):
    """Only true output symmetries are removed;nonzero phases forbid swap pruning."""
    order=[170,204,240,232,136,160,192,150,0,*range(256)];seen=set();result=[]
    for h in order:
        h=min(h,h^255)
        if not phase:h=min(h,h^150,(h^150)^255)
        if h not in seen:seen.add(h);result.append(h)
    return result


def nonlinear_phase_basis(inputs,care,kernel):
    basic=(care,*(sum(1<<p for p in range(1<<inputs)if care>>p&1 and p>>j&1)for j in range(inputs)))
    span=BinarySpan(basic);extras=[];physical=BinarySpan(tuple(k&care for k in kernel))
    for column in kernel:
        remainder=span.reduce(column&care)[0]
        if not remainder:continue
        if physical.reduce(remainder)[0]:raise ValueError('local literal phase unexpectedly outside physical phase family')
        extras.append(remainder);span=BinarySpan((*basic,*extras))
    return extras


class FixedCodeLP:
    def __init__(self,inputs,outputs,care,*,conditional=False):
        import gurobipy as gp
        self.gp=gp;self.inputs=inputs;self.outputs=outputs;self.care=care;self.patterns=1<<inputs;self.width=inputs+outputs;self.conditional=conditional
        _,F=features(np.arange(1<<self.width,dtype=np.uint64),self.width);self.F=F.astype(float)
        self.parents=np.arange(len(F))&(self.patterns-1);self.parities=np.asarray([(int(w)>>inputs).bit_count()%2 for w in range(len(F))])
        self.live=np.asarray([bool(care>>int(p)&1)for p in self.parents]);self.observed=[p for p in range(self.patterns)if care>>p&1]
        self.env=gp.Env(empty=True);self.env.setParam('OutputFlag',0);self.env.setParam('ThreadLimit',1);self.env.start()
        self.model=gp.Model('fixed_carry_code_feasibility',env=self.env);m=self.model
        m.Params.OutputFlag=0;m.Params.Threads=1;m.Params.SoftMemLimit=.6;m.Params.Method=1
        m.Params.FeasibilityTol=1e-9;m.Params.OptimalityTol=1e-9
        self.q=m.addMVar(F.shape[1],lb=-gp.GRB.INFINITY);self.radius=m.addVar(lb=0)
        m.addConstr(self.q<=self.radius);m.addConstr(self.q>=-self.radius);m.setObjective(self.radius)
        self.required_rows=self.live if conditional else np.ones(len(F),dtype=bool)
        self.energy=m.addMConstr(self.F[self.required_rows],self.q,gp.GRB.GREATER_EQUAL,np.zeros(int(np.sum(self.required_rows))));self.zeros=None

    def close(self):self.model.dispose();self.env.dispose()

    def probe(self,parity,codes,*,seconds=.5):
        gp=self.gp;m=self.model
        if(len(codes)!=self.patterns or any(type(c)is not int or not 0<=c<1<<self.outputs for c in codes)
                or any(codes[p].bit_count()%2!=(parity>>p&1)for p in self.observed)):
            raise ValueError('complete parity-compatible code proposal required')
        rhs=np.asarray([int(self.live[j]and self.parities[j]!=(parity>>int(p)&1))for j,p in enumerate(self.parents)],dtype=float)
        self.energy.RHS=rhs[self.required_rows]
        if self.zeros is not None:m.remove(self.zeros)
        teacher=[p+(codes[p]<<self.inputs)for p in self.observed];Z=self.F[teacher]
        self.zeros=m.addMConstr(Z,self.q,gp.GRB.EQUAL,np.zeros(len(teacher)));m.Params.TimeLimit=max(.01,seconds);m.optimize()
        result=dict(status='fixed_code_LP_unresolved_NOT_infeasible',solver_status=int(m.Status))
        if m.Status==gp.GRB.INFEASIBLE:result['status']='numeric_fixed_code_LP_infeasible_NOT_family_UNSAT';return result
        if not m.SolCount:return result
        point=self.q.X.copy();result.update(status='numeric_fixed_code_feasible_NOT_integer',numeric_coefficients=point.tolist(),radius=float(max(map(abs,point))))
        for candidate in common_denominator_candidates(point,Z.astype(np.int64),maximum=1000000,denominator_limit=256):
            audited=audit_cell(self.inputs,self.outputs,tuple(candidate),parity,self.care,conditional=self.conditional)
            if audited is not None:result.update(status='verified_integer_fixed_code_relation',integer_cell=audited);break
        return result


def run(source,output,subset,*,seconds=35,control=False):
    started=time.monotonic();deadline=started+seconds;prepared=prepare_union(source,output,subset,prepare_only=True)
    inputs=prepared['inputs'];particular=prepared['parity_particular'];kernel=prepared['physical_parity_kernel']
    observed=prepared['actual_input_patterns'];care=sum(1<<p for p in observed);gate_codes=prepared['actual_three_gate_codes']
    result=dict(format='cryptoqubo.structured-carry-code-LP-screen.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source=source.as_posix(),subset=subset,inputs=inputs,control=control,coefficient_bound_NOT_used=True,
        fixed_code_screens_NOT_general_infeasibility=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if control:
        oracle=FixedCodeLP(inputs,3,care)
        try:
            result['control_result']=oracle.probe(particular,gate_codes,seconds=max(.1,deadline-time.monotonic()))
            permuted=[((code&1)<<2)|(code&2)|(code>>2)for code in gate_codes]
            result['reused_model_permuted_control']=oracle.probe(particular,permuted,seconds=max(.1,deadline-time.monotonic()))
        finally:oracle.close()
        result['status']=result['control_result']['status']
        if result['status']!='verified_integer_fixed_code_relation'or result['reused_model_permuted_control']['status']!='verified_integer_fixed_code_relation':raise ValueError('known three-output/reused fixed-code control did not verify')
    else:
        extras=nonlinear_phase_basis(inputs,care,kernel);phases=[0]
        for extra in extras:phases+=[p^extra for p in phases]
        phases=phases[:128];outcomes=Counter();tested=0;winning=None;numeric=None;complete=True;oracle=FixedCodeLP(inputs,2,care)
        schedules=[]
        for first,last in((0,12),(12,128)):
            for extra in phases:
                schedules.extend((extra,function)for function in seed_functions(extra)[first:last])
        try:
            for extra,function in schedules:
                parity=particular^extra;verify_parity_family(parity,particular,kernel)
                if time.monotonic()>=deadline:complete=False;break
                codes=[]
                for p,old_code in enumerate(gate_codes):
                    h=function>>old_code&1;codes.append(h|(((parity>>p&1)^h)<<1))
                probed=oracle.probe(parity,codes,seconds=min(.5,max(.01,deadline-time.monotonic())))
                tested+=1;outcomes[probed['status']]+=1
                if probed['status']=='numeric_fixed_code_feasible_NOT_integer':numeric=dict(function=function,parity=parity,codes=codes,**probed)
                if probed.get('integer_cell'):
                    winning=dict(seed_function=function,phase_correction=extra,parity_table=parity,codes=codes,**probed);break
        finally:oracle.close()
        result.update(status='verified_integer_two_output_local_cell_REQUIRES_complete_leaf'if winning else'no_integer_relation_in_screened_structured_codes',
            nonlinear_phase_directions=len(extras),phase_variants=len(phases),all_nonlinear_phases_included=len(phases)==1<<len(extras),
            basic_input_linear_phases_NOT_enumerated=True,all_scheduled_codes_tested=complete,
            fixed_code_LPs=tested,outcomes=dict(outcomes),winning=winning,numeric_feasible_not_integer=numeric,
            geometry=prepared if winning or numeric else None)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','control','fixed_code_LPs','outcomes','nonlinear_phase_directions','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--subset',type=int,nargs=3,required=True);p.add_argument('--seconds',type=float,default=35);p.add_argument('--control',action='store_true');a=p.parse_args()
    run(a.source,a.output,tuple(a.subset),seconds=a.seconds,control=a.control)
