"""LP-guided output-code rewriting; positive integer audits only, no UNSAT claim.

For fixed admissible parity, minimize the sum of selected correct-code energies
over globally nonnegative quadratics with a unit wrong-parity gap. Then choose
the cheapest correct code at each input. Each exact step cannot increase this
objective. A positive local minimum is NOT an infeasibility certificate.
"""
from pathlib import Path
from collections import Counter
import argparse, hashlib, json, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.screen_structured_carry_codes import FixedCodeLP,nonlinear_phase_basis,seed_functions
from scripts.synthesize_actual_carry_gate_union import run as prepare_union
from scripts.synthesize_promoted_carry_relation_cell import audit_cell,verify_parity_family
from scripts.polish_streaming_fixed_leaf import common_denominator_candidates,atomic_json


def cheapest_correct_codes(energies,parity,previous):
    """Preserve an existing minimizer on numerical ties, for stable rewriting."""
    energies=np.asarray(energies);patterns,outputs=energies.shape
    if outputs not in (2,4,8):raise ValueError('one to three output bits required')
    codes=list(previous)
    for p in range(patterns):
        allowed=[c for c in range(outputs) if c.bit_count()%2==(parity>>p&1)]
        best=min(allowed,key=lambda c:energies[p,c]);old=codes[p]
        if old not in allowed or energies[p,old]>energies[p,best]+1e-8:codes[p]=best
    return codes


class CodeDescentLP(FixedCodeLP):
    def descend(self,parity,codes,*,deadline,max_steps=20):
        gp=self.gp;m=self.model;codes=list(codes);history=[];seen=set();best=float('inf')
        for _ in range(max_steps):
            if time.monotonic()>=deadline:break
            key=tuple(codes[p] for p in self.observed)
            if key in seen:break
            seen.add(key)
            rhs=np.asarray([int(self.live[j] and self.parities[j]!=(parity>>int(p)&1)) for j,p in enumerate(self.parents)],dtype=float)
            self.energy.RHS=rhs
            teacher=[p+(codes[p]<<self.inputs) for p in self.observed]
            objective=self.F[teacher].sum(axis=0)
            m.setObjective(objective@self.q);m.Params.TimeLimit=min(.4,max(.01,deadline-time.monotonic()));m.optimize()
            if not m.SolCount:return dict(status='LP_rewrite_unresolved',history=history)
            q=self.q.X.copy();energy=(self.F@q).reshape(1<<self.outputs,self.patterns).T
            value=float(sum(energy[p,codes[p]] for p in self.observed))
            if value>best+1e-5:return dict(status='numeric_nonmonotonic_rewrite_NOT_certificate',history=history,value=value)
            best=min(best,value);history.append(dict(selected_energy=value,solver_status=int(m.Status)))
            if value<=1e-7:
                for candidate in common_denominator_candidates(q,self.F[teacher].astype(np.int64),maximum=1000000,denominator_limit=512):
                    verified=audit_cell(self.inputs,self.outputs,tuple(candidate),parity,self.care)
                    if verified:return dict(status='verified_integer_LP_rewrite_cell',history=history,codes=codes,integer_cell=verified)
                return dict(status='numeric_zero_NOT_integer_verified',history=history,codes=codes,numeric_coefficients=q.tolist())
            new=cheapest_correct_codes(energy,parity,codes)
            if all(new[p]==codes[p] for p in self.observed):break
            codes=new
        return dict(status='positive_local_minimum_NOT_infeasibility',history=history,best_selected_energy=None if best==float('inf') else best)


def run(source,output,subset,*,seconds=40,control=False,random_seed=0):
    started=time.monotonic();deadline=started+seconds;prepared=prepare_union(source,output,subset,prepare_only=True)
    inputs=prepared['inputs'];particular=prepared['parity_particular'];kernel=prepared['physical_parity_kernel']
    care=sum(1<<p for p in prepared['actual_input_patterns']);gate_codes=prepared['actual_three_gate_codes']
    result=dict(format='cryptoqubo.LP-guided-output-code-rewrite.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source=source.as_posix(),subset=subset,inputs=inputs,control=control,coefficient_bound_NOT_used=True,
        local_minima_NOT_infeasibility=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if control:
        oracle=CodeDescentLP(inputs,3,care)
        try:control_result=oracle.descend(particular,gate_codes,deadline=deadline)
        finally:oracle.close()
        if control_result['status']!='verified_integer_LP_rewrite_cell':raise ValueError('known constructive control failed')
        result.update(status='known_three_output_LP_rewrite_integer_verified',control_result=control_result)
    else:
        extras=nonlinear_phase_basis(inputs,care,kernel);phases=[0]
        for col in extras:phases += [p^col for p in phases]
        # Include literal input-controlled parity shifts, rather than silently
        # treating them as a quadratic-preserving output-flip symmetry.
        literal=[sum(1<<p for p in range(1<<inputs) if care>>p&1 and p>>j&1) for j in range(inputs)]
        structured=list(dict.fromkeys([*phases,*(a^b for a in phases for b in literal)]))
        rng=np.random.default_rng(random_seed);schedule=[]
        for slot in range(6):
            for extra in structured:
                functions=seed_functions(extra)
                schedule.append((extra,functions[slot] if slot<3 else None))
        oracle=CodeDescentLP(inputs,2,care);counts=Counter();best=None;winning=None;attempts=0;steps=0
        try:
            for extra,function in schedule:
                if time.monotonic()>=deadline:break
                parity=particular^extra;verify_parity_family(parity,particular,kernel)
                codes=[]
                for p,old in enumerate(gate_codes):
                    h=(function>>old&1) if function is not None else int(rng.integers(2))
                    codes.append(h|(((parity>>p&1)^h)<<1))
                local=oracle.descend(parity,codes,deadline=deadline);attempts+=1;steps+=len(local['history']);counts[local['status']]+=1
                if local.get('best_selected_energy') is not None and (best is None or local['best_selected_energy']<best):best=local['best_selected_energy']
                if local.get('integer_cell') or local['status']=='numeric_zero_NOT_integer_verified':
                    winning=dict(phase_correction=extra,parity_table=parity,**local);break
        finally:oracle.close()
        result.update(status='verified_integer_two_output_cell_REQUIRES_complete_leaf' if winning and winning.get('integer_cell') else 'no_integer_replacement_in_LP_rewrites',
            attempts=attempts,LP_steps=steps,outcomes=dict(counts),best_selected_energy=best,
            scheduled_restarts=len(schedule),all_restarts_tested=attempts==len(schedule),random_seed=random_seed,
            winning=winning,geometry=prepared if winning else None)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k) for k in ('status','attempts','LP_steps','best_selected_energy','outcomes','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--subset',type=int,nargs=3,required=True);p.add_argument('--seconds',type=float,default=40);p.add_argument('--control',action='store_true')
    p.add_argument('--random-seed',type=int,default=0);a=p.parse_args();run(a.source,a.output,tuple(a.subset),seconds=a.seconds,control=a.control,random_seed=a.random_seed)
