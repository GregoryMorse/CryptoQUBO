"""Seed real32768carry circuits from the composition-verified16384parent.

No parent cube scan and no unimplemented parity products. The complete
finite care quotient is reconstructed; each saved small incumbent is a
sum of independently checked actual AND2/Maj3 graph penalties. This emits
a carry identity,not a new leaf or a recurrence theorem.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as prepare
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank,gate_coefficients
from scripts.search_direct_carry_syndrome import parity_system,verify_selection
from scripts.rewrite_seeded_carry_circuit import reduce_local
from scripts.compile_conditional_promoted_carry import verify_direct_gate_sum
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def seed_from_pairs(g,items,pair_mask):
    lookup={v:i for i,(v,_)in enumerate(items)};chosen=set()
    for k,(a,b)in enumerate(combinations(range(len(g['columns'])),2)):
        if not pair_mask>>k&1:continue
        value=g['span'].reduce(g['columns'][a]&g['columns'][b])[0]
        if not value:continue
        i=lookup[value]
        chosen.symmetric_difference_update((i,))
    values=tuple(v for v,_ in items);target=g['span'].reduce(g['carry'])[0]
    verify_selection(values,target,tuple(chosen),128)
    return tuple(sorted(chosen))


def run(reference,carry,proof,output,*,seconds=100,seed=853):
    if not 10<=seconds<=150:raise ValueError('bounded10..150second actual circuit search required')
    started=time.monotonic();deadline=started+seconds
    profile=prepare(reference,carry,proof,output.with_suffix('.preflight.json'))
    if profile['status']!='exact_next_parallel_quadratic_carry_exists':raise ValueError('exact quadratic seed required')
    base=profile['source_base'];g=promoted_geometry(base)
    bank,physical=direct_gate_bank(g['columns'],g['span']);items=sorted(bank.items());values=tuple(v for v,_ in items)
    target=g['span'].reduce(g['carry'])[0];A,b,syndrome=parity_system(values,target)
    initial=seed_from_pairs(g,items,profile['particular_pair_mask'])
    report=dict(format='cryptoqubo.composed-parent-seeded-real-carry.v1',status='searching_with_verified_incumbent',
        parent_proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),parent_modulus=16384,modulus=32768,
        initial_actual_gate_count=len(initial),physical_gates=physical,distinct_gate_cosets=len(items),syndrome=syndrome,
        seed=seed,trace=[],parent_base=base,identity_is_NOT_yet_a_compiled_leaf=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    best=None
    def checkpoint(chosen,stage):
        nonlocal best
        chosen=tuple(sorted(chosen));verify_selection(values,target,chosen,128)
        if best is not None and len(chosen)>=len(best):return
        best=chosen;k=len(chosen)
        report.update(selected_gate_indices=chosen,outputs=k)
        if 1<=k<=32:
            inputs=len(g['columns']);width=inputs+k;q=[0]*(width*(width+1)//2+1);parity=0
            for j,i in enumerate(chosen):
                cell=items[i][1];parity^=cell.column;q=[a+b for a,b in zip(q,gate_coefficients(cell,inputs+j,width))]
            rem,mask=g['span'].reduce(g['carry']^parity)
            if rem:raise ValueError('incumbent lost full actual care arithmetic identity')
            phase=tuple(mask>>i&1 for i in range(inputs+1));descriptors=[dict(kind=items[i][1].kind,inputs=items[i][1].inputs)for i in chosen]
            checked=verify_direct_gate_sum(q,inputs,k,descriptors);accounting=balance_promoted_top_phase(base,phase,k)
            report.update(cells=descriptors,gate_sum_audit=checked,balanced_port_accounting=accounting,
                cell_record=dict(input_axes=tuple(range(inputs)),outputs=k,affine_phase=phase,
                    integer_cell=dict(coefficients=q),nonnegative_gate_sum=descriptors,balance_top_phase=True,
                    parity_by_live_pattern=tuple((w,parity>>i&1)for i,w in enumerate(g['words']))))
        report['trace'].append(dict(stage=stage,outputs=k,prospective_disjoint_ports=49+k,seconds=time.monotonic()-started))
        report['seconds']=time.monotonic()-started;atomic_json(output,report);print(report['trace'][-1],flush=True)
    checkpoint(initial,'literal_quadratic_seed')
    checkpoint(reduce_local(values,initial,seed=seed,deadline=deadline),'verified_small_window_rewrite')
    import gurobipy as gp
    if deadline-time.monotonic()>1:
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('composed_next_actual_gate_minimization',env=env)as model:
                maximum=len(best);model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.TimeLimit=max(1,deadline-time.monotonic())
                model.Params.SoftMemLimit=1.2;model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.ImproveStartTime=5
                model.Params.Seed=seed;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                x=model.addMVar(len(values),vtype=gp.GRB.BINARY);wrap=model.addMVar(len(A),vtype=gp.GRB.INTEGER,lb=0,ub=maximum//2)
                model.addConstr(A.astype(float)@x==b.astype(float)+2*wrap);model.addConstr(x.sum()<=maximum);model.setObjective(x.sum())
                bits=np.asarray([int(i in best)for i in range(len(values))],dtype=np.int64);counts=A.astype(np.int64)@bits
                if np.any((counts-b)%2):raise ValueError('integer syndrome seed failed exact replay')
                x.Start=bits.astype(float);wrap.Start=((counts-b)//2).astype(float)
                def callback(engine,where):
                    if where==gp.GRB.Callback.MIPSOL:checkpoint(tuple(i for i,v in enumerate(engine.cbGetSolution(x))if v>.5),'verified_MIP_incumbent')
                model.optimize(callback)
                report['solver']=dict(status=int(model.Status),runtime=float(model.Runtime),solutions=int(model.SolCount),
                    numerical_lower_bound=float(model.ObjBound),external_minimality_certificate=False)
    report.update(status='verified_finite_composed_carry_identity_REQUIRES_compilation',seconds=time.monotonic()-started)
    atomic_json(output,report);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','carry','proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=100);p.add_argument('--seed',type=int,default=853)
    a=p.parse_args();run(a.reference,a.carry,a.proof,a.output,seconds=a.seconds,seed=a.seed)
