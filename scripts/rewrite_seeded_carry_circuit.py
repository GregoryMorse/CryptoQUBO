"""Keep a real carry circuit incumbent while minimizing its exact gate count.

Transfer a previously verified quadratic carry to the current decoder,
implement its monomials with literal AND cells, and rewrite in the COMPLETE
finite AND2/Maj3 care quotient. Every incumbent is a real globally
nonnegative gate circuit; arbitrary products of parity functions are NOT
treated as free gates. This constructs a finite carry identity, not a leaf,
an optimality certificate, or an all-width recurrence.
"""
from pathlib import Path
from itertools import combinations
from random import Random
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.decompose_verified_root_cells import inverse_expressions
from scripts.verify_collective_release_rechart import verify_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank,gate_coefficients
from scripts.search_direct_carry_syndrome import parity_system,verify_selection
from scripts.compile_conditional_promoted_carry import verify_direct_gate_sum
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import verify_common_half,balance_promoted_top_phase


def transferred_monomial_seed(reference,old_reference,geometry,rank_report,g,items):
    """All source/hash/decoder and full care identities are checked afresh."""
    target=json.loads(reference.read_text());old=json.loads(old_reference.read_text())
    chart=json.loads(geometry.read_text());ranked=json.loads(rank_report.read_text())
    if (ranked['reference_sha256']!=hashlib.sha256(old_reference.read_bytes()).hexdigest()
            or chart['source_case']!=old['case'] or ranked['variables']!=len(g['columns'])
            or target['status']!='complete_integer_leaf_independently_verified'
            or old['status']!='complete_integer_leaf_independently_verified'):
        raise ValueError('matching verified current/old decoder and quadratic seed required')
    matches=[r for r in chart['cases']if r['case']==target['case']]
    if len(matches)!=1:raise ValueError('unique verified current decoder required')
    record=matches[0];raw=record['pre_gauge_record'];derivation=raw['derivations'][0]
    verify_record(old['case'],derivation['forms'],raw)
    verify_common_half(raw['case'],record['case'],record['common_half_gauge_phase'])
    n=target['case']['width'];expressions=inverse_expressions(n,derivation)
    extended=tuple((c,(*row,0))for c,row in expressions)+((0,(*([0]*n),1)),)
    old_columns=[];old_words=[]
    for w in g['words']:
        values=[c+sum(a*(w>>i&1)for i,a in enumerate(row))for c,row in extended]
        if any(v not in(0,1)for v in values):raise ValueError('inverse chart is not Boolean on care')
        old_words.append(sum(v<<i for i,v in enumerate(values)))
    if {w&((1<<n)-1)for w in old_words}!=set(old['case']['selected']):
        raise ValueError('old care completeness lost in transfer')
    for axis in range(n+1):old_columns.append(sum((w>>axis&1)<<i for i,w in enumerate(old_words)))
    old_parity=0;form=ranked['best_pair_mask'];selected=set();lookup={v:i for i,(v,_)in enumerate(items)}
    # Expand products of integer-affine forms modulo2, retaining only their
    # quadratic terms. The affine residue is checked against actual carry.
    for index,(a,b)in enumerate(combinations(range(n+1),2)):
        if not form>>index&1:continue
        old_parity^=old_columns[a]&old_columns[b]
        A,B=extended[a][1],extended[b][1]
        for i,j in combinations(range(n+1),2):
            if ((A[i]*B[j]+A[j]*B[i])&1):
                value=g['span'].reduce(g['columns'][i]&g['columns'][j])[0]
                if value:
                    gate=lookup[value]
                    if gate in selected:selected.remove(gate)
                    else:selected.add(gate)
    if g['span'].reduce(g['carry']^old_parity)[0]:raise ValueError('transferred old form is not the actual current carry')
    values=tuple(v for v,_ in items);target_value=g['span'].reduce(g['carry'])[0]
    verify_selection(values,target_value,tuple(selected),32)
    return tuple(sorted(selected))


def reduce_local(values,selected,*,seed=0,deadline=None):
    """Exact 2/3-to-1 rewrites; cancellation may remove an existing gate."""
    chosen=set(selected);lookup={v:i for i,v in enumerate(values)};rng=Random(seed)
    while True:
        improved=False;order=list(chosen);rng.shuffle(order)
        for size in(2,3):
            for group in combinations(order,size):
                if deadline is not None and time.monotonic()>=deadline:return tuple(sorted(chosen))
                value=0
                for i in group:value^=values[i]
                replacement=lookup.get(value)
                if value and replacement is None:continue
                trial=chosen.symmetric_difference(group)
                if replacement is not None:trial.symmetric_difference_update((replacement,))
                if len(trial)<len(chosen):chosen=trial;improved=True;break
            if improved:break
        if not improved:return tuple(sorted(chosen))


def run(reference,old_reference,geometry,rank_report,output,*,seconds=100,seed=845):
    if not 10<=seconds<=150:raise ValueError('bounded10..150second seeded experiment required')
    started=time.monotonic();deadline=started+seconds;ref=json.loads(reference.read_text())
    source=ref['shared_leaf'];base=audited_active_core(source,deadline=deadline);g=promoted_geometry(base)
    bank,physical=direct_gate_bank(g['columns'],g['span']);items=sorted(bank.items());values=tuple(v for v,_ in items)
    target=g['span'].reduce(g['carry'])[0];A,b,profile=parity_system(values,target)
    initial=transferred_monomial_seed(reference,old_reference,geometry,rank_report,g,items)
    report=dict(format='cryptoqubo.seeded-direct-carry-rewriting.v1',status='verified_seed_searching',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        old_reference_sha256=hashlib.sha256(old_reference.read_bytes()).hexdigest(),
        geometry_sha256=hashlib.sha256(geometry.read_bytes()).hexdigest(),rank_report_sha256=hashlib.sha256(rank_report.read_bytes()).hexdigest(),
        parent_modulus=base['modulus'],modulus=g['modulus'],physical_gates=physical,distinct_gate_cosets=len(items),
        initial_actual_gate_count=len(initial),syndrome=profile,trace=[],seed=seed,
        source_active_cube_audit=base['independent_active_cube_audit'],
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        identity_is_NOT_yet_a_compiled_leaf=True)
    best=None
    def checkpoint(chosen,stage):
        nonlocal best
        chosen=tuple(sorted(chosen));verify_selection(values,target,chosen,32)
        if best is not None and len(chosen)>=len(best):return
        best=chosen;k=len(chosen);inputs=len(g['columns']);width=inputs+k;q=[0]*(width*(width+1)//2+1);parity=0
        for j,i in enumerate(chosen):
            cell=items[i][1];parity^=cell.column
            q=[a+b for a,b in zip(q,gate_coefficients(cell,inputs+j,width))]
        rem,mask=g['span'].reduce(g['carry']^parity)
        if rem or not chosen:raise ValueError('incumbent lost complete carry identity')
        descriptors=[dict(kind=items[i][1].kind,inputs=items[i][1].inputs)for i in chosen]
        proof=verify_direct_gate_sum(q,inputs,k,descriptors);phase=tuple(mask>>i&1 for i in range(inputs+1))
        accounting=balance_promoted_top_phase(base,phase,k)
        report.update(status='verified_real_gate_carry_incumbent_REQUIRES_compilation',selected_gate_indices=chosen,
            cells=descriptors,gate_sum_audit=proof,balanced_port_accounting=accounting,
            cell_record=dict(source=source,input_axes=tuple(range(inputs)),outputs=k,affine_phase=phase,
                integer_cell=dict(coefficients=q),nonnegative_gate_sum=descriptors,balance_top_phase=True,
                parity_by_live_pattern=tuple((w,parity>>i&1)for i,w in enumerate(g['words']))))
        report['trace'].append(dict(stage=stage,outputs=k,prospective_disjoint_ports=accounting['child_disjoint_ports'],seconds=time.monotonic()-started))
        report['seconds']=time.monotonic()-started;atomic_json(output,report)
        print(report['trace'][-1],flush=True)
    checkpoint(initial,'transferred_literal_monomials')
    checkpoint(reduce_local(values,initial,seed=seed,deadline=deadline),'exact_small_window_rewriting')
    import gurobipy as gp
    if deadline-time.monotonic()>1:
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('seeded_actual_carry_gate_minimization',env=env)as model:
                maximum=len(best);model.Params.OutputFlag=0;model.Params.Threads=1
                model.Params.TimeLimit=max(1,deadline-time.monotonic());model.Params.SoftMemLimit=1.2
                model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.ImproveStartTime=5;model.Params.Seed=seed
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                x=model.addMVar(len(values),vtype=gp.GRB.BINARY)
                wrap=model.addMVar(len(A),vtype=gp.GRB.INTEGER,lb=0,ub=maximum//2)
                model.addConstr(A.astype(float)@x==b.astype(float)+2*wrap)
                model.addConstr(x.sum()<=maximum);model.setObjective(x.sum())
                bits=np.asarray([int(i in best)for i in range(len(values))],dtype=np.int64)
                counts=A.astype(np.int64)@bits
                if np.any((counts-b)%2):raise ValueError('integer model seed failed syndrome')
                x.Start=bits.astype(float);wrap.Start=((counts-b)//2).astype(float)
                def callback(engine,where):
                    if where==gp.GRB.Callback.MIPSOL:
                        raw=engine.cbGetSolution(x);chosen=tuple(i for i,v in enumerate(raw)if v>.5)
                        checkpoint(chosen,'verified_MIP_incumbent')
                model.optimize(callback)
                report['solver']=dict(status=int(model.Status),runtime=float(model.Runtime),solutions=int(model.SolCount),
                    numerical_lower_bound=float(model.ObjBound),external_minimality_certificate=False)
    report['status']='finite_verified_carry_incumbent_NOT_uniform_compiler'
    report['seconds']=time.monotonic()-started;atomic_json(output,report);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','old-reference','geometry','rank-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=100);p.add_argument('--seed',type=int,default=845)
    a=p.parse_args();run(a.reference,a.old_reference,a.geometry,a.rank_report,a.output,seconds=a.seconds,seed=a.seed)
