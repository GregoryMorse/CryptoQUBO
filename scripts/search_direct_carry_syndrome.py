"""Select a small direct-gate carry over the COMPLETE finite care quotient.

Unlike rank-plane selection,this does not fix one global quadratic form.
Every uncomplemented literal AND2/Maj3 is available;literal complementing
does not change its GF2 affine quotient. A successful selection is replayed
against all actual promoted parent zeros and all constant-size gate cubes.
This emits a carry identity,NOT a complete new leaf or an all-width theorem.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank,gate_coefficients
from scripts.compile_conditional_promoted_carry import verify_direct_gate_sum
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def parity_system(values,target):
    """Exact independent syndrome coordinates;no random fingerprints."""
    values=tuple(values)
    if not values or len(values)>8000 or any(type(v)is not int or v<0 for v in(*values,target)):
        raise ValueError('bounded exact nonnegative truth vectors required')
    space=BinarySpan(values);remainder,goal=space.reduce(target)
    axes=tuple(sorted({provenance.bit_length()-1 for _,provenance in space.basis.values()}))
    if len(axes)!=len(space.basis)or len(axes)>512:raise ValueError('bounded independent syndrome basis required')
    allowed=sum(1<<i for i in axes);codes=[]
    for value in values:
        rest,code=space.reduce(value)
        if rest or code&~allowed:raise ValueError('syndrome basis lost an original gate')
        rebuilt=0
        for i in axes:
            if code>>i&1:rebuilt^=values[i]
        if rebuilt!=value:raise ValueError('gate syndrome failed exact reconstruction')
        codes.append(code)
    A=np.asarray([[code>>i&1 for code in codes]for i in axes],dtype=np.int8)
    b=np.asarray([goal>>i&1 for i in axes],dtype=np.int8)
    return A,b,dict(rank=len(axes),independent_gate_indices=axes,target_in_span=not bool(remainder),
        target_remainder=remainder,exact_all_gate_coordinate_reconstruction_verified=True)


def solve_syndrome(A,b,maximum,*,solver,seconds,seed,hint=None):
    if (A.ndim!=2 or b.shape!=(len(A),)or not 1<=maximum<=6
            or not 0<seconds<=120 or not np.isin(A,(0,1)).all()or not np.isin(b,(0,1)).all()):
        raise ValueError('finite Boolean syndrome model required')
    if solver=='gurobi':
        import gurobipy as gp
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('all_care_equivalent_direct_gate_syndrome',env=env)as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.TimeLimit=seconds
                model.Params.SoftMemLimit=1.2;model.Params.MIPFocus=1;model.Params.Heuristics=.5
                model.Params.Seed=seed;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                x=model.addMVar(A.shape[1],vtype=gp.GRB.BINARY)
                wrap=model.addMVar(len(A),vtype=gp.GRB.INTEGER,lb=0,ub=maximum//2)
                model.addConstr(A.astype(float)@x==b.astype(float)+2*wrap)
                model.addConstr(x.sum()<=maximum);model.setObjective(x.sum());model.Params.SolutionLimit=1
                if hint is not None:
                    bits=np.asarray([int(i in hint)for i in range(A.shape[1])],dtype=np.int64)
                    if len(hint)>maximum or np.any((A@bits-b)%2):raise ValueError('hint is not an exact bounded syndrome solution')
                    x.Start=bits.astype(float);wrap.Start=((A@bits-b)//2).astype(float)
                model.optimize();chosen=None
                if model.SolCount:chosen=tuple(i for i,v in enumerate(x.X)if v>.5)
                return chosen,dict(solver=solver,numeric_status=int(model.Status),solutions=int(model.SolCount),
                    runtime=float(model.Runtime),external_infeasibility_certificate=False)
    if solver=='cpsat':
        import ortools
        from ortools.sat.python import cp_model
        model=cp_model.CpModel();x=[model.new_bool_var(f'g{i}')for i in range(A.shape[1])]
        for row,rhs in zip(A,b):
            literals=[x[i]for i in np.flatnonzero(row)]
            if not rhs:literals.append(True)
            model.add_bool_xor(literals)
        model.add(sum(x)<=maximum);model.minimize(sum(x))
        if hint is not None:
            bits=np.asarray([int(i in hint)for i in range(A.shape[1])],dtype=np.int64)
            if len(hint)>maximum or np.any((A@bits-b)%2):raise ValueError('hint is not an exact bounded syndrome solution')
            for i,v in enumerate(x):model.add_hint(v,int(bits[i]))
        engine=cp_model.CpSolver();engine.parameters.max_time_in_seconds=seconds
        engine.parameters.num_search_workers=1;engine.parameters.random_seed=seed
        engine.parameters.max_memory_in_mb=1200;engine.parameters.stop_after_first_solution=True
        if hint is not None:engine.parameters.cp_model_presolve=False
        status=engine.solve(model);chosen=None
        if status in(cp_model.OPTIMAL,cp_model.FEASIBLE):chosen=tuple(i for i,v in enumerate(x)if engine.value(v))
        return chosen,dict(solver=solver,numeric_status=int(status),status_name=engine.status_name(status),
            runtime=engine.wall_time,package_version=ortools.__version__,numpy_version=np.__version__,
            presolve_disabled_for_verified_complete_hint=hint is not None,external_infeasibility_certificate=False)
    raise ValueError('explicit gurobi or cpsat backend required')


def verify_selection(values,target,chosen,maximum):
    if (len(set(chosen))!=len(chosen)or len(chosen)>maximum
            or any(type(i)is not int or not 0<=i<len(values)for i in chosen)):
        raise ValueError('finite distinct gate indices required')
    actual=0
    for i in chosen:actual^=values[i]
    if actual!=target:raise ValueError('selected gates failed the full exact carry syndrome')


def run(reference,output,*,maximum=6,solver='gurobi',seconds=90,seed=820,solver_modules=None):
    started=time.monotonic();saved=json.loads(reference.read_text())
    source=saved.get('shared_leaf',saved.get('source'))
    if not isinstance(source,dict):raise ValueError('explicit shared-leaf source required')
    base=audited_active_core(source,deadline=started+seconds);g=promoted_geometry(base)
    bank,physical=direct_gate_bank(g['columns'],g['span']);items=sorted(bank.items())
    values=tuple(v for v,_ in items);target=g['span'].reduce(g['carry'])[0];A,b,profile=parity_system(values,target)
    hint=None
    if saved.get('cells')and len(saved['cells'])<=maximum:
        lookup={v:i for i,v in enumerate(values)};proposed=[]
        for cell in saved['cells']:
            cols=[g['columns'][i]for i in cell['inputs']]
            value=(cols[0]&cols[1])if cell['kind']=='and'else((cols[0]&cols[1])|(cols[0]&cols[2])|(cols[1]&cols[2]))
            value=g['span'].reduce(value)[0]
            if value not in lookup:break
            proposed.append(lookup[value])
        if len(proposed)==len(saved['cells']):
            try:verify_selection(values,target,tuple(proposed),maximum);hint=tuple(proposed)
            except ValueError:pass
    report=dict(format='cryptoqubo.complete-care-direct-gate-syndrome.v1',status='running',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),parent_modulus=base['modulus'],
        modulus=g['modulus'],physical_gates=physical,distinct_gate_cosets=len(items),syndrome=profile,
        maximum_outputs=maximum,solver=solver,seed=seed,source_active_cube_audit=base['independent_active_cube_audit'],
        verified_known_gate_hint=hint,
        common_selector_NOT_required=True,single_global_quadratic_representative_NOT_fixed=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report)
    if not profile['target_in_span']:
        report['status']='exact_target_outside_complete_direct_gate_span';chosen=None
    else:
        remaining=seconds-(time.monotonic()-started)
        if remaining<=1:chosen=None;report['status']='preparation_deadline_NOT_infeasibility'
        else:
            try:
                if solver=='cpsat'and solver_modules is not None:
                    import subprocess
                    worker_input=output.with_suffix('.cpsat-model.json');worker_output=output.with_suffix('.cpsat-result.json')
                    atomic_json(worker_input,dict(A=A.astype(int).tolist(),b=b.astype(int).tolist(),columns=A.shape[1],
                        maximum=maximum,seconds=remaining,seed=seed,hint=hint))
                    process=subprocess.run([sys.executable,str(ROOT/'scripts/carry_syndrome_cpsat_worker.py'),
                        '--modules',str(solver_modules),'--source',str(worker_input),'--output',str(worker_output)],
                        capture_output=True,text=True,timeout=remaining+5)
                    if process.returncode:raise RuntimeError('isolated CP-SAT worker failed: '+process.stderr[-3000:])
                    decision=json.loads(worker_output.read_text());raw=decision['selected_indices']
                    chosen=None if raw is None else tuple(raw)
                    report.update(worker_input=worker_input.as_posix(),worker_output=worker_output.as_posix())
                else:chosen,decision=solve_syndrome(A,b,maximum,solver=solver,seconds=remaining,seed=seed,hint=hint)
                report['decision']=decision;report['status']='finite_direct_gate_syndrome_no_incumbent_NOT_external_infeasibility'
            except ModuleNotFoundError as exc:
                chosen=None;report.update(status='solver_dependency_missing_NOT_a_search_result',missing_dependency=exc.name)
            except RuntimeError as exc:
                chosen=None;report.update(status='solver_backend_error_NOT_a_search_result',backend_error=str(exc))
    if chosen is not None:
        verify_selection(values,target,chosen,maximum);cells=[items[i][1]for i in chosen];parity=0
        for c in cells:parity^=c.column
        rem,mask=g['span'].reduce(g['carry']^parity)
        if rem:raise ValueError('gate choice lost full promoted parent truth identity')
        if not cells:raise ValueError('unexpected affine-only frontier carry;review before emitting')
        inputs=len(g['columns']);k=len(cells);width=inputs+k;q=[0]*(width*(width+1)//2+1)
        for j,c in enumerate(cells):q=[int(a+b)for a,b in zip(q,gate_coefficients(c,inputs+j,width))]
        descriptors=[dict(kind=c.kind,inputs=c.inputs)for c in cells]
        gate_audit=verify_direct_gate_sum(q,inputs,k,descriptors);phase=tuple(mask>>i&1 for i in range(inputs+1))
        accounting=balance_promoted_top_phase(base,phase,k)
        report.update(status='exact_complete_care_direct_gate_carry_identity_REQUIRES_compiler',
            selected_gate_indices=chosen,cells=descriptors,gate_sum_audit=gate_audit,
            balanced_port_accounting=accounting,identity_is_NOT_yet_a_compiled_leaf=True,
            cell_record=dict(source=source,input_axes=tuple(range(inputs)),outputs=k,affine_phase=phase,
                integer_cell=dict(coefficients=q),nonnegative_gate_sum=descriptors,balance_top_phase=True,
                parity_by_live_pattern=tuple((w,parity>>i&1)for i,w in enumerate(g['words']))))
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print(dict(status=report['status'],rank=profile['rank'],gates=len(items),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum',type=int,default=6);p.add_argument('--solver',choices=('gurobi','cpsat'),default='gurobi')
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--seed',type=int,default=820)
    p.add_argument('--solver-modules',type=Path)
    a=p.parse_args();run(a.reference,a.output,maximum=a.maximum,solver=a.solver,seconds=a.seconds,seed=a.seed,solver_modules=a.solver_modules)
