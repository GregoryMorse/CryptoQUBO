"""Small exact-window gate selection in the carry form's rowspace.

The master has one Boolean per known root-AND/Maj plane and at most45
parity equations for a rank10 form, not raw QUBO coefficient variables.
A solver match is independently replayed over GF2 and all parent care rows.
Only a carry cell is returned: off-parent positivity still needs a repair.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_affine_root_product_carry import prepare_inputs,affine_and_penalty
from scripts.probe_affine_root_majority_carry import affine_majority_penalty,minimum_activation_phase
from scripts.probe_carry_quadratic_rank import gate_bank_for_rowspace,matrix_code,rank
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.compile_conditional_promoted_carry import promoted_port_accounting
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(reference,geometry,library,rank_report,output,*,seconds=60,maximum_outputs=5,complete_roots=None):
    import gurobipy as gp
    if not 5<=seconds<=100 or not 1<=maximum_outputs<=6:raise ValueError('finite small-window solve required')
    started=time.monotonic();saved=json.loads(rank_report.read_text())
    if saved['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest():raise ValueError('rank source differs')
    source,base,g,roots,root_columns=prepare_inputs(reference,geometry,library,saved['case_index'])
    if complete_roots is not None:
        census=json.loads(complete_roots.read_text())
        if (census['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
                or census['status']!='complete_exact_integer_affine_root_enumeration'):
            raise ValueError('matching complete root census required')
        complete=[(c,(*row,0)) for c,row in census['root_functions']]+[(0,(*([0]*base['width']),1))]
        if not set(roots)<=set(complete):raise ValueError('complete root census lost a previously exact root')
        roots=complete;root_columns=[]
        for c,row in roots:
            values=[c+sum(v*(w>>i&1) for i,v in enumerate(row)) for w in g['words']]
            if any(v not in (0,1) for v in values):raise ValueError('spectral root failed promoted-care replay')
            root_columns.append(sum(v<<j for j,v in enumerate(values)))
    rows=tuple(saved['best_alternating_matrix_rows']);width=len(g['columns']);code=matrix_code(rows)
    from itertools import combinations
    value=0
    for j,(a,b) in enumerate(combinations(range(width),2)):
        if code>>j&1:value^=g['columns'][a]&g['columns'][b]
    if g['span'].reduce(g['carry']^value)[0]:raise ValueError('rank form does not encode this carry')
    bank,target,profile=gate_bank_for_rowspace(rows,roots);items=sorted(bank.items());rem,_=BinarySpan(tuple(v for v,_ in items)).reduce(target)
    report=dict(format='cryptoqubo.rank-plane-gate-selection.v1',status='searching',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),rank_report_sha256=hashlib.sha256(rank_report.read_bytes()).hexdigest(),
        profile=profile,maximum_outputs=maximum_outputs,complete_known_pool_gate_span_contains_form=not bool(rem),
        source_active_cube_audit=base['independent_active_cube_audit'],physical_input_states_added=0,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='This one exact global quadratic form and known root pool,not all care-equivalent forms or general QUBOs')
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    if rem:report['status']='exact_form_outside_known_root_gate_span';save();print(dict(status=report['status'],profile=profile),flush=True);return report
    dimension=profile['compressed_quadratic_coefficients'];A=np.asarray([[v>>i&1 for v,_ in items] for i in range(dimension)],dtype=np.int64)
    rhs=np.asarray([target>>i&1 for i in range(dimension)],dtype=np.int64);save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('compressed_root_plane_gate_selection',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.SolutionLimit=1;model.Params.MIPFocus=1
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started))
            choose=model.addMVar(len(items),vtype=gp.GRB.BINARY);wrap=model.addMVar(dimension,lb=0,ub=maximum_outputs//2,vtype=gp.GRB.INTEGER)
            model.addConstr(A.astype(float)@choose==rhs+2*wrap);model.addConstr(choose.sum()<=maximum_outputs)
            model.setObjective(np.asarray([item['cost'] for _,item in items],dtype=float)@choose);model.optimize()
            report.update(solver_status=int(model.Status),solutions=int(model.SolCount))
            if model.SolCount:
                indices=tuple(i for i,v in enumerate(choose.X) if v>.5);check=0
                for i in indices:check^=items[i][0]
                if check!=target or len(indices)>maximum_outputs:raise ValueError('gate-plane choice failed exact syndrome replay')
                cells=[items[i][1] for i in indices];parity=0;descriptors=[];k=len(cells);inputs=width;total_width=inputs+k;terms=[]
                for j,cell in enumerate(cells):
                    cs=[root_columns[i] for i in cell['indices']];kind=cell['kind'];forms=tuple(roots[i] for i in cell['indices'])
                    parity^=(cs[0]&cs[1]) if kind=='and' else ((cs[0]&cs[1])^(cs[0]&cs[2])^(cs[1]&cs[2]))
                    descriptors.append(dict(kind=kind,forms=forms))
                    terms.append(affine_and_penalty(*forms,inputs+j,total_width) if kind=='and' else affine_majority_penalty(forms,inputs+j,total_width))
                if g['span'].reduce(g['carry']^parity)[0]:raise ValueError('gate-plane identity failed full parent care truth replay')
                phase=minimum_activation_phase(base,g,g['carry']^parity);q=tuple(sum(v) for v in zip(*terms))
                report.update(status='exact_rank_plane_carry_identity',cells=descriptors,phase=phase,
                    port_accounting=promoted_port_accounting(base,phase,k),local_cell_maxQ=max(map(abs,q)),
                    identity_is_NOT_yet_a_compiled_leaf=True,
                    cell_record=dict(source=source,input_axes=tuple(range(inputs)),outputs=k,affine_phase=phase,
                        integer_cell=dict(coefficients=q),parity_by_live_pattern=tuple((w,parity>>j&1) for j,w in enumerate(g['words']))))
            else:report['status']='finite_gate_selection_unresolved_or_solver_negative_NO_external_certificate'
    save();print(dict(status=report['status'],profile=profile,port_accounting=report.get('port_accounting'),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','geometry','library','rank-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--maximum-outputs',type=int,default=5)
    p.add_argument('--complete-roots',type=Path);a=p.parse_args()
    run(a.reference,a.geometry,a.library,a.rank_report,a.output,seconds=a.seconds,maximum_outputs=a.maximum_outputs,complete_roots=a.complete_roots)
