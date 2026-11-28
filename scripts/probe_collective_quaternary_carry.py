"""Try one general adjacent-root digit for several current carry states.

Feasibility first: one LP asks whether an affine S can lie in[0,1] or[2,3]
according to the required group parity. Recover exact integer coefficients
only for LP-feasible cases. Affine parity gauges are compensated in the
future high readout phase. No QUBO coefficient search or maxQ restriction.
"""
from pathlib import Path
import argparse
import itertools
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.quaternary_carry_fit import relaxed_fit,integer_fit,verify_form,threshold_diagnostic
from compiler.affine_count_circuit import literal,expression
from compiler.boolean_readout_module import packed
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,inverse_leaf_fingerprint


def run(output,diagnostics=False):
    if output.exists():raise ValueError('fresh immutable collective-count receipt required')
    source=ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
    if sha(source)!='ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('reviewed seven-cell source changed')
    raw=json.loads(source.read_bytes())['records'][1]['candidate'];parent=raw['affine_port_lift']['parent']
    proof=verify_shared_leaf_certificate(parent);words=np.asarray(proof['all_zero_words'],dtype=np.uint64)
    n=parent['variables'];B=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    def evaluate(form):
        result=np.full(len(B),form['constant'],dtype=np.int64)
        for i,v in form['terms']:result+=v*B[:,i]
        return result
    cells=raw['affine_port_lift']['cells'];columns=[]
    for c in cells:
        values=[evaluate(literal(p,c['phase']>>j&1))for j,p in enumerate(c['inputs'])]
        if any(np.any((v!=0)&(v!=1))for v in values):raise ValueError('source count input is non-Boolean on care')
        columns.append(sum(values)//2)
    span=BinarySpan(((1<<len(B))-1,*[packed(B[:,i])for i in range(n)]))
    cases=[(group,None)for k in(7,5,3)for group in itertools.combinations(range(len(cells)),k)]
    for group in itertools.combinations(range(len(cells)),2):
        support=[{i for p in cells[j]['inputs']for i,_ in p['terms']}for j in group]
        ranked=sorted(support[0]|support[1],key=lambda i:(-sum(i in s for s in support),i))
        cases.extend((group,i)for i in ranked[:3])
    report=dict(status='collective_quaternary_count_search_running',source_sha256=sha(source),
        parent_fingerprint=inverse_leaf_fingerprint(parent),parent_variables=n,source_variables=44,
        parent_rows=len(B),cases_proposed=len(cases),cases=[],winner=None,solver_coefficient_search_NOT_used=True,
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report);start=time.monotonic();deadline=start+80;integer_calls=0
    import gurobipy as gp
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for group,gauge in cases:
            if time.monotonic()>=deadline or len(report['cases'])>=(160 if diagnostics else 96):break
            target=sum(columns[i]for i in group)%2
            if gauge is not None:target^=B[:,gauge]
            remainder,affine=span.reduce(packed(target))
            row=dict(group=list(group),output_affine_gauge_axis=gauge)
            if not remainder:
                row.update(status='exact_affine_group_parity_no_new_state',affine_code=affine)
                report['winner']=row;report['cases'].append(row);break
            result=relaxed_fit(B,target,seconds=.35);row['LP']=result
            form=result['form']
            if form is None and result['status']=='LP_feasible_integer_recovery_needed'and integer_calls<8:
                decision=integer_fit(B,target,env,seconds=2,coefficient_cap=16)
                row['integer_recovery']=decision;integer_calls+=1;form=decision['form']
            if form is not None:
                if not verify_form(B,target,tuple(form)):raise ValueError('candidate failed full integer count range replay')
                row.update(status='exact_one_count_group_replacement_REQUIRES_compilation',form=form,
                    old_states=len(group),new_states=1,predicted_physical_variables=44-len(group)+1)
                report['winner']=row
            elif diagnostics:
                row['threshold_diagnostic']=threshold_diagnostic(B,target,seconds=.4)
            report['cases'].append(row);atomic_json(output,report)
            if report['winner']is not None:break
    report.update(status='finite_collective_quaternary_scout_finished',seconds=time.monotonic()-start,
        all_proposed_cases_examined=len(report['cases'])==len(cases),integer_recovery_calls=integer_calls,
        numerical_rejections_NOT_exact_infeasibility=True)
    atomic_json(output,report)
    print('COLLECTIVE_QUATERNARY',report['winner'],'cases',len(report['cases']),'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--threshold-diagnostics',action='store_true');a=p.parse_args()
    run(a.output,a.threshold_diagnostics)
