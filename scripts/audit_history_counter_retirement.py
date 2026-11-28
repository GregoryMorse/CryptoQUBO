"""Independent literal-care replay of every parent-retirement strip certificate."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_joint_retained_problems import source_case,audit
from scripts.search_all_retained_count import published_teacher_forms
from scripts.probe_conditioned_parent_quadratic_lift import verify_integer_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(base,source,parent,report,output):
    started=time.monotonic();saved=json.loads(report.read_text());case=source_case(base);model=audit(source,case)
    if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or saved['parent_carry_sha256']!=hashlib.sha256(parent.read_bytes()).hexdigest()):raise ValueError('retirement sources changed')
    A=case['A'];forms=case['pub'];old=A@forms.T//2;N=case['N'];minor=case['minor']
    p=json.loads(parent.read_text());columns=len(p['cells'][0]['forms'][0][1])+1;parent_forms=published_teacher_forms(p,columns)
    axes=list(range(columns-1,columns-1+len(parent_forms)))
    if not np.array_equal(A[:,:columns]@parent_forms.T//2,A[:,[j+1 for j in axes]]):raise ValueError('parent gate truths do not independently replay')
    verified=0;unique=set();aliases=0;cases=set()
    for q in saved['queries']:
        axis=q['parent_axis'];removed=q['removed_teacher_indices'];kept=[j for j in range(len(forms))if j not in removed]
        if axis not in axes or kept!=q['retained_teacher_indices']or np.any(forms[kept,axis+1]):raise ValueError('retirement crosses a retained dependence')
        physical=[j for j in range(A.shape[1])if j!=axis+1];R=np.column_stack([A[:,physical],old[:,kept]])
        H=np.bitwise_xor.reduce(old[:,removed],axis=1)
        if q['chart']=='canonical':H^=A@(N@H[minor]%2)%2
        elif q['chart']!='raw':raise ValueError('unrecognized high-bit phase chart')
        if q['add_parent_output_phase']:H^=A[:,axis+1]
        if q['complement']:H^=1
        labels=2*A[:,axis+1]+4*H;proof=q.get('exact_strip_exclusion')
        if proof is None:raise ValueError('this audit requires exact strip exclusions,not numerical negatives')
        rows=proof['rows'];weights=proof['weights'];nr=len(R)
        if len(set(rows))!=len(rows)or any(not 0<=i<2*nr for i in rows):raise ValueError('malformed strip dual support')
        F=np.asarray([R[i]if i<nr else-R[i-nr]for i in rows],dtype=np.int64)
        rhs=np.asarray([labels[i]if i<nr else-labels[i-nr]-1 for i in rows],dtype=np.int64)
        if not verify_integer_farkas(F,rhs,len(rows),weights):raise ValueError('retirement exclusion failed exact integer annihilation')
        key=(axis,tuple(removed),np.packbits(H.astype(np.uint8),bitorder='little').tobytes())
        aliases+=key in unique;unique.add(key);cases.add((axis,tuple(removed)));verified+=1
    result=dict(format='cryptoqubo.independent-history-counter-audit.v1',
        status='all_submitted_history_strip_exclusions_exactly_replayed',model=model,
        exact_chart_exclusions=verified,distinct_literal_strip_targets=len(unique),duplicate_chart_aliases=aliases,
        distinct_parent_and_removed_output_cases=len(cases),parent_gate_truths_replayed=True,
        all_retained_current_teacher_forms_independent_of_retired_parent=True,
        all_phase_or_arbitrary_QUBO_retirement_infeasibility_NOT_claimed=True,
        report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),seconds=time.monotonic()-started,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('base','source','parent','report','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.base,a.source,a.parent,a.report,a.output)
