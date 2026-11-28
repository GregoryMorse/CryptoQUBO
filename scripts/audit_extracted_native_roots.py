"""Independent exact scalar polynomial and complete-care partial-root audit."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_seeded_frontier_composition import root_penalty_scalar,polynomial
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(checkpoint,extracted,old,output):
    started=time.monotonic();source=json.loads(checkpoint.read_text());saved=json.loads(extracted.read_text());prior=json.loads(old.read_text())
    if saved['checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest():raise ValueError('root extraction source differs')
    n=source['core_variables'];bits=np.asarray([[w>>i&1 for i in range(n)]for w in source['complete_good_zero_words']],dtype=np.int64)
    D=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,:-1]]);covered=set();records=[]
    for root in saved['roots']:
        form=root['form'];S=D@np.asarray(form,dtype=np.int64);T=S+bits[:,-1]
        if np.any((T!=0)&(T!=1)):raise ValueError('root not Boolean on complete correct graph')
        if polynomial(root['coefficients'],n)!=root_penalty_scalar(form[0],(*form[1:],1)):raise ValueError('expanded native polynomial differs from integer root identity')
        image=(1-2*bits[:,-1])*S;rows=list(map(int,np.flatnonzero(image)))
        if np.any((image!=0)&(image!=1))or rows!=root['covered_rows']:raise ValueError('partial-root wrong-output coverage differs')
        covered.update(rows);records.append(dict(maxQ=max(map(abs,root['coefficients'])),active_variables=root['native_active_variables'],covered_rows=len(rows)))
    old_coverage=np.zeros(len(bits),dtype=bool)
    for form in prior['queries'][0]['roots']:old_coverage|=(1-2*bits[:,-1])*(D@np.asarray(form,dtype=np.int64))>0
    if sorted(covered)!=saved['covered_rows']or 18 in covered:raise ValueError('root union or exact old obstruction differs')
    union=old_coverage.copy();union[list(covered)]=True
    report=dict(status='extracted_native_partial_roots_independently_verified',result_sha256=hashlib.sha256(extracted.read_bytes()).hexdigest(),
                roots=records,complete_good_rows=len(bits),root_union_covered_rows=len(covered),combined_with_old_greedy_roots=int(np.sum(union)),
                row18_still_uncovered=True,global_native_Boolean_nonnegativity_by_explicit_integer_root_identity=True,
                full_output_cover_NOT_proved=True,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('checkpoint','extracted','old','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.checkpoint,a.extracted,a.old,a.output)
