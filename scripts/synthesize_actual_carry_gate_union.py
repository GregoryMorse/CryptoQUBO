"""Joint ANY-output resynthesis of a specific actual carry-gate input union."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_carry_quadratic_rank import relation_coset
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.synthesize_promoted_carry_relation_cell import solve,audit_cell
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,subset,*,seconds=25,normalized=False,outputs=2,seed_codes=False,
        seed_function=170,constructive_start=False,prepare_only=False):
    started=time.monotonic();data=json.loads(source.read_text());words=data['input_words'];n=data['inputs'];N=len(words)
    if len(subset)not in(3,4) or len(set(subset))!=len(subset) or any(not 0<=j<8 for j in subset):raise ValueError('three/four actual source outputs required')
    if len(subset)!=3 and not prepare_only:raise ValueError('four-output geometry preparation only;use its own verified synthesis adapter')
    B=np.asarray([[(w>>j)&1 for j in range(n)]for w in words],dtype=np.int64);roots={};F=[];values=[];targets=[];bindings=[]
    for j in subset:
        group=data['feature_groups'][data['atoms'][j*data['outputs']]['feature']];raw=[];gate=[]
        for c,row in group['forms']:
            row=tuple(row);v=c+B@np.asarray(row,dtype=np.int64);raw.append(v)
            if np.any((v!=0)&(v!=1)):raise ValueError('actual old-input root is not Boolean on complete care')
            flip=int(v[0])
            if flip:c=1-c;row=tuple(-a for a in row);v=1-v
            key=bit_column(v)
            if key not in roots:roots[key]=len(F);F.append((int(c),row));values.append(v.astype(np.uint16))
            gate.append((roots[key],flip))
        targets.append(bit_column(sum(raw)>=2))
        bindings.append(gate)
    inputs=len(F)
    if not 3<=inputs<=9:raise ValueError('finite actual input-union width3..9 required')
    patterns=sum(v<<j for j,v in enumerate(values));observed=sorted(set(map(int,patterns)));care=sum(1<<p for p in observed)
    reps={p:int(np.flatnonzero(patterns==p)[0])for p in observed};target=0
    for column in targets:target^=column
    particular=sum((target>>reps[p]&1)<<p for p in observed)
    affine=((1<<N)-1,*(bit_column(B[:,j])for j in range(n)))
    onehot=tuple(bit_column(patterns==p)for p in observed);span=BinarySpan(onehot)
    _,_,dependencies,_=relation_coset(tuple(span.reduce(col)[0]for col in affine),0);kernel=[]
    for coefficients in dependencies:
        column=0
        for j,col in enumerate(affine):
            if coefficients>>j&1:column^=col
        local=sum((column>>reps[p]&1)<<p for p in observed)
        if bit_column([(local>>int(p))&1 for p in patterns])!=column:raise ValueError('physical phase is not a local input-union function')
        kernel.append(local)
    result=dict(format='cryptoqubo.actual-carry-union-joint-relation.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source=source.as_posix(),replaced_output_positions=subset,inputs=inputs,outputs=outputs,input_forms=F,
        actual_input_patterns=observed,complete_old_parent_care_rows=N,all_native_affine_phase_directions_included=True,
        output_representatives_NOT_fixed=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    gate_codes=[]
    for p in range(1<<inputs):
        gate_codes.append(sum(int(sum((p>>axis&1)^flip for axis,flip in gate)>=2)<<j for j,gate in enumerate(bindings)))
    result.update(actual_gate_codes=gate_codes,number_of_replaced_outputs=len(subset),actual_input_patterns_by_parent_row=[int(p)for p in patterns],
        parity_particular=particular,physical_parity_kernel=kernel,source_gate_bindings=bindings)
    if len(subset)==3:result['actual_three_gate_codes']=gate_codes
    if prepare_only:return result
    initial=None;initial_q=None
    if outputs==3 and constructive_start:
        width=inputs+3;initial_q=[0]*(width*(width+1)//2+1)
        for j,gate in enumerate(bindings):
            literal_forms=[(flip,tuple((1-2*flip)*int(i==axis)for i in range(inputs)))for axis,flip in gate]
            term=affine_count_gate_penalty(literal_forms,inputs+j,width);initial_q=[a+b for a,b in zip(initial_q,term)]
        initial=gate_codes
        if audit_cell(inputs,3,tuple(initial_q),particular,care)is None:raise ValueError('actual three-gate constructive control failed')
    elif outputs==2 and seed_codes:
        initial=[]
        for p,code in enumerate(gate_codes):
            h=seed_function>>code&1;initial.append(h|(((particular>>p&1)^h)<<1))
    def checkpoint(local):atomic_json(output.with_suffix('.progress.json'),dict(result,local_search=local))
    local=solve(inputs,outputs,particular,tuple(kernel),care,seconds=seconds,normalized=normalized,conditional=False,
        checkpoint=checkpoint,initial_codes=initial,initial_coefficients=initial_q)
    result['local_search']=local;result['status']=local['status']
    if local.get('integer_cell'):
        f=local['numeric_parity_table'];column=bit_column([(f>>int(p))&1 for p in patterns]);rem,phase=BinarySpan(affine).reduce(target^column)
        if rem:raise ValueError('integer multi-output cell lost the actual physical affine correction')
        result['global_affine_phase_correction']=[phase>>j&1 for j in range(n+1)]
        result['actual_input_patterns_by_parent_row']=[int(p)for p in patterns]
        result['status']='integer_two_output_replacement_found_REQUIRES_complete_leaf_compilation'if outputs==2 else'known_three_output_control_integer_verified'
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print(dict(status=result['status'],subset=subset,inputs=inputs,care_patterns=len(observed),phase_directions=len(kernel),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--subset',type=int,nargs=3,required=True);p.add_argument('--seconds',type=float,default=25);p.add_argument('--normalized',action='store_true')
    p.add_argument('--outputs',type=int,choices=(2,3),default=2);p.add_argument('--seed-codes',action='store_true')
    p.add_argument('--seed-function',type=int,default=170);p.add_argument('--constructive-start',action='store_true');a=p.parse_args()
    run(a.source,a.output,tuple(a.subset),seconds=a.seconds,normalized=a.normalized,outputs=a.outputs,seed_codes=a.seed_codes,
        seed_function=a.seed_function,constructive_start=a.constructive_start)
