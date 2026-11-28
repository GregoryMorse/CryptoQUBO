"""Exact one/two-output resynthesis with explicit retained-controller sharing."""
from pathlib import Path
import argparse,hashlib,json,struct,subprocess,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_cascaded_carry_cells import cascade_truth,pack_columns
from scripts.search_short_count_counter_exchanges import PackedAffineReducer
from scripts.search_mixed_counter_scalar_exchange import quadratic_remainder_basis
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_fanout(A,N,minor,carry_bits,seed_forms,root_forms,descriptors,mask,indices,free_forms=None):
    seedn=len(seed_forms);retained=[i for i in range(seedn)if not(mask>>i&1)]
    if not 0<mask<1<<seedn or len(indices)not in(1,2)or len(retained)+len(indices)>=seedn:raise ValueError('strict retained-fanout saving required')
    roots=A@root_forms.T
    if np.any((roots!=0)&(roots!=1)):raise ValueError('fanout Boolean-root care failed')
    outputs=[];terms=[];inputs=A.shape[1]-1
    for j in retained:
        form=seed_forms[j];S=A@form
        if np.any((S<0)|(S>3)):raise ValueError('retained source count outside care')
        axis=len(outputs);outputs.append(S//2);terms.append((int(form[0]),list(map(int,form[1:])),[(axis,-2)]))
    for index in indices:
        control,a,b,flip=map(int,descriptors[index])
        if control==seedn:
            if free_forms is None:raise ValueError('free scalar witness forms required')
            form=free_forms[a];S=A@form
            if np.any((S<0)|(S>3)):raise ValueError('free scalar leaves actual care')
            v_axis=len(outputs);outputs.append(S//2);terms.append((int(form[0]),list(map(int,form[1:])),[(v_axis,-2)]));continue
        if control not in retained:raise ValueError('fanout uses a deleted controller')
        u_axis=retained.index(control);u,v=cascade_truth(A,seed_forms[control],roots,a,b,bool(flip))
        if not np.array_equal(outputs[u_axis],u):raise ValueError('fanout controller was not reused exactly')
        form=root_forms[a].copy()
        if flip:form=-form;form[0]+=1
        if b>=0:form+=root_forms[b]
        v_axis=len(outputs);outputs.append(v);terms.append((int(form[0]),list(map(int,form[1:])),[(u_axis,1),(v_axis,-2)]))
    residual=np.bitwise_xor.reduce(np.asarray(outputs,dtype=np.int64),axis=0)^carry_bits;phase=N@residual[minor]%2
    if not np.array_equal(A@phase%2,residual):raise ValueError('fanout fails the full actual arithmetic carry')
    width=inputs+len(outputs);q=[0]*(width*(width+1)//2+1);equations=[]
    for c,row,axes in terms:
        full=[*row,*([0]*len(outputs))]
        for axis,value in axes:full[inputs+axis]+=value
        q=[a+b for a,b in zip(q,adjacent_root_penalty(c,full))]
        equations.append(dict(constant=c,input_coefficients=row,output_terms=axes))
    return dict(outputs=len(outputs),retained_teacher_indices=retained,selected_conditional_cells=list(indices),
        physical_affine_phase=list(map(int,phase)),integer_equation_terms=equations,integer_cell=dict(coefficients=q),
        all_actual_care_ranges_and_carry_parity_verified=True,global_nonnegativity_by_integer_adjacent_root_identities=True,
        repeated_controllers_are_shared_physical_states_NOT_duplicated=True)


def run(source,problem,bank_path,worker,output,*,seconds=110,threads=2,control=False,hash_bits=64):
    started=time.monotonic()
    if control:
        # High-word nonlinear parts cancel in the real pair. A hash-colliding
        # decoy differs only in that high word and must be rejected.
        q=np.asarray([[1,0,0,0,1],[15,0,0,0,1],[15,0,0,0,3]],dtype=np.uint64);controllers=np.asarray([4,4,4],dtype=np.uint32)
        seedq=np.asarray([[1<<i,0,0,0,0]for i in range(8)],dtype=np.uint64);meta=dict(control=True)
    else:
        data=json.loads(source.read_text())
        with np.load(bank_path,allow_pickle=False)as f:q=f['quotients'];desc=f['descriptors'];forms=f['seed_forms'];roots=f['root_forms'];free_forms=f['free_scalar_forms']if'free_scalar_forms'in f.files else None;meta=json.loads(str(f['metadata']))
        with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows'];pm=json.loads(str(f['metadata']))
        if(meta['source_sha256']!=sha(source)or meta['problem_sha256']!=sha(problem)or pm['source_sha256']!=sha(source)
                or not meta['complete_eight_control_root_gate_grammar']or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))):
            raise ValueError('complete actual source-bound conditional cells required')
        S=A@forms.T
        if np.any((S<0)|(S>3)):raise ValueError('teacher count care failed')
        reducer=PackedAffineReducer(A)
        pivots=meta.get('projection_pivots')
        if pivots is None:
            basis=quadratic_remainder_basis(A);pivots=sorted(p.bit_length()-1 for p,_ in basis)
        raw=reducer.reduce(S//2);seedq=np.zeros((len(forms),q.shape[1]),dtype=np.uint64)
        for j,p in enumerate(pivots):seedq[:,j//64]|=((raw[:,p//64]>>np.uint64(p%64))&1)<<np.uint64(j%64)
        controllers=desc[:,0].astype(np.uint32)
    if len(q)>6000000:raise ValueError('finite conditional-bank guard')
    binary=output.with_suffix('.input.bin');raw_path=output.with_suffix('.native.json');binary.parent.mkdir(parents=True,exist_ok=True)
    records=np.empty(len(q),dtype=np.dtype([('q','<u8',(q.shape[1],)),('controller','<u4')],align=False));records['q']=q;records['controller']=controllers
    with binary.open('wb')as f:f.write(struct.pack('<IIII',0x51424a44,len(q),len(seedq),q.shape[1]));records.tofile(f);np.asarray(seedq,dtype='<u8').tofile(f)
    subprocess.run([str(worker),str(binary),str(raw_path),str(seconds),str(threads),'conditional',str(hash_bits),'-'],check=True,timeout=seconds+30)
    raw=json.loads(raw_path.read_text());result=dict(format='cryptoqubo.retained-fanout-resynthesis.v1',
        status='complete_conditional_fanout_scan_no_gain'if raw['complete']else'conditional_fanout_scan_unresolved_NOT_infeasibility',
        control=control,input_sha256=sha(binary),worker_sha256=sha(worker),native_report=raw,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if not control:result.update(conditional_bank_sha256=sha(bank_path),source_sha256=sha(source),problem_sha256=sha(problem))
    if raw['found']:
        mask=raw['target_old_mask'];ids=raw['new_indices'];actual=np.bitwise_xor.reduce(q[ids],axis=0);target=np.bitwise_xor.reduce(seedq[[i for i in range(len(seedq))if mask>>i&1]],axis=0)
        if not np.array_equal(actual,target)or any(mask>>int(controllers[i])&1 for i in ids):raise ValueError('native fanout code/controller mismatch')
        result.update(status='verified_conditional_fanout_REQUIRES_native_composition')
        if not control:result.update(**verify_fanout(A,N,minor,np.asarray(data['carry_bits'],dtype=np.int64),forms,roots,desc,mask,ids,free_forms))
    if control and not raw['found']:raise ValueError('conditional fanout positive control failed')
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','bank-path'):p.add_argument('--'+name,type=Path)
    for name in('worker','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=110);p.add_argument('--threads',type=int,default=2)
    p.add_argument('--control',action='store_true');p.add_argument('--hash-bits',type=int,default=64)
    a=p.parse_args();run(a.source,a.problem,a.bank_path,a.worker,a.output,seconds=a.seconds,threads=a.threads,control=a.control,hash_bits=a.hash_bits)
