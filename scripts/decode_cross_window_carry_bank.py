"""Choose any small XOR basis from the FULL finite cross-window root bank.

All selected coordinates cost one counted radix output. Positive codewords
are replayed on the complete native care and compiled as globally nonnegative
integer-adjacent-root sums. This is not an all-width or coefficient theorem.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.sparse_coordinate_code import compact_coordinates
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.compile_conditional_promoted_carry import audit_affine_root_care
from scripts.polish_streaming_fixed_leaf import atomic_json


def compact_check_matrix(columns,target):
    """No repeated construction of huge Python row masks; ~30MB dense bits."""
    from scipy.sparse import csr_matrix
    basis,compact,rhs=compact_coordinates(columns,target);rank=len(basis);stride=(rank+7)//8
    packed=np.frombuffer(b''.join(v.to_bytes(stride,'little') for v in compact),dtype=np.uint8).reshape(len(compact),stride)
    dense=np.unpackbits(packed,axis=1,bitorder='little')[:,:rank].T
    return csr_matrix(dense,dtype=float),np.asarray([rhs>>j&1 for j in range(rank)],dtype=np.int8),rank


def materialize(bank,selected):
    root_source=Path(str(bank['root_source']));saved=json.loads(root_source.read_text());source=ROOT/saved['source']
    if hashlib.sha256(root_source.read_bytes()).hexdigest()!=str(bank['root_source_sha256']):raise ValueError('root pool source changed')
    if hashlib.sha256(source.read_bytes()).hexdigest()!=saved['source_sha256']:raise ValueError('native care source changed')
    data=json.loads(source.read_text());n=data['inputs'];words=data['input_words'];N=len(words);k=len(selected)
    if not 1<=k<=8:raise ValueError('bounded nonempty counted output set required')
    B=np.asarray([[(w>>j)&1 for j in range(n)] for w in words],dtype=np.int64);width=n+k
    affine=BinarySpan(((1<<N)-1,*(bit_column(B[:,j]) for j in range(n))));parity=0;gates=[];total=[0]*(width*(width+1)//2+1)
    for out,j in enumerate(selected):
        indices=[int(i) for i in bank['root_indices'][j] if i>=0];forms=[];evaluated=[]
        for i in indices:
            raw=bank['root_forms'][i];form=(int(raw[0]),tuple(map(int,raw[1:])));values=form[0]+B@raw[1:]
            if np.any((values!=0)&(values!=1)):raise ValueError('selected affine root is not Boolean on actual native care')
            forms.append(form);evaluated.append(values)
        majority=bool(bank['kinds'][j]);column=bit_column(sum(evaluated)>=2 if majority else sum(evaluated)==2)
        expected=int.from_bytes(bank['quotients'][j].astype('<u8').tobytes(),'little')
        if affine.reduce(column)[0]!=expected:raise ValueError('saved gate quotient disagrees with actual integer form replay')
        parity^=column;gate=dict(kind='majority' if majority else 'and',forms=forms);gates.append(gate)
        total=[a+b for a,b in zip(total,affine_count_gate_penalty(forms,n+out,width))]
    remainder,phase=affine.reduce(bit_column(data['carry_bits'])^parity)
    if remainder:raise ValueError('selected bank codeword does not implement the actual carry')
    sparse=[(w,parity>>i&1) for i,w in enumerate(words)];audit=audit_affine_root_care(tuple(total),n,k,gates,sparse)
    return dict(status='exact_root_bank_code_and_native_carry_verified_REQUIRES_full_leaf',selected=selected,integer_carry_audit=audit,
        cell_record=dict(input_axes=list(range(n)),outputs=k,affine_phase=[phase>>j&1 for j in range(n+1)],integer_cell=dict(coefficients=total),
            nonnegative_affine_root_sum=gates,balance_top_phase=True,parity_by_live_pattern=sparse))


def run(source,output,*,bound=7,seconds=55,control=False,threads=4):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    with np.load(source,allow_pickle=False) as f:bank={name:f[name] for name in f.files}
    columns=[int.from_bytes(row.astype('<u8').tobytes(),'little') for row in bank['quotients']];target=int.from_bytes(bank['target'].astype('<u8').tobytes(),'little')
    if not 1<=len(columns)<=150000 or len(set(columns))!=len(columns) or not 1<=bound<=8:raise ValueError('bounded distinct full function bank required')
    matrix,rhs,rank=compact_check_matrix(columns,target);known=list(map(int,bank['known_indices']));known_vector=np.zeros(len(columns),dtype=np.int8);known_vector[known]=1
    counts=np.rint(matrix@known_vector).astype(np.int64)
    if np.any((counts-rhs)%2):raise ValueError('known eight-output code failed complete compressed system')
    result=dict(format='cryptoqubo.full-cross-window-carry-code-decode.v1',status='running',code_bank_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        functions=len(columns),rank=rank,check_nonzeros=int(matrix.nnz),bound=bound,control=control,
        finite_bank_NOT_all_QUBOs=True,coefficient_search_NOT_used=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',threads);env.start()
        with gp.Model('full_cross_window_small_carry_code',env=env) as m:
            m.Params.OutputFlag=0;m.Params.Threads=threads;m.Params.SoftMemLimit=4;m.Params.MIPFocus=1;m.Params.Heuristics=.5
            m.Params.TimeLimit=max(.1,deadline-time.monotonic());m.Params.SolutionLimit=1
            x=m.addMVar(len(columns),vtype=gp.GRB.BINARY);wrap=m.addMVar(rank,vtype=gp.GRB.INTEGER,lb=0,ub=bound//2)
            m.addConstr(matrix@x-2*wrap==rhs.astype(float));m.addConstr(x.sum()<=bound);m.setObjective(x.sum())
            if control:
                if bound<len(known):raise ValueError('known control needs all eight counted outputs')
                x.Start=known_vector;wrap.Start=(counts-rhs)//2
            m.optimize();result.update(solver_status=int(m.Status),solutions=int(m.SolCount),solver_seconds=float(m.Runtime))
            if m.SolCount:
                values=x.X
                if np.max(np.abs(values-np.rint(values)))>1e-6:raise ValueError('noninteger selector solution')
                selected=list(map(int,np.flatnonzero(values>.5)));check=0
                for j in selected:check^=columns[j]
                if len(selected)>bound or check!=target:raise ValueError('positive code failed exact original quotient replay')
                result.update(status='verified_finite_root_code_REQUIRES_full_leaf',candidate=materialize(bank,selected))
            elif m.Status==gp.GRB.INFEASIBLE:result['status']='solver_reported_finite_full_bank_UNSAT_NOT_independent_proof'
            else:result['status']='full_bank_deadline_or_unresolved_NOT_infeasible'
    if control and not result.get('candidate'):raise ValueError('full-bank known eight-output control failed')
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k) for k in ('status','functions','rank','check_nonzeros','bound','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--bound',type=int,default=7);p.add_argument('--seconds',type=float,default=55);p.add_argument('--threads',type=int,default=4);p.add_argument('--control',action='store_true')
    a=p.parse_args();run(a.source,a.output,bound=a.bound,seconds=a.seconds,threads=a.threads,control=a.control)
