"""Construct coupled count cells from short known counts plus one free root.

This is a bounded,explicit construction grammar,not a full QUBO search:
S = constant + sum of<=4distinct signed existing count forms + beta*Boolean-root,
with beta in{-4..4}. Only full-care0..7counts are considered. The two
output bits jointly replace3+old carry outputs,up to physical affine phase.
All returned matches are freshly integer-checked on the complete care.
"""
from itertools import combinations,product
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.search_coupled_counter_carry_exchange import verify_counter_point
from scripts.polish_streaming_fixed_leaf import atomic_json


class PackedAffineReducer:
    def __init__(self,A):
        self.rows=len(A);self.chunks=(len(A)+63)//64
        span=BinarySpan(bit_column(A[:,j])for j in range(A.shape[1]))
        self.basis=[(p,np.asarray([(int(v[0])>>(64*j))&((1<<64)-1)for j in range(self.chunks)],dtype=np.uint64))
                    for p,v in sorted(span.basis.items(),reverse=True)]

    def reduce(self,values):
        values=np.asarray(values,dtype=np.uint8)
        if values.ndim!=2 or len(values)!=self.rows:raise ValueError('entire care truth columns required')
        packed=np.packbits(values.T,axis=1,bitorder='little')
        padded=np.zeros((len(packed),8*self.chunks),dtype=np.uint8);padded[:,:packed.shape[1]]=packed
        return self.reduce_packed(padded.view(np.uint64))

    def reduce_packed(self,packed):
        if packed.dtype!=np.uint64 or packed.ndim!=2 or packed.shape[1]!=self.chunks:raise ValueError('aligned full-care packed truth rows required')
        result=packed.copy()
        for pivot,row in self.basis:
            mask=((result[:,pivot//64]>>np.uint64(pivot%64))&np.uint64(1)).astype(bool)
            result[mask]^=row
        return result


def paired_counter_phase(A,N,minor,old,forms,mask):
    selected=np.asarray([mask>>j&1 for j in range(old.shape[1])],dtype=np.int64)
    if len(forms)!=2 or int(selected.sum())<5:raise ValueError('two complete counters replacing5+old states required')
    parity=np.zeros(len(A),dtype=np.int64)
    for form in forms:
        S=A@np.asarray(form,dtype=np.int64)
        if np.any((S<0)|(S>7)):raise ValueError('paired counter leaves the actual care range')
        parity^=((S//2)&1)^((S//4)&1)
    residual=parity^(old@selected%2);phase=N@residual[minor]%2
    if not np.array_equal(A@phase%2,residual):raise ValueError('paired counter parity does not match the old subset')
    return phase


def run(source,problem,roots,carry,output,*,seconds=70,minimum_terms=1,maximum_terms=3,paired=False,maximum_cosets=150000,scalar_bank=None,moment_problem=None,emit_mixed_bank=None,export_mixed_only=False):
    started=time.monotonic()
    if not 10<=seconds<=100:raise ValueError('bounded short-count construction required')
    if not 1<=minimum_terms<=maximum_terms<=4:raise ValueError('reviewed1..4distinct signed old count terms required')
    if not 1000<=maximum_cosets<=1000000:raise ValueError('bounded paired-function dictionary required')
    if export_mixed_only and(emit_mixed_bank is None or scalar_bank is None):raise ValueError('export-only mode must produce a bound filtered counter bank')
    data=json.loads(source.read_text());pool=json.loads(roots.read_text());known=json.loads(carry.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];C=f['C'];N=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    digest=hashlib.sha256(problem.read_bytes()).hexdigest()
    if (meta['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or pool['source_problem_sha256']!=digest
            or data['source_parent_carry_sha256']!=known['parent_carry_sha256']or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))):
        raise ValueError('matching immutable parent care,teacher,and root pool required')
    old_forms=[];truth=[]
    for cell in known['cells']:
        coeff=np.asarray([sum(c for c,_ in cell['forms']),*(sum(row[j]for _,row in cell['forms'])for j in range(A.shape[1]-1))],dtype=np.int64)
        S=A@coeff
        if np.any((S<0)|(S>3)):raise ValueError('old count is not0..3')
        old_forms.append(coeff);truth.append(S//2)
    old=np.asarray(truth,dtype=np.int64).T;K=old.shape[1];root_forms=np.asarray(pool['root_coefficients'],dtype=np.int64)
    root_truth=A@root_forms.T
    if np.any((root_truth!=0)&(root_truth!=1)):raise ValueError('root is not Boolean on the entire actual care')
    reducer=PackedAffineReducer(A);targets=[];masks=[]
    for mask in range(1,1<<K):
        if mask.bit_count()>=3:
            targets.append(old@np.asarray([mask>>j&1 for j in range(K)],dtype=np.int64)%2);masks.append(mask)
    wanted={}
    for row,mask in zip(reducer.reduce(np.asarray(targets,dtype=np.uint8).T),masks):
        key=row.tobytes()
        if key not in wanted or mask.bit_count()>wanted[key].bit_count():wanted[key]=mask
    paired_targets={int.from_bytes(key,'little'):mask for key,mask in wanted.items()if mask.bit_count()>=5}
    mixed=None
    if scalar_bank is not None:
        if paired or moment_problem is None:raise ValueError('mixed mode needs a moment problem and cannot also run the paired-counter mode')
        from scripts.search_mixed_counter_scalar_exchange import MixedCounterScalar
        mixed=MixedCounterScalar(A,N,minor,old,reducer,wanted,scalar_bank,moment_problem,digest,export_only=export_mixed_only)
    bank={};pair_checks=0
    bases={}
    for size in range(minimum_terms,maximum_terms+1):
        for selected in combinations(range(K),size):
            for signs in product((1,-1),repeat=size):
                v=sum((sign*old_forms[j][1:]for j,sign in zip(selected,signs)),np.zeros(A.shape[1]-1,dtype=np.int64))
                nz=np.flatnonzero(v)
                if not len(nz):continue
                if v[nz[0]]<0:v=-v
                bases.setdefault(tuple(map(int,v)),dict(indices=selected,signs=signs))
    result=dict(format='cryptoqubo.short-count-counter-construction.v1',status='bounded_constructive_scan_no_coupled_carry_gain',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),problem_sha256=digest,roots_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
        carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),base_forms=len(bases),root_functions=len(root_forms),
        distinct_old_count_terms=[minimum_terms,maximum_terms],
        paired_counter_mode=paired,
        maximum_counter_function_cosets=maximum_cosets,
        tested_range_valid_counts=0,tested_blocks=0,complete_generated_grammar=False,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    found=False
    for base in bases:
        if time.monotonic()-started>=seconds:break
        vector=np.asarray(base,dtype=np.int64);raw_base=A[:,1:]@vector
        for beta in(0,1,-1,2,-2,4,-4,3,-3):
            R=root_truth[:,:1]if not beta else root_truth
            raw=(raw_base[:,None]+beta*R).astype(np.int16);lo=raw.min(axis=0);hi=raw.max(axis=0);possible=np.flatnonzero(hi-lo<=7)
            result['tested_blocks']+=1
            if not len(possible):continue
            for offset in range(int((-hi[possible]).min()),int((7-lo[possible]).max())+1):
                ids=possible[(lo[possible]+offset>=0)&(hi[possible]+offset<=7)]
                if not len(ids):continue
                S=raw[:,ids]+offset;h=((S//2)&1)^((S//4)&1)
                result['tested_range_valid_counts']+=len(ids)
                keep=np.arange(len(ids))if mixed is None else mixed.keep(h)
                if not len(keep):continue
                reduced=reducer.reduce(h[:,keep])
                for at,row in enumerate(reduced):
                    at=int(keep[at])
                    key=row.tobytes()
                    if mixed is not None:
                        match=mixed.find(row,lambda:np.asarray([offset,*base],dtype=np.int64)+beta*root_forms[int(ids[at])])
                        if match is not None:result.update(match);found=True;break
                    if paired:
                        q=int.from_bytes(key,'little')
                        if q and q not in bank:
                            if len(bank)>=maximum_cosets:
                                result.update(status='finite_paired_count_bank_guard_NOT_infeasibility',seconds=time.monotonic()-started,
                                    distinct_generated_counter_function_cosets=len(bank),paired_exact_complement_checks=pair_checks)
                                atomic_json(output,result);return result
                            index=int(ids[at]);literal=np.asarray([offset,*base],dtype=np.int64)+beta*root_forms[index]
                            for target,selected_mask in paired_targets.items():
                                pair_checks+=1;other=bank.get(q^target)
                                if other is None:continue
                                phase=paired_counter_phase(A,N,minor,old,[literal,other],selected_mask)
                                result.update(status='verified_paired_coupled_counter_exchange_REQUIRES_native_compilation',
                                    integer_affine_forms=[list(map(int,literal)),list(map(int,other))],
                                    selected_old_outputs=[j for j in range(K)if selected_mask>>j&1],
                                    physical_affine_phase=list(map(int,phase)),outputs=K-selected_mask.bit_count()+4,
                                    strict_new_output_saving=selected_mask.bit_count()-4,
                                    all_actual_care_count_range_and_output_parity_checked=True)
                                found=True;break
                            bank[q]=literal
                        if found:break
                    mask=wanted.get(key)
                    if mask is None:continue
                    index=int(ids[at]);coeff=np.asarray([offset,*base],dtype=np.int64)+beta*root_forms[index]
                    selected=np.asarray([mask>>j&1 for j in range(K)],dtype=np.int64);residual=h[:,at]^(old@selected%2);phase=N@residual[minor]%2
                    literal,S0,u,v=verify_counter_point(A,C,N,minor,old,(A@coeff)[minor],phase,selected)
                    if not np.array_equal(coeff,literal):raise ValueError('constructed coefficient identity differs')
                    result.update(status='verified_coupled_counter_exchange_REQUIRES_native_compilation',integer_affine_form=list(map(int,coeff)),
                        selected_old_outputs=list(map(int,np.flatnonzero(selected))),physical_affine_phase=list(map(int,phase)),
                        outputs=K-mask.bit_count()+2,strict_new_output_saving=mask.bit_count()-2,
                        construction=dict(base=bases[base],base_input_coefficients=list(base),root=index,beta=beta,offset=offset),
                        all_actual_care_count_range_and_output_parity_checked=True)
                    found=True;break
                if found or time.monotonic()-started>=seconds:break
            if found or time.monotonic()-started>=seconds:break
        if found:break
    else:result['complete_generated_grammar']=True
    result.update(seconds=time.monotonic()-started,distinct_generated_counter_function_cosets=len(bank),paired_exact_complement_checks=pair_checks)
    if mixed is not None:result['mixed_counter_scalar_search']=mixed.stats
    if emit_mixed_bank is not None:
        if mixed is None:raise ValueError('mixed mode required for counter export')
        result['exported_counter_bank']=mixed.export(emit_mixed_bank,dict(source_sha256=result['source_sha256'],problem_sha256=digest,
            carry_sha256=result['carry_sha256'],roots_sha256=result['roots_sha256'],complete_generated_grammar=result['complete_generated_grammar'],
            distinct_old_count_terms=[minimum_terms,maximum_terms]))
    atomic_json(output,result)
    print({k:result.get(k)for k in('status','tested_range_valid_counts','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','roots','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=70)
    p.add_argument('--minimum-terms',type=int,default=1);p.add_argument('--maximum-terms',type=int,default=3)
    p.add_argument('--paired',action='store_true')
    p.add_argument('--maximum-cosets',type=int,default=150000)
    p.add_argument('--scalar-bank',type=Path);p.add_argument('--moment-problem',type=Path)
    p.add_argument('--emit-mixed-bank',type=Path);p.add_argument('--export-mixed-only',action='store_true')
    a=p.parse_args();run(a.source,a.problem,a.roots,a.carry,a.output,seconds=a.seconds,minimum_terms=a.minimum_terms,maximum_terms=a.maximum_terms,paired=a.paired,maximum_cosets=a.maximum_cosets,scalar_bank=a.scalar_bank,moment_problem=a.moment_problem,emit_mixed_bank=a.emit_mixed_bank,export_mixed_only=a.export_mixed_only)
