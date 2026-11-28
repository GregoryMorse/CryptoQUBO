"""Verified scalar-cell bank and necessary moment filters for a2+1exchange.

One coupled0..7counter costs two states;one affine0..3cell costs one.
Their combined output parity can replace four or more old carry states.
Every bank function is freshly reconstructed from its integer-affine Boolean
roots. Valid quadratic moment checks filter counters without losing a match:
both an old target and a scalar-cell output are quadratic on the care.
This is not a Sidon/circuit restriction and the final match uses full truth.
"""
from pathlib import Path
import hashlib,json
import numpy as np
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from itertools import combinations


def quadratic_remainder_basis(A):
    affine=BinarySpan(bit_column(A[:,j])for j in range(A.shape[1]))
    columns=[bit_column(A[:,j])for j in range(1,A.shape[1])]
    span=BinarySpan(affine.reduce(columns[i]&columns[j])[0]for i,j in combinations(range(len(columns)),2))
    return [(1<<p,v[0])for p,v in sorted(span.basis.items(),reverse=True)]


def full_quadratic_remainder(q,basis):
    for pivot,row in basis:
        if q&pivot:q^=row
    return q


def verify_scalar_bank(A,reducer,packed,forms,indices,kinds):
    n=A.shape[1]-1;forms=np.asarray(forms,dtype=np.int64);indices=np.asarray(indices,dtype=np.int64);kinds=np.asarray(kinds,dtype=np.int64)
    if (forms.ndim!=2 or forms.shape[1]!=n+1 or len(forms)>2048 or indices.shape!=(len(packed),3)
            or len(kinds)!=len(packed)or packed.dtype!=np.uint64 or packed.shape[1]!=reducer.chunks
            or np.any((kinds!=0)&(kinds!=1))):raise ValueError('bounded aligned scalar-cell bank required')
    truth=A@forms.T
    if np.any((truth!=0)&(truth!=1)):raise ValueError('scalar bank root is not Boolean on complete actual care')
    raw=np.packbits(truth.T.astype(np.uint8),axis=1,bitorder='little')
    padded=np.zeros((len(forms),8*reducer.chunks),dtype=np.uint8);padded[:,:raw.shape[1]]=raw;roots=padded.view(np.uint64)
    if (np.any(indices[:,:2]<0)or np.any(indices[:,:2]>=len(forms))
            or np.any(indices[kinds==1,2]<0)or np.any(indices[kinds==1,2]>=len(forms))
            or np.any(indices[kinds==0,2]!=-1)):
        raise ValueError('scalar bank has invalid count-gate root indices')
    for start in range(0,len(packed),4096):
        ids=indices[start:start+4096];kind=kinds[start:start+4096]
        values=roots[ids[:,0]]&roots[ids[:,1]];active=np.flatnonzero(kind==1)
        if len(active):
            a=roots[ids[active,0]];b=roots[ids[active,1]];c=roots[ids[active,2]]
            values[active]^=(a&c)^(b&c)
        if not np.array_equal(reducer.reduce_packed(values),packed[start:start+4096]):
            raise ValueError('scalar bank function differs from freshly reconstructed whole-care graph')
    return dict(functions=len(packed),Boolean_affine_roots=len(forms),all_scalar_functions_freshly_replayed=True)


def verify_mixed_phase(A,N,minor,old,counter,scalar,mask):
    selected=np.asarray([mask>>j&1 for j in range(old.shape[1])],dtype=np.int64)
    if int(selected.sum())<4:raise ValueError('a three-state mixed cell must replace4+old states')
    S=A@np.asarray(counter,dtype=np.int64);T=A@np.asarray(scalar,dtype=np.int64)
    if np.any((S<0)|(S>7))or np.any((T<0)|(T>3)):raise ValueError('mixed cell leaves the complete count domain')
    parity=((S//2)&1)^((S//4)&1)^(T//2);residual=parity^(old@selected%2);phase=N@residual[minor]%2
    if not np.array_equal(A@phase%2,residual):raise ValueError('mixed cell fails actual whole-care output parity')
    return phase


class MixedCounterScalar:
    def __init__(self,A,N,minor,old,reducer,wanted,bank_path,moment_path,problem_sha256,*,export_only=False):
        self.A=A;self.N=N;self.minor=minor;self.old=old
        with np.load(bank_path,allow_pickle=False)as f:
            packed=f['quotients'];self.forms=f['root_forms'];self.indices=f['root_indices'];kinds=f['kinds']
        audit=verify_scalar_bank(A,reducer,packed,self.forms,self.indices,kinds)
        self.lookup={int.from_bytes(row.tobytes(),'little'):j for j,row in enumerate(packed)}
        self.targets=sorted(((int.from_bytes(key,'little'),mask)for key,mask in wanted.items()if mask.bit_count()>=4),key=lambda v:-v[1].bit_count())
        self.seen=set();self.checks=[];self.exact_basis=quadratic_remainder_basis(A);self.counter_forms={};self.export_only=export_only
        with np.load(moment_path,allow_pickle=False)as f:
            meta=json.loads(str(f['metadata']));indices=f['dual_indices'];offsets=f['dual_offsets']
            if meta.get('root_problem_sha256')!=problem_sha256 or not np.array_equal(f['A'],A):
                raise ValueError('quadratic moment checks are for a different actual care')
        for j in np.argsort(np.diff(offsets))[:32]:
            rows=np.asarray(indices[int(offsets[j]):int(offsets[j+1])],dtype=np.int64)
            if (not len(rows)or len(set(map(int,rows)))!=len(rows)or np.any(rows<0)or np.any(rows>=len(A))
                    or np.any((A[rows].T@A[rows])%2)):
                raise ValueError('moment filter does not cancel every affine and quadratic monomial')
            self.checks.append(rows)
        self.stats=dict(scalar_bank_sha256=hashlib.sha256(Path(bank_path).read_bytes()).hexdigest(),scalar_bank_audit=audit,
            necessary_quadratic_moment_checks=len(self.checks),mixed_old_target_classes=len(self.targets),
            filter_passed_candidate_checks=0,filter_rejected_candidate_checks=0,mixed_exact_complement_checks=0,
            distinct_filtered_counter_function_classes=0,exact_quadratic_quotient_rank=len(self.exact_basis),
            distinct_counter_classes_rejected_by_full_quadratic_filter=0,distinct_counter_classes_inside_full_quadratic_space=0,
            scalar_lookup_skipped_export_only=export_only)

    def keep(self,values):
        mask=np.ones(values.shape[1],dtype=bool)
        for rows in self.checks:
            mask&=(values[rows].sum(axis=0)%2)==0
            if not mask.any():break
        self.stats['filter_passed_candidate_checks']+=int(mask.sum());self.stats['filter_rejected_candidate_checks']+=int((~mask).sum())
        return np.flatnonzero(mask)

    def find(self,row,make_form):
        q=int.from_bytes(row.tobytes(),'little')
        if q in self.seen:return None
        self.seen.add(q);self.stats['distinct_filtered_counter_function_classes']=len(self.seen)
        if full_quadratic_remainder(q,self.exact_basis):
            self.stats['distinct_counter_classes_rejected_by_full_quadratic_filter']+=1;return None
        self.stats['distinct_counter_classes_inside_full_quadratic_space']+=1
        self.counter_forms[q]=make_form()
        if self.export_only:return None
        for target,mask in self.targets:
            self.stats['mixed_exact_complement_checks']+=1;at=self.lookup.get(q^target)
            if at is None:continue
            ids=[int(j)for j in self.indices[at]if j>=0];scalar=self.forms[ids].astype(np.int64).sum(axis=0);counter=make_form()
            phase=verify_mixed_phase(self.A,self.N,self.minor,self.old,counter,scalar,mask)
            return dict(status='verified_mixed_counter_scalar_exchange_REQUIRES_native_compilation',
                coupled_counter_form=list(map(int,counter)),scalar_count_form=list(map(int,scalar)),
                scalar_bank_index=int(at),selected_old_outputs=[j for j in range(self.old.shape[1])if mask>>j&1],
                physical_affine_phase=list(map(int,phase)),outputs=self.old.shape[1]-mask.bit_count()+3,
                strict_new_output_saving=mask.bit_count()-3,all_actual_care_count_range_and_output_parity_checked=True)
        return None

    def export(self,path,metadata):
        path=Path(path)
        if path.exists():raise ValueError('fresh immutable counter-bank output required')
        items=list(self.counter_forms.items());chunks=(len(self.A)+63)//64
        pack=lambda q:[(q>>(64*j))&((1<<64)-1)for j in range(chunks)]
        meta=dict(format='cryptoqubo.filtered-counter-technology-bank.v1',**metadata,
                  functions=len(items),full_quadratic_quotient_rank=len(self.exact_basis),statistics=self.stats,
                  public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
        path.parent.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(path,quotients=np.asarray([pack(q)for q,_ in items],dtype=np.uint64).reshape(-1,chunks),
            count_forms=np.asarray([f for _,f in items],dtype=np.int64).reshape(-1,self.A.shape[1]),
            targets=np.asarray([pack(q)for q,_ in self.targets],dtype=np.uint64).reshape(-1,chunks),
            subset_masks=np.asarray([mask for _,mask in self.targets],dtype=np.uint16),metadata=np.asarray(json.dumps(meta)))
        return dict(path=path.as_posix(),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),functions=len(items))
