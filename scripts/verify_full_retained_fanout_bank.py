"""Independently replay every full-space conditional cell code from Boolean truth.

Rebuild scalar GF2 geometry,not the constructor's bilinear lookup. A canonical
affine remainder is determined by its values on Gaussian pivot rows and the
stored projection rows. This verifies millions of codes without a huge truth
matrix. Algebraic generator coverage proves no omitted cubic component.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def echelon(vectors):
    basis={}
    for value in vectors:
        v=int(value)
        while v:
            p=v.bit_length()-1
            if p not in basis:basis[p]=v;break
            v^=basis[p]
    return basis


def remainder(value,basis):
    for p in sorted(basis,reverse=True):
        if value>>p&1:value^=basis[p]
    return value


def column(bits):return sum(int(v)<<j for j,v in enumerate(bits))


def inverse_mod2(matrix):
    n=len(matrix);rows=[column(row)|(1<<(n+i))for i,row in enumerate(matrix)]
    for i in range(n):
        hit=next((j for j in range(i,n)if rows[j]>>i&1),None)
        if hit is None:raise ValueError('singular Gaussian affine minor')
        rows[i],rows[hit]=rows[hit],rows[i]
        for j in range(n):
            if j!=i and rows[j]>>i&1:rows[j]^=rows[i]
    out=np.asarray([[(row>>(n+j))&1 for j in range(n)]for row in rows],dtype=np.int64)
    if not np.array_equal(out@matrix%2,np.eye(n,dtype=np.int64)):raise ValueError('independent GF2 inverse failed')
    return out


class CanonicalProjection:
    def __init__(self,A,pivots):
        affine=echelon(column(A[:,j])for j in range(A.shape[1]));G=sorted(affine)
        if len(G)!=A.shape[1]:raise ValueError('affine source rank mismatch')
        self.rank=len(pivots);self.dimension=len(G);self.rows=[*pivots,*G];self.words=(self.rank+63)//64
        R=A[pivots]@inverse_mod2(A[G])%2
        masks=np.asarray([[(column(R[:,j])>>(64*k))&((1<<64)-1)for k in range(self.words)]for j in range(len(G))],dtype=np.uint64)
        self.tables=np.zeros(((len(G)+7)//8,256,self.words),dtype=np.uint64)
        for block in range(len(self.tables)):
            for value in range(1,256):
                bit=(value&-value).bit_length()-1;self.tables[block,value]=self.tables[block,value^(1<<bit)]
                if block*8+bit<len(G):self.tables[block,value]^=masks[block*8+bit]
        self.selected_mask=np.asarray([((1<<min(64,len(self.rows)-64*k))-1)for k in range((len(self.rows)+63)//64)],dtype=np.uint64)
    def pack(self,values):
        raw=np.packbits(np.asarray(values,dtype=np.uint8).T,axis=1,bitorder='little')
        padded=np.zeros((len(raw),8*len(self.selected_mask)),dtype=np.uint8);padded[:,:raw.shape[1]]=raw
        return padded.view(np.uint64)
    def encode(self,raw):
        out=raw[:,:self.words].copy();shift=self.rank%64;at=self.rank//64
        controls=raw[:,at]>>np.uint64(shift)
        if shift+self.dimension>64:controls=controls|(raw[:,at+1]<<np.uint64(64-shift))
        controls&=np.uint64((1<<self.dimension)-1)
        if shift:out[:,-1]&=np.uint64((1<<shift)-1)
        for j,table in enumerate(self.tables):out^=table[((controls>>np.uint64(j*8))&255).astype(np.int64)]
        return out


def run(source,problem,bank_path,output):
    started=time.monotonic();data=json.loads(source.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];pm=json.loads(str(f['metadata']))
    with np.load(bank_path,allow_pickle=False)as f:q=f['quotients'];desc=f['descriptors'];roots=f['root_forms'];forms=f['seed_forms'];free=f['free_scalar_forms'];meta=json.loads(str(f['metadata']))
    digest=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
    if meta['source_sha256']!=digest(source)or meta['problem_sha256']!=digest(problem)or pm['source_sha256']!=digest(source):raise ValueError('independent source binding failed')
    expected=np.asarray([[1,*(int(w)>>j&1 for j in range(data['inputs']))]for w in data['input_words']],dtype=np.int64)
    if not np.array_equal(A,expected):raise ValueError('source care matrix differs from literal arithmetic words')
    rv=A@roots.T;S=A@forms.T
    if np.any((rv!=0)&(rv!=1))or np.any((S<0)|(S>3)):raise ValueError('independent Boolean-root/teacher ranges failed')
    u=S//2;affine=echelon(column(A[:,j])for j in range(A.shape[1]));X=[column(A[:,j])for j in range(1,A.shape[1])]
    generators=[remainder(a&b,affine)for a,b in combinations(X,2)]
    generators.extend(remainder(column(u[:,j])&x,affine)for j in range(u.shape[1])for x in X)
    full=echelon(generators);P=sorted(full)
    if P!=meta['projection_pivots']or len(P)!=meta['full_affine_quotient_rank']:
        raise ValueError('independent full cubic quotient differs')
    projected=echelon(sum((row>>p&1)<<i for i,p in enumerate(P))for row in full.values())
    if len(projected)!=len(full):raise ValueError('full function projection not injective')
    coder=CanonicalProjection(A,P);packed_roots=coder.pack(rv[coder.rows]);packed_u=coder.pack(u[coder.rows]);checked=0;freechecked=0
    for start in range(0,len(q),8192):
        stop=min(start+8192,len(q));d=desc[start:stop];computed=np.zeros((len(d),q.shape[1]),dtype=np.uint64)
        active=np.flatnonzero(d[:,0]<len(forms));free_at=np.flatnonzero(d[:,0]==len(forms))
        if np.any((d[:,0]<0)|(d[:,0]>len(forms))):raise ValueError('invalid conditional control index')
        if len(active):
            rows=d[active];ctrl,a,b,flip=rows.T
            if np.any((a<0)|(a>=len(roots))|(b<-1)|(b>=len(roots))|((flip!=0)&(flip!=1))):raise ValueError('invalid conditional root descriptor')
            x=packed_roots[a].copy();x[flip.astype(bool)]^=coder.selected_mask;g=packed_u[ctrl];v=g&x
            maj=np.flatnonzero(b>=0)
            if len(maj):
                z=packed_roots[b[maj]];v[maj]^=(g[maj]&z)^(x[maj]&z)
            computed[active]=coder.encode(v)
        for at in range(0,len(free_at),256):
            ids=free_at[at:at+256];index=d[ids,1]
            if np.any((index<0)|(index>=len(free))):raise ValueError('invalid free scalar witness index')
            values=A@free[index].T
            if np.any((values<0)|(values>3)):raise ValueError('independent free scalar range failed')
            computed[ids]=coder.encode(coder.pack((values//2)[coder.rows]));freechecked+=len(ids)
        if not np.array_equal(computed,q[start:stop]):raise ValueError('a conditional-cell code differs from independently reconstructed Boolean truth')
        checked+=len(d)
    result=dict(format='cryptoqubo.independent-full-fanout-bank-replay.v1',status='all_function_codes_and_complete_cubic_projection_independently_verified',
        source_sha256=digest(source),problem_sha256=digest(problem),bank_sha256=digest(bank_path),functions_checked=checked,
        free_scalar_full_care_ranges_checked=freechecked,quotient_rank=len(full),projection_injective=True,
        full_Boolean_root_and_retained_teacher_ranges_checked=True,no_constructor_or_bilinear_lookup_called=True,
        joint_higher_order_cancellation_preserved=True,not_a_general_QUBO_infeasibility_certificate=True,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print({k:result[k]for k in('status','functions_checked','quotient_rank','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','bank-path','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.problem,a.bank_path,a.output)
