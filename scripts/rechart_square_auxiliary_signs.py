"""Try to absorb square auxiliaries using ALL affine root-sign functions.

Keep the QUBO and output radix fixed. Exhaust affine input decoders over the
prime field whose values on EVERY actual zero are +/- the old input value.
No coefficient solver is used. Positives still need full independent native
cube validation after coordinate permutation and zero-offset literal gauge.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from scripts.polish_streaming_fixed_leaf import features,atomic_json,score
from compiler.finite_field_sign_rechart import enumerate_sign_recharts


def legacy_to_flat(coefficients,original,auxiliary):
    q=list(map(int,coefficients));total=original+auxiliary
    if len(q)!=total*(total+1)//2+1:raise ValueError('legacy coefficient dimensions differ')
    linear=q[:original]+[0]*auxiliary;pairs={};at=original
    for i,j in combinations(range(original),2):pairs[i,j]=q[at];at+=1
    for k in range(auxiliary):
        for i in range(original):pairs[i,original+k]=q[at];at+=1
    linear[original:]=q[at:at+auxiliary];at+=auxiliary
    for i,j in combinations(range(auxiliary),2):pairs[original+i,original+j]=q[at];at+=1
    if at!=len(q)-1:raise ValueError('legacy coefficient cursor mismatch')
    return tuple(linear+[pairs[i,j]for i,j in combinations(range(total),2)]+[q[-1]])


def gauge(q,flip):
    n=len(flip);s=[1-2*f for f in flip];linear=list(q[:n]);pairs=list(combinations(range(n),2));constant=int(q[-1])+sum(v*f for v,f in zip(linear,flip))
    for(i,j),v in zip(pairs,q[n:-1]):
        constant+=v*flip[i]*flip[j];linear[i]+=v*flip[j];linear[j]+=v*flip[i]
    return tuple([s[i]*linear[i]for i in range(n)]+[s[i]*s[j]*v for(i,j),v in zip(pairs,q[n:-1])]+[constant])


def source_zeros(entry,p):
    L,Y=tuple(entry[2]),tuple(entry[4]);aux=len(entry[7]);n=len(L)+len(Y)+aux
    flat=legacy_to_flat(entry[6],len(L)+len(Y),aux);q=np.asarray(flat,dtype=np.int64);zeros=[]
    if n>18 or len(q)!=n*(n+1)//2+1:raise ValueError('bounded source square dimensions required')
    for start in range(0,1<<n,8192):
        words=np.arange(start,min(start+8192,1<<n),dtype=np.uint64);bits,F=features(words,n);E=F.astype(np.int64)@q
        if np.any(E<0):raise ValueError('source QUBO negative on native cube')
        x=bits[:,:len(L)].astype(np.int64)@np.asarray(L)%p;y=bits[:,len(L):len(L)+len(Y)].astype(np.int64)@np.asarray(Y)%p
        if np.any((E==0)&(x*x%p!=y)):raise ValueError('source QUBO has invalid arithmetic zero')
        zeros.extend(map(int,words[E==0]))
    bits=features(np.asarray(zeros,dtype=np.uint64),n)[0].astype(np.int64);x=bits[:,:len(L)]@np.asarray(L)%p
    if set(map(int,x))!=set(range(p)):raise ValueError('source misses a square input residue')
    return zeros,bits,x,flat


def run(catalog,output):
    if output.exists():raise ValueError('fresh source-bound rechart report required')
    started=time.monotonic();cache=load_modular_cache(catalog);records=[]
    for p in(29,31,37,41,43,47):
        entry=cache.get((p,-1,True))
        if not entry or not entry[7]:continue
        zeros,bits,x,flat=source_zeros(entry,p);nx=len(entry[2]);ny=len(entry[4]);na=len(entry[7]);n=nx+ny+na
        axes=[*range(nx),*range(nx+ny,n)];D=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,axes]])
        report=enumerate_sign_recharts(D,x,p);accepted=[]
        for c in report['candidates']:
            if c['zero_digit_columns']:continue
            alpha=np.asarray(c['coefficients'],dtype=np.int64);newx=D@alpha%p
            if set(map(int,newx))!=set(range(p)):continue
            order=(*axes,*range(nx,nx+ny));q=permute_qubo_coordinates(flat,order)
            at=int(np.flatnonzero(newx==0)[0]);flip=list(map(int,bits[at,axes]))+[0]*ny;newq=gauge(q,flip)
            weights=[int((1-2*f)*w)%p for w,f in zip(alpha[1:],flip)];Y=list(map(int,entry[4]))
            if (int(alpha[0])+sum(int(w)*f for w,f in zip(alpha[1:],flip)))%p:raise ValueError('zero-offset gauge failed')
            mask=sum(v<<i for i,v in enumerate(flip));mapped=[sum((word>>old&1)<<new for new,old in enumerate(order))^mask for word in zeros]
            accepted.append(dict(left_basis=weights,right_basis=Y,coefficients=list(map(int,newq)),all_zero_words=sorted(mapped),
                variables=n,auxiliary_bits=0,score=list(score(newq)),affine_input_before_gauge=c['coefficients'],
                source_axis_order=list(order),literal_flip_mask=mask,complete_input_coverage_from_all_original_zeros=True))
        record=dict(modulus=p,source_total_variables=n,source_auxiliaries=na,source_all_zero_words=zeros,
            source_cube_integer_verified=True,source_input_axis_design=axes,**{k:v for k,v in report.items()if k!='candidates'},
            candidate_coefficient_forms=len(report['candidates']),zero_auxiliary_recharts=accepted,
            scope='Fixed complete QUBO zero set and fixed output decoder;input affine over old input bits+auxiliaries only. NOT all squaring encodings.')
        records.append(record);atomic_json(output,dict(status='source_bound_square_sign_rechart_in_progress',catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),records=records))
    result=dict(status='source_bound_affine_square_sign_recharts_complete',catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        records=records,public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print([(r['modulus'],r['evaluation_rank'],r['valid_evaluation_functions_up_to_sign'],len(r['zero_auxiliary_recharts']))for r in records],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.catalog,a.output)
