"""Independent full legacy-energy and affine-sign enumeration audit."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json


def independent_rows(matrix,p):
    basis={};chosen=[]
    for at,raw in enumerate(matrix):
        row=[int(v)%p for v in raw]
        for pivot in sorted(basis):
            f=row[pivot]
            if f:row=[(a-f*b)%p for a,b in zip(row,basis[pivot])]
        pivot=next((i for i,v in enumerate(row)if v),None)
        if pivot is None:continue
        scale=pow(row[pivot],-1,p);basis[pivot]=[(v*scale)%p for v in row];chosen.append(at)
        if len(chosen)==matrix.shape[1]:break
    if len(chosen)!=matrix.shape[1]:raise ValueError('audit scope requires full affine column rank')
    return chosen


def run(catalog,report,output):
    began=time.monotonic();R=json.loads(report.read_text());cache=load_modular_cache(catalog)
    if R['catalog_sha256']!=hashlib.sha256(catalog.read_bytes()).hexdigest():raise ValueError('source catalogue differs')
    results=[]
    for record in R['records']:
        p=record['modulus'];e=cache[p,-1,True];nx=len(e[2]);ny=len(e[4]);na=len(e[7]);n=nx+ny+na;original=nx+ny;q=e[6];zeros=[]
        # Direct legacy coefficient order:DO NOT reuse producer's converter.
        for start in range(0,1<<n,8192):
            words=np.arange(start,min(start+8192,1<<n),dtype=np.uint64);bits=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
            E=np.full(len(words),q[-1],dtype=np.int64);at=0
            for i in range(original):E+=q[at]*bits[:,i];at+=1
            for i,j in combinations(range(original),2):E+=q[at]*bits[:,i]*bits[:,j];at+=1
            for k in range(na):
                for i in range(original):E+=q[at]*bits[:,i]*bits[:,original+k];at+=1
            for k in range(na):E+=q[at]*bits[:,original+k];at+=1
            for i,j in combinations(range(na),2):E+=q[at]*bits[:,original+i]*bits[:,original+j];at+=1
            if at!=len(q)-1 or np.min(E)<0:raise ValueError('source legacy cube check failed')
            x=bits[:,:nx]@np.asarray(e[2],dtype=np.int64)%p;y=bits[:,nx:original]@np.asarray(e[4],dtype=np.int64)%p
            if np.any((E==0)&(x*x%p!=y)):raise ValueError('source arithmetic false zero')
            zeros.extend(map(int,words[E==0]))
        if zeros!=record['source_all_zero_words']:raise ValueError('complete source zero list differs')
        bits=np.asarray([[w>>i&1 for i in range(n)]for w in zeros],dtype=np.int64);x=bits[:,:nx]@np.asarray(e[2],dtype=np.int64)%p
        if set(map(int,x))!=set(range(p)):raise ValueError('source square coverage incomplete')
        D=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,[*range(nx),*range(original,n)]]]);minor=independent_rows(D,p)
        inverse=np.asarray(sp.Matrix(D[minor].tolist()).inv_mod(p).tolist(),dtype=np.int64);nonzero=[j for j,i in enumerate(minor)if x[i]]
        valid_functions=accepted=0
        for word in range(1<<(len(nonzero)-1)):
            target=x[minor].copy()
            for at,j in enumerate(nonzero[1:]):
                if word>>at&1:target[j]=-target[j]%p
            alpha=inverse@target%p;v=D@alpha%p
            if np.any(v*v%p!=x*x%p):continue
            valid_functions+=1
            if np.all(alpha[1:]!=0)and set(map(int,v))==set(range(p)):accepted+=1
        if valid_functions!=record['valid_evaluation_functions_up_to_sign']or accepted!=len(record['zero_auxiliary_recharts']):
            raise ValueError('independent affine-sign function enumeration differs')
        results.append(dict(modulus=p,source_cube_assignments=1<<n,zero_rows=len(zeros),full_design_rank=D.shape[1],
            sign_patterns=1<<(len(nonzero)-1),exact_valid_functions_up_to_global_sign=valid_functions,complete_zero_aux_recharts=accepted))
    out=dict(status='square_sign_recharts_independently_replayed',report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),records=results,
        proof_scope='All affine input functions on old input+auxiliary columns of the fixed COMPLETE source zero charts;output unchanged. Not other QUBOs or changed zero charts.',seconds=time.monotonic()-began)
    atomic_json(output,out);print([(r['modulus'],r['complete_zero_aux_recharts'])for r in results],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','report','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.catalog,a.report,a.output)
