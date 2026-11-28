"""Rechart square leaves through automorphisms of the quadratic-residue group.

For d coprime to(p-1)/2,permute nonzero square values by y->y^d,
fixing0. Split old auxiliary bits between the two radix interfaces. The
output decoder is solved linearly over Fp;the input is exhaustively tested
for affine signed roots +/-x^d. Keep Q unchanged up to literal gauges and
permutations. Every zero and full input coverage remain mandatory.
"""
from pathlib import Path
from itertools import product
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.finite_field_sign_rechart import rref,nullspace,enumerate_sign_recharts
from scripts.rechart_square_auxiliary_signs import source_zeros,gauge
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json,score


def affine_solutions(D,target,p):
    reduced,pivots=rref(np.column_stack([D,target]),p);n=D.shape[1]
    if n in pivots:return [],True
    particular=np.zeros(n,dtype=np.int64)
    for i,j in enumerate(pivots):particular[j]=reduced[i,-1]
    N=nullspace(D,p)
    if p**N.shape[1]>4096:return [],False
    return[(particular+N@np.asarray(v,dtype=np.int64))%p for v in product(range(p),repeat=N.shape[1])],True


def run(catalog,output,controls=False):
    if output.exists():raise ValueError('fresh automorphism rechart report required')
    cache=load_modular_cache(catalog);results=[];started=time.monotonic()
    for p in((5,11,13)if controls else(29,31,37,41,43,47)):
        entry=cache[p,-1,True];zeros,bits,x,flat=source_zeros(entry,p)
        nx=len(entry[2]);ny=len(entry[4]);na=len(entry[7]);n=nx+ny+na;y=x*x%p
        record=dict(modulus=p,source_auxiliary_bits=na,source_variables=n,source_zero_count=len(zeros),queries=[],zero_auxiliary_recharts=[])
        for allocation in range(1<<na):
            I=[*range(nx),*[nx+ny+j for j in range(na)if allocation>>j&1]]
            O=[*range(nx,nx+ny),*[nx+ny+j for j in range(na)if not(allocation>>j&1)]]
            DI=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,I]]);DO=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,O]])
            for d in range(1,(p-1)//2):
                if gcd(d,(p-1)//2)!=1:continue
                target=np.asarray([pow(int(v),d,p)for v in y],dtype=np.int64)
                outputs,complete=affine_solutions(DO,target,p)
                outputs=[b for b in outputs if np.all(b[1:]!=0)]
                query=dict(auxiliary_input_mask=allocation,QR_group_exponent=d,output_solution_enumeration_complete=complete,full_nonzero_output_solutions=len(outputs))
                record['queries'].append(query)
                if not outputs:continue
                root=np.asarray([pow(int(v),d,p)for v in x],dtype=np.int64);left=enumerate_sign_recharts(DI,root,p)
                query.update(input_sign_evaluation_rank=left['evaluation_rank'],valid_input_evaluation_functions=left['valid_evaluation_functions_up_to_sign'],
                    input_coefficient_realizations_exhaustive=left['coefficient_realizations_exhaustive'])
                for c in left['candidates']:
                    if c['zero_digit_columns']:continue
                    alpha=np.asarray(c['coefficients'],dtype=np.int64);newx=DI@alpha%p
                    if set(map(int,newx))!=set(range(p)):continue
                    for beta in outputs:
                        newy=DO@beta%p
                        if np.any(newx*newx%p!=newy):raise ValueError('group rechart violated an actual source zero')
                        at=int(np.flatnonzero(newx==0)[0]);order=(*I,*O);flip=list(map(int,bits[at,list(order)]));mask=sum(v<<j for j,v in enumerate(flip))
                        q=gauge(permute_qubo_coordinates(flat,order),flip)
                        L=[int((1-2*f)*w)%p for w,f in zip(alpha[1:],flip[:len(I)])]
                        R=[int((1-2*f)*w)%p for w,f in zip(beta[1:],flip[len(I):])]
                        if((int(alpha[0])+sum(int(w)*f for w,f in zip(alpha[1:],flip)))%p
                                or(int(beta[0])+sum(int(w)*f for w,f in zip(beta[1:],flip[len(I):])))%p):raise ValueError('dual zero-offset gauge failed')
                        mapped=[sum((word>>old&1)<<new for new,old in enumerate(order))^mask for word in zeros]
                        record['zero_auxiliary_recharts'].append(dict(status='sat',mode='square',target=-1,modulus=p,left_basis=L,right_basis=R,
                            coefficients=list(map(int,q)),variables=n,auxiliary_bits=0,score=list(score(q)),expected_raw_zero_words=sorted(mapped),
                            auxiliary_input_mask=allocation,QR_group_exponent=d,source_axis_order=list(order),literal_flip_mask=mask,
                            affine_input_before_gauge=list(map(int,alpha)),affine_output_before_gauge=list(map(int,beta))))
        if controls and not record['zero_auxiliary_recharts']:raise ValueError('group rechart failed identity control')
        results.append(record);atomic_json(output,dict(status='square_group_automorphism_rechart_in_progress',records=results))
    report=dict(status='square_group_automorphism_rechart_complete',catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),records=results,
        scope='Fixed complete source QUBO zero sets,QR multiplicative-group automorphisms,disjoint original input/output coordinates,and all allocations of old auxiliaries;NOT arbitrary square encodings.',
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print([(r['modulus'],len(r['queries']),len(r['zero_auxiliary_recharts']))for r in results],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--controls',action='store_true');a=p.parse_args();run(a.catalog,a.output,a.controls)
