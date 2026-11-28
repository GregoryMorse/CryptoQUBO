"""Bounded exact port-exchange search on a fixed square QUBO's complete zeros."""
from pathlib import Path
from itertools import combinations, product
import argparse, hashlib, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0,str(ROOT))
from compiler.square_decoder_equations import square_equations, screen, solve_linear
from scripts.rechart_square_auxiliary_signs import source_zeros, gauge
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json, score


def partitions(nx,ny,na,swaps=1):
    """All auxiliary allocations and up to N exchanges of old X/Y axes."""
    seen=set(); original=nx+ny
    for allocation in range(1<<na):
        for count in range(swaps+1):
            for remove in combinations(range(nx),count):
                for add in combinations(range(nx,original),count):
                    I=tuple(sorted((set(range(nx))-set(remove))|set(add)|
                        {original+j for j in range(na)if allocation>>j&1}))
                    if I in seen: continue
                    seen.add(I); O=tuple(i for i in range(original+na)if i not in I)
                    yield I,O


def fit(bits,p,I,O,degree):
    normalized=I[0]; unknown=I[1:]
    G=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,unknown]])
    B=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,O]])
    E,H=square_equations(G,bits[:,normalized],B,p)
    answer=screen(E,len(I),p,degree=degree,required_nonzero_axes=range(1,len(I)))
    found=[]; output_complete=True
    for candidate in answer.get('candidates',[]):
        alpha=np.asarray(candidate,dtype=np.int64)
        if np.any(alpha[1:]==0): continue
        x=(bits[:,normalized]+G@alpha)%p
        if set(map(int,x))!=set(range(p)): continue
        solved=solve_linear(B,x*x%p,p)
        if solved is None: raise ValueError('candidate lost output consistency')
        beta,N=solved
        if p**N.shape[1]>4096:
            output_complete=False; choices=[(0,)*N.shape[1]]
        else: choices=product(range(p),repeat=N.shape[1])
        for choice in choices:
            b=(beta+N@np.asarray(choice,dtype=np.int64))%p
            if np.any(b[1:]==0): continue
            a=np.asarray([alpha[0],1,*alpha[1:]],dtype=np.int64)
            if np.any((a[0]+bits[:,I]@a[1:])**2%p!=(B@b)%p):
                raise ValueError('exact complete-zero decoder check failed')
            found.append((a,b,x))
    summary={k:v for k,v in answer.items()if k!='candidates'}
    summary.update(candidate_count=len(answer.get('candidates',[])),
        input_axes=list(I),output_axes=list(O),normalized_input_axis=normalized,
        output_annihilator=H.tolist(),equations=E.tolist(),output_enumeration_complete=output_complete)
    return summary,found


def run(catalog,output,modulus,seconds,swaps,degree):
    if output.exists(): raise ValueError('fresh output required')
    began=time.monotonic(); p=modulus; entry=load_modular_cache(catalog)[p,-1,True]
    zeros,bits,oldx,flat=source_zeros(entry,p)
    nx=len(entry[2]);ny=len(entry[4]);na=len(entry[7]);n=nx+ny+na
    candidates=list(partitions(nx,ny,na,swaps));queries=[];hits=[]
    report=dict(format='cryptoqubo.square-port-exchange-rechart.v1',modulus=p,
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        source_variables=n,source_auxiliaries=na,source_complete_zero_words=zeros,
        source_cube_integer_verified=True,total_generated_partitions=len(candidates),
        queries=queries,zero_auxiliary_recharts=hits,public_catalog_mutated=False,
        scope='Fixed complete zero set and unchanged energy. All auxiliary allocations and at most the declared number of X/Y port exchanges; not all QUBOs or all partitions.',
        maximum_old_port_exchanges=swaps,uniform_linear_compiler_proved=False)
    for I,O in candidates:
        if time.monotonic()-began>seconds: break
        # Necessary code capacity only; no radix interval assumption.
        if (1<<len(I))<p or (1<<len(O))<(p+1)//2: continue
        query,found=fit(bits,p,I,O,degree)
        queries.append(query)
        for alpha,beta,x in found:
            order=(*I,*O);at=int(np.flatnonzero(x==0)[0])
            flip=list(map(int,bits[at,list(order)]));mask=sum(v<<i for i,v in enumerate(flip))
            L=[int((1-2*f)*w)%p for f,w in zip(flip,alpha[1:])]
            Y=[int((1-2*f)*w)%p for f,w in zip(flip[len(I):],beta[1:])]
            if((int(alpha[0])+sum(int(f)*int(w)for f,w in zip(flip,alpha[1:])))%p
               or(int(beta[0])+sum(int(f)*int(w)for f,w in zip(flip[len(I):],beta[1:])))%p):
                raise ValueError('zero-offset decoder gauge failed')
            q=gauge(permute_qubo_coordinates(flat,order),flip)
            mapped=sorted(sum((w>>old&1)<<new for new,old in enumerate(order))^mask for w in zeros)
            hits.append(dict(modulus=p,mode='square',target=-1,left_basis=L,right_basis=Y,
                variables=n,auxiliary_bits=0,coefficients=list(map(int,q)),score=list(score(q)),
                expected_raw_zero_words=mapped,source_axis_order=list(order),literal_flip_mask=mask,
                affine_input_before_gauge=list(map(int,alpha)),affine_output_before_gauge=list(map(int,beta))))
            if len(hits)>=32: break
        report.update(status='square_port_exchange_in_progress',seconds=time.monotonic()-began)
        atomic_json(output,report)
        if hits: break
    report.update(status='verified_decoder_candidates_need_independent_cube_audit'if hits
        else'bounded_port_exchange_screen_complete_NO_GLOBAL_INFEASIBILITY',
        searched_partitions=len(queries),all_generated_partitions_visited=len(queries)==len(candidates),
        seconds=time.monotonic()-began)
    atomic_json(output,report)
    print(p,report['status'],len(queries),len(hits),report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--modulus',type=int,default=29);p.add_argument('--seconds',type=float,default=120)
    p.add_argument('--swaps',type=int,default=1);p.add_argument('--degree',type=int,default=3)
    a=p.parse_args();run(a.catalog,a.output,a.modulus,a.seconds,a.swaps,a.degree)
