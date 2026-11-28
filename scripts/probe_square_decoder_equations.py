"""Try exact joint input/output decoder changes without changing square QUBOs.

Normalize the first old auxiliary's input weight to one. This loses no decoder
in the family where every auxiliary becomes a nonzero input digit: input
scaling by t is compensated by output scaling by t^2. All original output
coordinates remain on the output side. Other partitions/QUBOs remain open.
"""
from pathlib import Path
from itertools import product
import argparse, hashlib, json, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0,str(ROOT))
from compiler.square_decoder_equations import square_equations, screen, solve_linear
from scripts.rechart_square_auxiliary_signs import source_zeros, gauge
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json, score


def run(catalog, output, moduli, degree=3):
    if output.exists(): raise ValueError('fresh immutable output required')
    started=time.monotonic(); cache=load_modular_cache(catalog); records=[]
    for p in moduli:
        began=time.monotonic(); entry=cache[p,-1,True]
        if not entry[7]: raise ValueError('source auxiliary required')
        zeros,bits,oldx,flat=source_zeros(entry,p)
        nx=len(entry[2]); ny=len(entry[4]); na=len(entry[7]); n=nx+ny+na
        normalized=nx+ny
        unknown_axes=[*range(nx),*range(normalized+1,n)]
        input_axes=[*range(nx),*range(normalized,n)]
        output_axes=list(range(nx,nx+ny))
        G=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,unknown_axes]])
        B=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,output_axes]])
        E,H=square_equations(G,bits[:,normalized],B,p)
        answer=screen(E,G.shape[1],p,degree=degree,
                      required_nonzero_axes=range(1,G.shape[1]))
        hits=[]; surviving_inputs=0; output_enumeration_complete=True
        for candidate in answer.get('candidates',[]):
            alpha=np.asarray(candidate,dtype=np.int64)
            # All physical bits must really be used by their arithmetic port.
            if np.any(alpha[1:]==0): continue
            values=(bits[:,normalized]+G@alpha)%p
            if set(map(int,values))!=set(range(p)): continue
            surviving_inputs+=1
            solution=solve_linear(B,values*values%p,p)
            if solution is None: raise ValueError('polynomial candidate has no output decoder')
            beta,N=solution
            if p**N.shape[1]>4096:
                output_enumeration_complete=False
                choices=[(0,)*N.shape[1]]
            else: choices=product(range(p),repeat=N.shape[1])
            for choice in choices:
                output_weights=(beta+N@np.asarray(choice,dtype=np.int64))%p
                if np.any(output_weights[1:]==0): continue
                left_weights=np.asarray([*alpha[1:1+nx],1,*alpha[1+nx:]],dtype=np.int64)
                if np.any((values*values-B@output_weights)%p):
                    raise ValueError('changed decoder failed complete zero semantics')
                # A source zero with new x=0 also has new y=0, so literal flips
                # on this word remove BOTH affine offsets exactly.
                zero_at=int(np.flatnonzero(values==0)[0]); order=(*input_axes,*output_axes)
                flip=list(map(int,bits[zero_at,list(order)])); mask=sum(v<<i for i,v in enumerate(flip))
                L=[int((1-2*f)*w)%p for f,w in zip(flip,left_weights)]
                Y=[int((1-2*f)*w)%p for f,w in zip(flip[len(input_axes):],output_weights[1:])]
                if((int(alpha[0])+sum(int(f)*int(w) for f,w in zip(flip,left_weights)))%p
                   or(int(output_weights[0])+sum(int(f)*int(w) for f,w in zip(flip[len(input_axes):],output_weights[1:])))%p):
                    raise ValueError('joint affine gauge did not become zero-offset')
                q=gauge(permute_qubo_coordinates(flat,order),flip)
                mapped=sorted(sum((w>>old&1)<<new for new,old in enumerate(order))^mask for w in zeros)
                if len(hits)<32:
                    hits.append(dict(modulus=p,mode='square',target=-1,left_basis=L,right_basis=Y,
                        variables=n,auxiliary_bits=0,coefficients=list(map(int,q)),score=list(score(q)),
                        expected_raw_zero_words=mapped,source_axis_order=list(order),literal_flip_mask=mask,
                        affine_input_before_gauge=[int(alpha[0]),*map(int,left_weights)],
                        affine_output_before_gauge=list(map(int,output_weights))))
        records.append(dict(modulus=p,source_variables=n,source_auxiliaries=na,
            source_complete_zero_words=zeros,source_original_input_coverage=len(set(map(int,oldx))),
            source_full_cube_assignments=1<<n,source_cube_integer_verified=True,
            normalized_auxiliary_axis=normalized,input_unknown_axes=unknown_axes,
            output_axes=output_axes,output_annihilator=H.tolist(),equations=E.tolist(),
            algebra=answer,full_coverage_nonzero_input_candidates=surviving_inputs,
            output_enumeration_complete=output_enumeration_complete,zero_auxiliary_recharts=hits,
            seconds=time.monotonic()-began,
            scope='Fixed complete source zero set, old input+ALL old auxiliaries as input, old output as output; arbitrary affine weights on both ports; all digits nonzero. Not other partitions, zero sets or energy polynomials.'))
        atomic_json(output,dict(status='square_joint_decoder_screen_in_progress',records=records))
        print(p,answer['status'],answer.get('affine_parameter_dimension'),len(hits),time.monotonic()-began,flush=True)
    report=dict(format='cryptoqubo.square-joint-decoder-equations.v1',
        status='square_joint_decoder_screen_complete',catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        records=records,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        solver_used=False,coefficient_search_used=False,seconds=time.monotonic()-started)
    atomic_json(output,report)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'): parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--moduli',default='29,31,37')
    parser.add_argument('--degree',type=int,default=3)
    args=parser.parse_args()
    run(args.catalog,args.output,tuple(map(int,args.moduli.split(','))),args.degree)
