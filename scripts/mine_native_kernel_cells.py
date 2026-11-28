"""Mine globally nonnegative low-support cells in a verified native zero space.

Single reduced-basis rows and small two-row combinations are proposals,not
an exhaustive search over all nonnegative quadratic cells. Every accepted
cell is checked on its COMPLETE active-variable Boolean cube and every
source good/wrong row. Native inputs are already Boolean:no domain-extension
penalty and no additional physical variables are required.
"""
from pathlib import Path
from itertools import combinations
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def active_axes(q,n):
    axes={i for i,v in enumerate(q[:n])if v}
    for(i,j),v in zip(combinations(range(n),2),q[n:-1]):
        if v:axes.update((i,j))
    return tuple(sorted(axes))


def compact(q,n,axes):
    positions={pair:n+k for k,pair in enumerate(combinations(range(n),2))}
    return tuple([*(int(q[i])for i in axes),*(int(q[positions[i,j]])for i,j in combinations(axes,2)),int(q[-1])])


def mine(B,n,zeros,wrong,*,seconds=45,maximum_support=8):
    started=time.monotonic();B=np.asarray(B,dtype=np.int64);d=n*(n+1)//2+1
    if B.shape[1]!=d or n>40 or len(B)>512 or not 2<=maximum_support<=10:raise ValueError('bounded native relation mining required')
    if list(map(int,wrong))!=[int(w)^(1<<(n-1))for w in zeros]:raise ValueError('paired last-output flips required')
    _,Z=features(np.asarray(zeros,dtype=np.uint64),n);_,W=features(np.asarray(wrong,dtype=np.uint64),n)
    Z=Z.astype(np.int64);W=W.astype(np.int64)
    if np.any(Z@B.T):raise ValueError('source basis is not identically zero on the complete good graph')
    axes=[active_axes(row,n)for row in B];masks=[sum(1<<i for i in a)for a in axes]
    result=dict(status='native_cell_proposal_scan_unfinished_NOT_infeasibility',single_rows=len(B),
                maximum_active_support=maximum_support,pair_union_support_restriction=True,
                proposal_count=0,distinct_nonzero_polynomials=0,small_support_proposals=0,
                full_cube_checks=0,output_independent_pruned=0,cells=[],source_wrong_rows=len(wrong),covered_wrong_rows=[],
                no_additional_physical_variables=True,NOT_all_nonnegative_quadratics=True)
    seen=set();cube={};coverage=np.zeros(len(wrong),dtype=bool)
    def accept(q,proposal):
        result['proposal_count']+=1
        divisor=gcd(*map(int,q))
        if not divisor:return
        q=np.asarray(q,dtype=np.int64)//divisor
        first=np.flatnonzero(q)
        if q[int(first[0])]<0:q=-q
        signature=tuple(map(int,q))
        if signature in seen:return
        seen.add(signature);result['distinct_nonzero_polynomials']+=1
        a=active_axes(q,n)
        if not a or len(a)>maximum_support:return
        # Such a polynomial has identical energy on each paired wrong row,
        # hence zero there too. No cube or matrix evaluation is needed.
        if n-1 not in a:result['output_independent_pruned']+=1;return
        result['small_support_proposals']+=1
        if len(a)not in cube:cube[len(a)]=features(np.arange(1<<len(a),dtype=np.uint64),len(a))[1].astype(np.int64)
        small=compact(q,n,a);E=cube[len(a)]@np.asarray(small,dtype=np.int64);result['full_cube_checks']+=1
        if np.min(E)<0:
            if np.max(E)>0:return
            q=-q;small=tuple(-v for v in small);E=-E
        energies=W@q;covered=energies>0
        if np.any(energies<0)or np.any(Z@q):raise ValueError('native primitive/care scalar positivity mismatch')
        if not np.any(covered):return
        coverage[:]|=covered
        result['cells'].append(dict(proposal=proposal,active_axes=list(a),primitive_coefficients=list(small),
             native_coefficients=list(map(int,q)),native_maxQ=int(np.max(abs(q))),primitive_minimum=int(np.min(E)),
             primitive_cube_size=len(E),covered_wrong_rows=list(map(int,np.flatnonzero(covered)))))
    for i,row in enumerate(B):accept(row,dict(kind='single_basis_row',row=i))
    completed=True
    for i,j in combinations(range(len(B)),2):
        if time.monotonic()-started>=seconds:completed=False;break
        if(masks[i]|masks[j]).bit_count()>maximum_support:continue
        for a,b in((1,1),(1,-1),(1,2),(1,-2),(2,1),(2,-1)):
            accept(a*B[i]+b*B[j],dict(kind='two_basis_rows',rows=[i,j],weights=[a,b]))
    result.update(status='native_small_proposal_family_complete_NOT_all_cells'if completed else result['status'],
                  covered_wrong_rows=list(map(int,np.flatnonzero(coverage))),remaining_wrong_rows=list(map(int,np.flatnonzero(~coverage))),
                  seconds=time.monotonic()-started)
    if np.all(coverage):
        # Positive integer sums preserve the full Boolean nonnegativity
        # certificate. Parent once plus this sum would need a native port,
        # offset,decoder and unit-coverage audit before cache admission.
        total=np.sum(np.asarray([c['native_coefficients']for c in result['cells']],dtype=np.int64),axis=0)
        result.update(status='nonnegative_native_cover_HIT_REQUIRES_parent_and_decoder_proof',
                      coefficients=list(map(int,total)),maxQ=int(np.max(abs(total))))
    return result


def run(kernel,checkpoint,output,seconds=45,maximum_support=8):
    saved=json.loads(kernel.read_text());prior=json.loads(checkpoint.read_text())
    if output.exists()or prior['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest():raise ValueError('fresh bound-to-kernel native scan required')
    for key in('source_query','core_variables','complete_good_zero_words','complete_conditional_wrong_words'):
        if saved[key]!=prior[key]:raise ValueError('native chart changed')
    result=mine(saved['basis'],saved['core_variables'],saved['complete_good_zero_words'],saved['complete_conditional_wrong_words'],seconds=seconds,maximum_support=maximum_support)
    result.update(format='cryptoqubo.native-kernel-small-cell-mining.v1',kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),
                  checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),source_query=saved['source_query'],
                  public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(result['status'],'cells',len(result['cells']),'covered',len(result['covered_wrong_rows']),'proposals',result['proposal_count'],flush=True)


def control(output):
    AND=[0,0,3,1,-2,-2,0]
    positive=mine([AND],3,[0,1,2,7],[4,5,6,3],seconds=2,maximum_support=3)
    XOR=[[1,0,0,-1,-1,0,0],[0,1,0,-1,0,-1,0],[0,0,1,0,-1,-1,0]]
    negative=mine(XOR,3,[0,3,5,6],[4,7,1,2],seconds=2,maximum_support=3)
    if positive.get('maxQ')!=3 or negative['cells']:raise ValueError('native cell AND/XOR controls failed')
    atomic_json(output,dict(status='native_small_cell_controls_passed',positive=positive,negative=negative))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--kernel',type=Path);p.add_argument('--checkpoint',type=Path);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--maximum-support',type=int,default=8);p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif a.kernel and a.checkpoint:run(a.kernel,a.checkpoint,a.output,a.seconds,a.maximum_support)
    else:p.error('kernel and source checkpoint or control required')
