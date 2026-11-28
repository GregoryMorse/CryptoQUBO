"""Exact bounded rewrites with at most three new cells in a certified bank."""
import argparse
from collections import Counter
import json
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import tempfile
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bounded_next_carry_profile import certified_chart
from compiler.care_tangent_counts import certified_literal_ranges
from compiler.dyadic_tangent_lift import attach,cell_column,construct,fringe_branches,recover,stage,verify
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def join(codes,seed,target,seconds):
    if (not 1<=seconds<=100 or not 4<=len(seed)<=12 or not 0<target<len(seed)
            or len(codes)>60000 or len(set(codes))!=len(codes) or not all(c>0 for c in codes)):
        raise ValueError('bounded exact replacement input required')
    mask_count=len(set(seed))
    if mask_count!=len(seed) or any(not 0<=i<len(codes) for i in seed):raise ValueError('invalid incumbent')
    d=max(1,(max(codes).bit_length()+63)//64)
    lines=[f'{len(codes)} {d} {len(seed)} {target} {seconds}']
    lines.extend(' '.join(str((x>>(i*64))&((1<<64)-1)) for i in range(d)) for x in codes)
    lines.append(' '.join(map(str,seed)))
    with tempfile.TemporaryDirectory(prefix='exact-carry-window-') as work:
        exe=Path(work)/'exact_carry_window.exe'
        subprocess.run(['g++','-std=c++17','-O3','-o',str(exe),
                        str(ROOT/'compiler'/'affine_window_join.cpp')],check=True,timeout=18,capture_output=True)
        child=subprocess.run([str(exe)],input='\n'.join(lines)+'\n',text=True,check=True,
                             timeout=seconds+8,capture_output=True)
    evidence=child.stdout.splitlines()
    label,result,step,work,confirm,removed,*added=evidence[-1].split()
    removed=int(removed); added=tuple(map(int,added))
    if label!='RESULT' or removed>>len(seed) or len(set(added))!=len(added) or set(added)&set(seed):
        raise ValueError('bad exact exchange protocol')
    kept=tuple(v for i,v in enumerate(seed) if not removed>>i&1)
    out=kept+added
    a=b=0
    for i in out:a^=codes[i]
    for i in seed:b^=codes[i]
    if a!=b or len(added)>3 or len(out)>len(seed):raise AssertionError('native candidate did not replay')
    return out,dict(status=f'native_exchange_{result}',phase=step,iterations=int(work),
        exact_checks=int(confirm),removed_incumbent_mask=removed,added_indices=list(added),
        completed_native_phases=evidence[:-1],complete_up_to_three_new_cells=result=='complete',
        complete_target_scope_if_no_match=result=='complete' and len(out)>target,
        requested_maximum_cells=target)


def run(source,output,seconds,target):
    if output.exists():raise ValueError('new report required')
    raw=json.loads(source.read_bytes()); prior=raw['best']['certificate']
    parent=prior['affine_port_lift']['parent']; M=parent['modulus']; spec=prior['affine_port_lift']['spec']
    seeds=tuple(map(tuple,spec['cells'])); clauses=list(range(parent['variables']))
    c=dict(certified_chart(parent),modulus=M); r=M.bit_length()-1
    graphs,diag=fringe_branches(c,[stage(c,1<<s) for s in range((r+1)//2,r)])
    if len(graphs)!=1:raise ValueError('fixed exactly quotiented frontier target required')
    g=graphs[0]; ordinary=g['ordinary']; S=g['span']
    ranges,stats=certified_literal_ranges(ordinary,seconds=18,maximum_fives=25000)
    g['range_cells']=ranges
    pair={k:S.reduce(cell_column(k,ordinary))[0] for k in combinations(clauses,2)}
    def signature(cell):
        value=0
        for p in combinations(cell,2):value^=pair[p]
        return value
    bank={}
    # Keep exact source representatives when a quotient alias occurs;
    # replacement count depends on knowing the original incumbent set.
    for cell in (*seeds,*pair,*combinations(clauses,3),*ranges):
        if len(cell)>3 and cell not in ranges:raise ValueError('incumbent count not in exact bank')
        value=signature(cell)
        if value:bank.setdefault(value,cell)
    se=tuple(signature(v) for v in seeds)
    if len(set(se))!=len(se) or any(not x for x in se):raise ValueError('duplicate or zero seed')
    parity=0
    for x in se:parity^=x
    if parity!=g['residue']:raise ValueError('incumbent carry changed')
    span=BinarySpan(tuple(pair.values())); C=BinarySpan(tuple(x for x,_ in span.basis.values()))
    index={v:i for i,v in enumerate(bank)}; cells=tuple(bank.values())
    coords=[C.reduce(s)[1] for s in bank]
    if len(set(coords))!=len(bank):raise AssertionError('exact join quotient collided')
    report=dict(status='running',modulus=M,next_modulus=2*M,parent_variables=parent['variables'],
        parent_fingerprint=inverse_leaf_fingerprint(parent),old_cell_count=len(seeds),
        source=source.as_posix(),attempts=[],best=None,fringe_parity_census=diag)
    atomic_json(output,report)
    picked,result=join(coords,[index[x] for x in se],target,seconds)
    row=dict(stats,**result,bank_size=len(bank),by_arity=dict(Counter(map(len,cells))),
             exact_quotient_dimension=len(C.basis))
    report['attempts'].append(row)
    if len(picked)<len(seeds):
        new=tuple(cells[i] for i in picked); recipe=recover(g,new)
        point=attach(parent,construct(parent,recipe),recipe)
        proof=verify(point); point['metrics']=metric=metrics(point)
        point['verification']={k:v for k,v in proof.items() if k!='all_zero_words'}
        report['best']=dict(rank=(point['variables'],metric['maxQ'],metric['nnz'],metric['L1']),certificate=point)
    report['status']='bounded_tangent_probe_complete'
    atomic_json(output,report)
    print('EXACT REWRITE',row,'rank',None if report['best'] is None else report['best']['rank'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=93)
    p.add_argument('--target',type=int,default=7)
    a=p.parse_args();run(a.source,a.output,a.seconds,a.target)
