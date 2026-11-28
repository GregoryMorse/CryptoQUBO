"""Joint two-atom augmentation with arbitrary exact reweighting of the old block."""
import argparse
from collections import Counter,defaultdict
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.block2_rewrite_context import Context,times4
from compiler.mod4_sparse_support import SparseSupport
from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_block2_global_reweight import readouts
from scripts.probe_block2_joint_exchange import weighted_union


def run(source,output,seconds,kind,cap):
    if output.exists() or not 15<=seconds<=130 or not 2000<=cap<=150000:
        raise ValueError('new bounded two-atom reweight report required')
    g=Context(json.loads(source.read_bytes())['best']['certificate']); old=g.incumbent;n=len(old)
    base=tuple(a for a,_ in old);selected=set(base)
    old_w=(sum((w&1)<<i for i,(_,w) in enumerate(old)),sum((w>>1)<<i for i,(_,w) in enumerate(old)))
    sparse=SparseSupport(g.base,[(a.bits,0) for a in base]);kern=sparse.kernel()
    expanded=Mod4Basis();free_count=len(g.columns)
    for v in (*g.columns,*((a.bits,0) for a in base)):expanded.insert(v)
    coarse,_=expanded.quotient();keep,_=g.base.quotient();mask=(1<<n)-1
    def witness(v):
        res,w=expanded.solve(v)
        if res!=ZERO or w is None:raise AssertionError('coarse match lacks its exact fixed-support witness')
        return (w[0]>>free_count)&mask,(w[1]>>free_count)&mask
    report=g.report();atomic_json(output,report)
    deadline=time.monotonic()+seconds
    raw,range_info=readouts(g,kind)
    groups=defaultdict(list);shapes=Counter();strict_seen=set();full_build=True
    for j,a in enumerate(raw):
        if j&255==0 and time.monotonic()>deadline-18:full_build=False;break
        if a in selected:continue
        shapes[len(a.axes)]+=1
        for k in (1,2,3):
            v=keep(times4((a.bits,0),k))
            if v==ZERO or v in strict_seen:continue
            if len(strict_seen)>=cap:full_build=False;break
            c=coarse(v);strict_seen.add(v);groups[c].append((a,k,v))
        if not full_build:break
    pairs=[];expected=0
    for c,A in groups.items():
        d=coarse(neg4(c));B=groups.get(d)
        if B is None or c>d:continue
        size=len(A)*(len(A)-1)//2 if c==d else len(A)*len(B)
        if size:pairs.append((c,d,A,B,size));expected+=size
    # The nontrivial cancellation chambers specifically test pairs that
    # cannot be added independently. A separate final chamber tests the
    # usually large contained-module group.
    pairs.sort(key=lambda row:(row[0]==ZERO,row[4]))
    pair_count=0;complete=True;leading=len(old);winner=None;done_groups=0
    for c,d,A,B,size in pairs:
        if time.monotonic()>=deadline:complete=False;break
        carry=witness(add4(c,d))
        U=[(a,k,witness(add4(v,neg4(c)))) for a,k,v in A]
        V=U if c==d else [(a,k,witness(add4(v,neg4(d)))) for a,k,v in B]
        root=add4(old_w,neg4(carry))
        for i,(a,k,u) in enumerate(U):
            part=add4(root,neg4(u))
            for j in range(i+1 if c==d else 0,len(V)):
                b,l,v=V[j];pair_count+=1
                if pair_count&4095==0 and time.monotonic()>=deadline:complete=False;break
                start=add4(part,neg4(v))
                # Any reweighting differs by an exact kernel relation.
                best_bits=None;local=leading-2
                for x in kern:
                    val=add4(start,x);kcost=(val[0]|val[1]).bit_count()
                    if kcost<local:local=kcost;best_bits=val
                if best_bits is not None:
                    terms=[(atom,(best_bits[0]>>j&1)+2*(best_bits[1]>>j&1)) for j,atom in enumerate(base)]
                    choice=weighted_union([*terms,(a,k),(b,l)])
                    if len(choice)>=leading:raise AssertionError('incorrect pair candidate size')
                    if g.base.solve(g.residual(choice))[0]!=ZERO:raise AssertionError('pair reweighting failed exact replay')
                    winner=choice;leading=len(choice)
                    print('PAIR REWEIGHT gain',leading,'after',pair_count,flush=True)
                    if leading<=9:complete=False;break
            if not complete:break
        if not complete:break
        done_groups+=1
    if winner is not None:report['best']=g.rebuild(winner)
    report.update(status='bounded_tangent_probe_complete',attempts=[dict(kind=kind,range_census=range_info,
        arity_census=dict(shapes),distinct_bank=len(strict_seen),complete_weighted_bank=full_build and (
            range_info is None or range_info['complete_centered_hub_range_census']),fixed_support_kernel=len(kern),
        compatible_pairs=expected,checked_pairs=pair_count,complete_pair_scan=complete,
        compatible_groups=len(pairs),completed_groups=done_groups,start_cells=len(old),best_cells=leading)])
    atomic_json(output,report)
    print('PAIR REWEIGHT',report['attempts'][0],None if winner is None else report['best']['rank'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=110);p.add_argument('--bank',choices=('literal','hub'),required=True)
    p.add_argument('--cap',type=int,default=140000)
    a=p.parse_args();run(a.source,a.output,a.seconds,a.bank,a.cap)
