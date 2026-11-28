"""Can the seven verified count cells be reused in a two-bit lift?"""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from random import Random
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import cell_column
from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4,planes,tangent4
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_wider_hub_counts import ranges
from scripts.probe_wide_hub_xor import count_options
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from compiler.syndrome_exchange import collapse_window,exchange_to_two,selected_indices


def sign_join(option_rows):
    """Find exact XOR choices, one per cell, with a balanced split."""
    tables=[]
    for group in (option_rows[:3],option_rows[3:]):
        values={0:()}
        for coefficients in group:
            result={}
            for current,ids in values.items():
                for i,v in enumerate(coefficients):result.setdefault(current^v,ids+(i,))
            values=result
        tables.append(values)
    short,long=sorted(tables,key=len)
    def recover(target):
        for h,first in short.items():
            other=long.get(target^h)
            if other is not None:return first+other if short is tables[0] else other+first
        return None
    return recover,list(map(len,tables))


def _sum(bank,coeff):
    out=ZERO
    for x,q in zip(bank,coeff):
        for _ in range(q):out=add4(out,x)
    return out


def even_only_profile(T,ordinary,even,sign_directions):
    if T[0]:return dict(reachable_even_only=False,reason='nonzero_low_remainder')
    choices=[v for row in sign_directions for v in row]
    for i,j in combinations(range(1,len(ordinary)),2):choices.append(even(ordinary[i]&ordinary[j]))
    Q=BinarySpan(tuple(choices)); residue,word=Q.reduce(T[1]);w=None
    if residue:
        w=1<<(residue.bit_length()-1)
        for pivot,(g,_) in sorted(Q.basis.items()):
            if (w&g).bit_count()&1:w^=1<<pivot
        if any((w&c).bit_count()&1 for c in choices) or not ((w&T[1]).bit_count()&1):
            raise AssertionError('even-only obstruction failed exact replay')
    return dict(reachable_even_only=not bool(residue),relaxed_signed_quadratic_rank=len(Q.basis),
                remaining_quadratic_basis_uses=None if residue else word.bit_count(),
                dual_functional_hex=None if w is None else hex(w),
                scope='fixed seven supports; all sign changes linearly relaxed; any number of weight-2 quadratic Boolean outputs')


def sparse_even_cells(T,ordinary,B,even,nominated,deadline):
    n=len(B[0]); pairs={p:even(ordinary[p[0]+1]&ordinary[p[1]+1]) for p in combinations(range(n),2)}
    V=BinarySpan(tuple(pairs.values())); R=BinarySpan(tuple(x for x,_ in V.basis.values()))
    remainder,t=R.reduce(T[1]); rng=Random(2702); tested=0
    if T[0] or remainder:return None,dict(status='outside_even_quadratic_span')
    ranges0,info=ranges(ordinary,0,min(18,max(1,deadline-time.monotonic())))
    things={};codes=[];cells=[]
    for c in (*pairs,*combinations(range(n),3),*ranges0):
        tested+=1
        if tested&255==0 and time.monotonic()>deadline-12:break
        s=0
        for p in combinations(c,2):s^=pairs[p]
        if not s or c in nominated:continue
        p,o=ranges0.get(c,(0,0))
        j=things.get(s)
        # Replace a signature by the wider hub atom for the later sparse
        # basis orders, to encourage hub-clique contractions at no cost.
        if j is None:
            things[s]=len(codes); coords=R.reduce(s)[1];codes.append(coords);cells.append((c,p,o))
        elif len(c)>len(cells[j][0]):cells[j]=(c,p,o)
    best=None;trials=0;replay=[];global_order=list(range(len(cells)))
    for k in range(20):
        if k and time.monotonic()>=deadline-12:break
        order=global_order.copy()
        if k<3:
            order.sort(key=(lambda j:(-len(cells[j][0]),0 not in cells[j][0],j)) if k==0 else
                           (lambda j:(0 not in cells[j][0],len(cells[j][0]),j)) if k==1 else
                           (lambda j:(len(cells[j][0]),0 not in cells[j][0],j)))
        else:rng.shuffle(order)
        Q=BinarySpan(())
        for j in order:
            Q._insert(codes[j],1<<j)
            if len(Q.basis)==len(R.basis):break
        tail,word=Q.reduce(t);trials+=1
        if tail:continue
        if best is None or word.bit_count()<best.bit_count():best=word
        for _ in range(6):
            if time.monotonic()>=deadline-12:break
            hit=collapse_window(codes,word,deadline=deadline-12,maximum_windows=160000)
            if hit['mask'] is None:break
            word=hit['mask']
            if word.bit_count()<best.bit_count():best=word
        if best.bit_count()<=2:break
    if best is None:return None,dict(status='no_even_incumbent',tested=tested,bases=trials)
    for _ in range(9):
        if time.monotonic()>=deadline or best.bit_count()<=2:break
        found=collapse_window(codes,best,deadline=deadline,maximum_windows=220000)
        if found['mask'] is None:
            for k in (3,4):
                found=exchange_to_two(codes,best,k,deadline=deadline,maximum_queries=10000000)
                if found['mask'] is not None or time.monotonic()>=deadline:break
        if found['mask'] is None:break
        best=found['mask'];replay.append((found['move'],best.bit_count()))
    result=[];v=0
    for j in selected_indices(best):
        c,p,o=cells[j];z=pack(((B[:,c]^[(p>>i)&1 for i in range(len(c))]).sum(axis=1)-o)//2)
        result.append(((c,p,o),2,z));v^=even(z)
    if v!=T[1]:raise AssertionError('sparse weight-two certificate lost its exact high residual')
    return tuple(result),dict(status='exact_sparse_even_incumbent_not_minimum',tested=tested,
        distinct_signatures=len(cells),bases=trials,moves=replay,range_census=info)


def run(source,output,seconds,bank_kind,retune_seed=False,diagnostic_only=False,even_construct=False):
    raw=json.loads(source.read_bytes());child=raw['best']['certificate'];old=child['affine_port_lift']['spec']
    parent=child['affine_port_lift']['parent']; M=parent['modulus']; d=parent['variables']
    if output.exists() or M!=32768 or len(old['cells'])!=7 or not 15<=seconds<=100:
        raise ValueError('bounded seven-cell two-bit reuse required')
    ctx=dict(certified_chart(parent),modulus=M);B=ctx['B']; L,R=ctx['L'],ctx['R']
    ordinary=[(1<<len(B))-1,*map(pack,B.T)];span=Mod4Basis();labels=[];columns=[];kernels={}
    target=planes(-L*((L*R-1)//M)%4);seed=[];seed_shapes=[]
    def install(col,key):
        span.insert(col);labels.append(key);columns.append(col)
    for i,v in enumerate(ordinary):install((v,0),('affine',i))
    for k in range(8,15):
        scale=1<<k; gen,_,K=tangent4(ctx,scale,with_kernel=True);kernels[scale]=K
        for i,v in enumerate(gen):install(v,('tangent',scale,i))
    for j,(cell,mask,offset) in enumerate(zip(old['cells'],old['literal_masks'],old['count_offsets'])):
        H=(B[:,cell]^[(mask>>i)&1 for i in range(len(cell))]).sum(axis=1)-offset
        if min(H)<0 or max(H)>3:raise AssertionError('seed cell no longer valid')
        z=pack(H//2);seed.append((z,0)); install((0,z),('seed_twice',j))
        seed_shapes.append((tuple(cell),mask,offset))
    remaining=add4(target,neg4(_sum(seed,[1]*7)))
    quotient,even=span.quotient();T=quotient(remaining)
    sign_lists=[];sign_directions=[];candidate_sign_tests=0
    if retune_seed:
        for (cell,mask,shift),base in zip(seed_shapes,seed):
            options=([(p,0) for p in range(1<<len(cell))] if len(cell)<=3 else count_options(cell,ordinary))
            S=[]; D=[]
            for p,k in options:
                h=pack(((B[:,cell]^[(p>>i)&1 for i in range(len(cell))]).sum(axis=1)-k)//2)
                residue=quotient(add4((h,0),neg4(base)))
                if residue[0]:raise AssertionError('signed cell changed its low quadratic signature')
                S.append(((cell,p,k),(h,0)));D.append(residue[1])
            sign_lists.append(S);sign_directions.append(D)
        sign_span=BinarySpan(tuple(v for G in sign_directions for v in G))
        find_signs,sign_sizes=sign_join(sign_directions)
    else:
        sign_span=BinarySpan(());sign_sizes=[1,1]
        sign_lists=[[(s,v)] for s,v in zip(seed_shapes,seed)]
        def find_signs(t):return (0,)*7 if not t else None
    def coarse(p):return p[0],sign_span.reduce(p[1])[0]
    Tc=coarse(T)
    report=dict(status='running',modulus=M,next_modulus=4*M,parent_variables=d,seed_cells=len(seed),
        parent_fingerprint=inverse_leaf_fingerprint(parent),complete_rows=len(B),
        unit_even_ranks=span.ranks(),low_remainder_nonzero=bool(T[0]),bank_kind=bank_kind,
        seed_retuned=retune_seed,seed_sign_counts=list(map(len,sign_lists)),sign_span_rank=len(sign_span.basis),
        sign_meet_sizes=sign_sizes)
    report['even_only']=even_only_profile(T,ordinary,even,sign_directions)
    if diagnostic_only:
        report['status']='two_bit_reuse_even_only_profile_complete';atomic_json(output,report)
        print('EVEN-ONLY', {k:v for k,v in report['even_only'].items() if k!='dual_functional_hex'},flush=True)
        return
    atomic_json(output,report);stop=time.monotonic()+seconds
    # Shapes with different signs are different generators over Z/4Z.
    # Both directions remain in the lookup; equality is not fingerprinted.
    nominated=set(map(tuple,old['cells']));cells={};seen=Counter();found=None;signs=None;entries=0
    if Tc==ZERO:
        signs=find_signs(T[1]);found=None if signs is None else ()
    if even_construct:
        if retune_seed:raise ValueError('even-only sparse scout uses the seven fixed sign choices')
        found,report['even_sparsification']=sparse_even_cells(T,ordinary,B,even,nominated,stop)
        if found is not None:signs=(0,)*7
    corrections={}; complete=True;range_info=None
    def candidate(shape,V):
        nonlocal found,complete,signs,entries,candidate_sign_tests
        seen[len(shape[0])]+=1
        if entries>120000:complete=False;return True
        if sum(seen.values())&255==0 and time.monotonic()>=stop:
            complete=False;return True
        # One quotient reduction suffices. Twice a value is always even,
        # while negation toggles its low bitplane into the high bitplane.
        u,v=quotient((V,0)); e=corrections.get(u)
        if e is None:e=even(u); corrections[u]=e
        signatures=((u,v),(0,e),(u,v^e))
        for k,s in enumerate(signatures,1):
            if s==ZERO:continue
            identity=(shape,k,V)
            key=coarse(s)
            if key==Tc:
                candidate_sign_tests+=1; p=find_signs(T[1]^s[1])
                if p is not None:found=(identity,);signs=p;return True
            # Quotient inputs have no unit pivots. Their difference only
            # needs the binary even reduction for its low-bit carry.
            if not T[0]:needed=(u,T[1]^s[1]^(e if s[0] else 0)) if k!=2 else (0,T[1]^s[1])
            else:needed=quotient(add4(T,neg4(s)))
            group=cells.get(coarse(needed),{})
            for raw,old in group.items():
                if old[0]==shape:continue
                candidate_sign_tests+=1
                p=find_signs(needed[1]^raw[1])
                if p is not None:found=(old,identity);signs=p;return True
            group=cells.setdefault(key,{})
            if s not in group:group[s]=identity; entries+=1
        return False

    done=found is not None or even_construct
    for arity in (2,3):
        if done:break
        for c in combinations(range(d),arity):
            if c in nominated:continue
            q=cell_column(c,ordinary)
            masks=range(1<<arity) if bank_kind=='signed' else (0,)
            for p in masks:
                z=int(p.bit_count()>=2); aff=ordinary[0] if z else 0
                for i,j in enumerate(c):
                    if z^int((p^(1<<i)).bit_count()>=2):aff^=ordinary[j+1]
                if candidate((c,p,0),q^aff):done=True;break
            if done:break
    if bank_kind=='range' and not done:
        options,range_info=ranges(ordinary,0,min(25,max(1,stop-time.monotonic())))
        for c,(p,k) in options.items():
            if c in nominated:continue
            z=pack(((B[:,c]^[(p>>i)&1 for i in range(len(c))]).sum(axis=1)-k)//2)
            if candidate((c,p,k),z):done=True;break
    report.update(status='two_bit_reuse_screen_complete',tested_shapes=dict(seen),distinct_weighted_signatures=entries,
                  distinct_coarse_signatures=len(cells),exact_seed_sign_tests=candidate_sign_tests,
                  found=None if found is None else [(*s,k) for s,k,_ in found],range_census=range_info,
                  exhausted_without_match=not even_construct and found is None and complete and (
                      range_info is None or range_info['complete_centered_hub_range_census']))
    if found is not None:
        from compiler.two_bit_tangent_lift import construct,verify
        signed_actual=[line[i] for line,i in zip(sign_lists,signs)]
        for i,lab in enumerate(labels):
            if lab[0]=='seed_twice':columns[i]=(0,signed_actual[lab[1]][1][0])
        span=Mod4Basis()
        for v in columns:span.insert(v)
        need=add4(target,neg4(_sum([v for _,v in signed_actual],[1]*7)))
        need=add4(need,neg4(_sum([(v,0) for _,_,v in found],[q for _,q,_ in found])))
        res,w=span.solve(need)
        if res!=ZERO or w is None:raise AssertionError('reuse match failed the original mod-four equations')
        vals=[((w[0]>>i)&1)+2*((w[1]>>i)&1) for i in range(len(labels))]
        if _sum(columns,vals)!=need:raise AssertionError('exact reconstruction failed')
        report['module_solution']=[dict(column=lab,coefficient=k) for lab,k in zip(labels,vals) if k]
        report['predicted_total_variables']=d+7+len(found)+2
        if report['predicted_total_variables']>62:
            report['status']='two_bit_correction_replayed_but_outside_typed_width_guard'
            atomic_json(output,report)
            print('TWO BIT EW WIDTH',report['predicted_total_variables'],report.get('even_sparsification'),flush=True)
            return
        phase=[0]*(d+1); weights=[1]*7; translations={D:[0]*(2*(d+1)) for D in kernels}
        for tag,k in zip(labels,vals):
            if not k:continue
            if tag[0]=='affine':phase[tag[1]]=k
            elif tag[0]=='seed_twice':weights[tag[1]]=(1+2*k)%4
            else:
                _,D,j=tag
                translations[D]=[(u-k*int(v))%(4*(M//D)) for u,v in zip(translations[D],kernels[D][:,j])]
        shape_list=[(s,k) for (s,_),k in zip(signed_actual,weights)]+[(s,k) for s,k,_ in found]
        spec=dict(phase=phase,cells=[dict(axes=list(a),mask=p,offset=o,weight=k) for (a,p,o),k in shape_list],
                  translations=[dict(D=D,left=v[:d+1],right=v[d+1:]) for D,v in translations.items() if any(v)])
        point=construct(parent,spec);proof=verify(point)
        from sat_qubo.shared_inverse_leaf import metrics,shared_leaf_rank
        point['metrics']=metrics(point);point['verification']={k:v for k,v in proof.items() if k!='all_zero_words'}
        report.update(best=dict(rank=shared_leaf_rank(point),certificate=point),status='bounded_tangent_probe_complete')
    atomic_json(output,report)
    print('TWO BIT REUSE',{k:v for k,v in report.items() if k not in ('module_solution','best')},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=80)
    p.add_argument('--bank',choices=('range','signed'),required=True)
    p.add_argument('--retune-seed',action='store_true')
    p.add_argument('--diagnostic-only',action='store_true')
    p.add_argument('--even-construct',action='store_true')
    a=p.parse_args();run(a.source,a.output,a.seconds,a.bank,a.retune_seed,a.diagnostic_only,a.even_construct)
